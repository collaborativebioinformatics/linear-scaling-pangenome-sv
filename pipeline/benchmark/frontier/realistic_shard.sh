#!/bin/bash
# Frontier realistic: one shard of one person's whole-genome reads, kept if they share a usable 31-mer with the panel.
#   realistic_shard.sh SAMPLE N K OUTDIR
# Shard K of N is a set of whole contigs from the read file's header (realistic.py shard-regions; '*' = reads with no
# position), so the N shards hold every primary read once. Reads (no secondary, supplementary, duplicate or QC-fail
# records) go through BBDuk k=31 (exact, mm=f) against $W/kmers.fa (realistic.py kmer-filter: region + flanks + panel
# alleles, minus k-mers seen more than 10 times elsewhere in GRCh38). Progress (seconds, FASTQ bytes) every 10 minutes.
# Needs samtools, bbduk.sh, pv; the NYGC GRCh38 FASTA in $W/nygc for CRAMs. Writes OUTDIR/shard_<S>_<K>.{fq.gz,json}.
set -euo pipefail
S=$1; N=$2; K=$3; O=$4; F=$(dirname "$(readlink -f "$0")"); mkdir -p "$O"
read -r URL SUB < <(python3 "$F/realistic.py" reads "$S")
A=(); [ "$SUB" = - ] || A=(-s "$SUB")
REF=$W/nygc/GRCh38_full_analysis_set_plus_decoy_hla.fa; [ -s "$REF" ] && A+=(-T "$REF")   # CRAMs only
samtools view -H "$URL" > "$O/header.sam"
python3 "$F/realistic.py" shard-regions "$O/header.sam" "$N" "$K" > "$O/batches.txt"
REG=$(tr '\n' ' ' < "$O/batches.txt")
echo "shard $K/$N of $S: $(wc -w <<< "$REG") contigs in $(wc -l < "$O/batches.txt") batches: $(cut -c1-300 <<< "$REG")"
# One samtools call per batch (big contig, '*', or all small contigs), written to a local BAM first: S3 sometimes fails
# a remote CRAM read mid-stream (runs 46552654794, 46558364853), and a failed batch is redone without duplicating reads.
SRC=$URL
local_copy() {   # some small-contig batches fail every time over HTTP on the 698-related CRAMs (run 46567820616)
  [ "$SRC" != "$URL" ] && return 0
  case $URL in *.cram) ;; *) return 1;; esac   # HG002's 60x BAM is too large to copy
  mkdir -p "$W/local"; df -h "$W" >&2
  for f in "" .crai; do
    for i in 1 2 3; do curl -sS -f -C - --retry 6 --retry-all-errors -o "$W/local/reads.cram$f" "$URL$f" && break; sleep 30; done
  done
  samtools quickcheck "$W/local/reads.cram" || return 1
  SRC=$W/local/reads.cram; echo "using a local copy of the CRAM ($(du -h "$SRC" | cut -f1))" >&2
}
batches() {
  set -f   # batches hold "*" (unplaced reads): no globbing
  while read -r B; do
    for try in 1 2 3 4 5; do
      # shellcheck disable=SC2086
      samtools view -@ 3 -b --output-fmt-option level=1 -F 0xF00 "${A[@]}" -o "$O/batch.bam" "$SRC" $B && break
      echo "batch '$(cut -c1-60 <<< "$B")' attempt $try failed ($SRC)" >&2; [ $try = 5 ] && return 1
      if [ $try -ge 2 ]; then local_copy || sleep $((try * 30)); else sleep 30; fi
    done
    samtools fastq -F 0x900 "$O/batch.bam" 2>> "$O/fastq.log"; rm -f "$O/batch.bam"
  done < "$O/batches.txt"
}
T0=$(date +%s)
batches | pv -f -n -t -b -i 600 2> >(sed -u 's/^/progress (seconds, FASTQ bytes): /' >&2) \
  | bbduk.sh -Xmx4g in=stdin.fq int=f outm="$O/shard_${S}_$K.fq.gz" ref="$W/kmers.fa" k=31 hdist=0 mm=f threads=2 2> "$O/bbduk.log"
T1=$(date +%s); tail -12 "$O/bbduk.log"; grep -c processed "$O/fastq.log"
python3 "$F/realistic.py" shard-json "$S" "$K" "$REG" "$O/bbduk.log" "$O/shard_${S}_$K.fq.gz" $((T1 - T0)) "$O/shard_${S}_$K.json"
