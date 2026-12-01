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
REG=$(python3 "$F/realistic.py" shard-regions "$O/header.sam" "$N" "$K")
echo "shard $K/$N of $S: $(wc -w <<< "$REG") contigs: $(cut -c1-300 <<< "$REG")"
T0=$(date +%s)
set -f   # $REG holds "*" (unplaced reads): no globbing
samtools view -@ 3 -u -F 0xF00 "${A[@]}" "$URL" $REG | samtools fastq -F 0x900 - 2> "$O/fastq.log" \
  | pv -f -n -t -b -i 600 2> >(sed -u 's/^/progress (seconds, FASTQ bytes): /' >&2) \
  | bbduk.sh -Xmx4g in=stdin.fq int=f outm="$O/shard_${S}_$K.fq.gz" ref="$W/kmers.fa" k=31 hdist=0 mm=f threads=2 2> "$O/bbduk.log"
T1=$(date +%s); tail -12 "$O/bbduk.log"; tail -2 "$O/fastq.log"
python3 "$F/realistic.py" shard-json "$S" "$K" "$REG" "$O/bbduk.log" "$O/shard_${S}_$K.fq.gz" $((T1 - T0)) "$O/shard_${S}_$K.json"
