#!/bin/bash
# Frontier realistic held-out test: one person's whole-genome reads into PanGenie with both panels.
#   realistic_genotype.sh SAMPLE MODE
#   MODE all      every read of the CRAM/BAM (primary, no duplicates or QC failures), streamed once through two fifos
#                 into both PanGenie runs at the same time; if either PanGenie run or the stream fails, falls back to
#                 recruit (the fallback is recorded)
#   MODE recruit  BBDuk k=31 keeps every read that shares a 31-mer with the panels' alleles (+-30 bp flanks) or the
#                 region with 100 kb flanks; PanGenie (k = 31) then sees every read carrying a panel k-mer
# Needs: $W/idx/<panel>* (PanGenie-index), $W/panels/<panel>.bubbles.vcf, $W/ref/chr22.fa, the NYGC GRCh38 FASTA in
# $W/nygc (CRAM decoding), samtools, bbduk.sh, docker, $IMG (PanGenie). Writes $W/geno/ and $W/res/reads_<SAMPLE>.json.
set -uo pipefail
S=$1; MODE=$2; F=$(dirname "$(readlink -f "$0")")
read -r URL SUB < <(python3 "$F/realistic.py" reads "$S")
SARG=(); [ "$SUB" = - ] || SARG=(-s "$SUB")
REF=$W/nygc/GRCh38_full_analysis_set_plus_decoy_hla.fa; [ -s "$REF" ] && SARG+=(-T "$REF")   # CRAMs only
G=$W/geno; mkdir -p "$G" "$W/res" "$W/fifo"
( while sleep 20; do free -m | awk '/^Mem/ {print $3}'; done ) > "$G/mem.log" & MEM=$!

stream() { samtools view -@ 2 -u -F 0xF00 "${SARG[@]}" "$URL" | samtools fastq -F 0x900 - 2> "$G/fastq.log"; }
pangenie() {   # PANEL READS THREADS
  docker run --rm -v "$W:$W" "$IMG" PanGenie -f "$W/idx/$1" -i "$2" -s "$S" -j "$3" -t "$3" -e 400000000 -o "$G/${S}_$1" 2> "$G/geno_$1.log"
}

run_all() {
  rm -f "$W"/fifo/*.fq; mkfifo "$W/fifo/deconstruct.fq" "$W/fifo/pathwalk.fq"
  pangenie deconstruct "$W/fifo/deconstruct.fq" 2 & P1=$!
  pangenie pathwalk "$W/fifo/pathwalk.fq" 2 & P2=$!
  ( stream | tee "$W/fifo/deconstruct.fq" "$W/fifo/pathwalk.fq" | awk 'NR % 4 == 1 {n++} END {print n + 0}' > "$G/nreads" ) & PS=$!
  # a PanGenie run that exits before the reads end would leave tee blocked or the other run with a truncated read set
  while kill -0 $PS 2>/dev/null; do
    if ! kill -0 $P1 2>/dev/null || ! kill -0 $P2 2>/dev/null; then
      sleep 60; kill -0 $PS 2>/dev/null && { echo "a PanGenie run ended before the reads did"; pkill -P $PS; kill $PS; echo 1 > "$G/early"; }
      break
    fi
    sleep 30
  done
  wait $PS; RS=$?; wait $P1; R1=$?; wait $P2; R2=$?
  echo "stream $RS, PanGenie deconstruct $R1, pathwalk $R2"
  [ $RS = 0 ] && [ $R1 = 0 ] && [ $R2 = 0 ] && [ ! -e "$G/early" ]
}

run_recruit() {
  "${PY:-python3}" - "$W" > "$W/recruit_ref.fa" <<'PY'
import sys, pysam
W = sys.argv[1]; chrom = pysam.FastaFile(f"{W}/ref/chr22.fa").fetch("chr22").upper()
print(f">region\n{chrom[18_500_000:21_600_000]}")
n = 0
for p in ("deconstruct", "pathwalk"):
    for line in open(f"{W}/panels/{p}.bubbles.vcf"):
        if line.startswith("#"):
            continue
        f = line.split("\t"); s0 = int(f[1]) - 1; e0 = s0 + len(f[3])
        for alt in f[4].split(","):
            n += 1; print(f">a{n}\n{chrom[max(0, s0 - 30):s0]}{alt}{chrom[e0:e0 + 30]}")
PY
  stream | bbduk.sh -Xmx6g in=stdin.fq int=f out="$G/recruited.fq" ref="$W/recruit_ref.fa" k=31 hdist=0 threads=3 2> "$G/bbduk.log"
  RS=$?; tail -20 "$G/bbduk.log"
  awk 'NR % 4 == 1 {n++} END {print n + 0}' "$G/recruited.fq" > "$G/nreads_recruited"
  grep -m1 '^Input:' "$G/bbduk.log" | awk '{print $2}' > "$G/nreads"
  pangenie deconstruct "$G/recruited.fq" 4; R1=$?
  pangenie pathwalk "$G/recruited.fq" 4; R2=$?
  echo "stream+bbduk $RS, PanGenie deconstruct $R1, pathwalk $R2"
  [ $RS = 0 ] && [ $R1 = 0 ] && [ $R2 = 0 ]
}

T0=$(date +%s); RAN=$MODE; FALLBACK=""
if [ "$MODE" = all ]; then
  if ! run_all; then
    FALLBACK="all-reads attempt failed after $(( $(date +%s) - T0 )) s: $(tail -3 "$G/geno_deconstruct.log" "$G/geno_pathwalk.log" | tr '\n\t' '  ' | tr -d '"\\' | cut -c1-600)"
    echo "$FALLBACK"; RAN=recruit; rm -f "$G/${S}"_*genotyping*.vcf
    run_recruit || { kill $MEM; exit 1; }
  fi
else
  run_recruit || { kill $MEM; exit 1; }
fi
T1=$(date +%s); kill $MEM
export FALLBACK
python3 - <<PY
import json, os
n = lambda p: int(open(p).read().split()[0]) if os.path.exists(p) and open(p).read().split() else None
json.dump({"reads_url": "$URL", "subsample": "$SUB", "mode_requested": "$MODE", "mode_ran": "$RAN", "fallback": os.environ["FALLBACK"] or None,
           "samtools": "$(samtools --version | head -1)", "flags_excluded": "0xF00 (secondary, QC fail, duplicate, supplementary)",
           "reads_streamed": n("$G/nreads"), "reads_recruited": n("$G/nreads_recruited"),
           "wall_seconds": $T1 - $T0, "host_mem_peak_mb": max(map(int, open("$G/mem.log").read().split() or [0]))},
          open("$W/res/reads_$S.json", "w"), indent=1)
print(open("$W/res/reads_$S.json").read())
PY
tail -15 "$G"/geno_*.log
