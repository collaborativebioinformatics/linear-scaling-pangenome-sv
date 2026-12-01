#!/bin/bash
# Frontier realistic: GRCh38 primary assembly and the genomicSuperDups partners of 22q11.2 (re-index, re-kmers).
# Writes $W/genome.fa (NYGC analysis set without alts, decoys, HLA; chr22 replaced by the Ensembl chr22 the panels use),
# $W/partners.bed and $W/partners.fa (partner intervals on other chromosomes, named chrN_start_end).
# Needs $W/ref/chr22.fa (tier4/fetch_ref.sh) and samtools.
set -euo pipefail
F=$(dirname "$(readlink -f "$0")"); mkdir -p "$W/nygc"; cd "$W/nygc"
B=https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome
for f in GRCh38_full_analysis_set_plus_decoy_hla.fa GRCh38_full_analysis_set_plus_decoy_hla.fa.fai; do
  curl -sS -f --retry 6 --retry-all-errors --retry-delay 10 -o $f $B/$f; done
cut -f1 GRCh38_full_analysis_set_plus_decoy_hla.fa.fai | grep -v -e '_alt$' -e '^HLA-' -e '_decoy$' -e '^chr22$' > keep.txt
samtools faidx GRCh38_full_analysis_set_plus_decoy_hla.fa -r keep.txt > "$W/genome.fa" && cat "$W/ref/chr22.fa" >> "$W/genome.fa"
rm GRCh38_full_analysis_set_plus_decoy_hla.fa*; samtools faidx "$W/genome.fa"; echo "$(wc -l < keep.txt) + chr22 sequences"
for i in 1 2 3 4 5; do   # a truncated download broke run 46495187304
  curl -sS -f --retry 6 --retry-all-errors -o "$W/sd.txt.gz" https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz \
    && gzip -t "$W/sd.txt.gz" && break; sleep 30; done
python3 "$F/realistic.py" partners "$W/sd.txt.gz" chr22 18600000 21500000 "$W/partners.bed"
awk '{print $1":"$2+1"-"$3}' "$W/partners.bed" > "$W/partners.reg"
samtools faidx "$W/genome.fa" -r "$W/partners.reg" | sed 's/^>\(.*\):\(.*\)-\(.*\)/>\1_\2_\3/' > "$W/partners.fa"
