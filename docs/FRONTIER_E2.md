# Frontier E2: are HPRC release 2's variant calls accurate in segmental duplications?

> **Status after the gate review (2026-11-29, [FRONTIER_GATE1_REVIEW.md](FRONTIER_GATE1_REVIEW.md)).** The finding
> that holds is that the released VCF *omits* about half of the alignment-detectable variants inside the 22q11.2 and
> SMN1/SMN2 SDs, and that vcfbub removes most 16p11.2 calls. "Wrong" is too strong: the truth comes from alignment to
> GRCh38, which can itself misplace paralogous sequence. Three samples only.

## Question

HPRC release 2 publishes whole-genome VCFs called from its PGGB pangenome
(233 samples). Our own graphs lost accuracy inside segmental duplications
(SDs), where PGGB can merge paralogous copies ([TIER3.md](TIER3.md),
[TIER4.md](TIER4.md)). E2 asks whether the released calls have the same
problem in five clinically important SD loci, scored against assembly-based
truth exactly as Tier 3 and Tier 4 scored our graphs. As far as we know this
is the first accuracy check of the release 2 calls in these regions.

Two released builds differ in PGGB's minimum match length, which controls
how readily similar sequences are merged:

- `p98-k311`: `20250930_hprc25272.GRCh38.p98-k311.laced.vcf.gz`, the current
  release (`-p 98 -k 311`).
- `p95-k79`: `20250823_hprc25272.GRCh38.p95-k79.laced.vcf.gz`, an earlier
  build (`-p 95 -k 79`).

Our Tier 4 graphs used `-p 98 -s 10000 -k 47`.

**Short answer.** Yes, in four of the five loci. Outside duplications the
released calls score F1 0.94 to 0.97 against the truth; inside them the
current build scores 0.64 (SMN1/SMN2), 0.65 (22q11.2), 0.71 (17q21.31) and
0.90 (7q11.23). In the first three, 36% to 50% of the truth variants inside
SDs match no call. In 16p11.2 the calls are fine as released (0.82 in SDs)
but PGGB's usual `vcfbub` filter removes most of them (0.26). In 22q11.2 the
released graph re-uses nodes over 12% to 26% of each path, more than our own
monolithic graph, which is the signature of merged paralogs.

## Method

**Loci.** GRCh38 coordinates, each with both ends in unique sequence outside
the GIAB v3.3 GRCh38 segmental-duplication stratification, checked against
Ensembl 112 gene coordinates (`pipeline/benchmark/tier4/sets.py`):

| Locus | Region | SD bp in locus | Why it matters |
|---|---|---|---|
| 22q11.2 (`r22`) | chr22:18,600,000-21,500,000 | 931,654 | 22q11.2 deletion syndrome; LCR22 duplications mediate the deletion |
| 17q21.31 (`r17`) | chr17:45,400,000-46,600,000 | 617,152 | Koolen-de Vries syndrome (KANSL1), MAPT H1/H2 inversion |
| SMN1/SMN2 (`r5`) | chr5:69,400,000-71,500,000 | 1,910,869 | Spinal muscular atrophy (SMN1, SMN2, NAIP) |
| 16p11.2 (`r16`) | chr16:28,200,000-30,500,000 | 1,123,239 | Recurrent BP1-BP5 deletions and duplications (autism, obesity, TBX6 scoliosis) |
| 7q11.23 (`r7`) | chr7:72,300,000-74,925,000 | 1,112,722 | Williams-Beuren syndrome (ELN, GTF2I); NCF1 chronic granulomatous disease |

Two loci differ from the bounds first proposed. SMN starts at 69.4 Mb,
not 70.0 Mb, because the SD block containing SMN2 begins at 69.53 Mb. 7q11.23
runs to 74.925 Mb, not 74.4 Mb, so that it includes the telomeric LCR block
with GTF2I, NCF1 and GTF2IRD2 (Ensembl 112 puts GTF2I at 74.65-74.76 Mb and
NCF1 at 74.77-74.79 Mb); the end falls in a 2 kb gap between two SD intervals.

**Calls.** The VCFs (35 GB and 63 GB) have no index. `pipeline/benchmark/frontier/e2.py
subset` finds each locus by bisecting over byte offsets with HTTP range
requests: from an offset it finds the next BGZF block, reads the first whole
record, and compares its position with the locus start. It then streams only
the locus and keeps HG00673, HG00733 and HG002, renaming `GRCh38#0#chrN` to
`chrN`. Each locus took 2 to 10 minutes on a GitHub runner, without downloading
the whole file.

**Truth.** The same scripts as Tier 4 (`tier4/truth.sh`): dipcall-style calls
from HPRC's release 2 winnowmap alignments of each HG00673 and HG00733
haplotype to GRCh38 (`tier3/truth_calls.py`, callable where exactly one long
alignment covers the reference), and the GIAB HG002 Q100 v5.0q benchmark for
HG002 (`tier4/giab_truth.py`). GIAB coverage differs a lot between loci:

| Locus | GIAB small-variant benchmark bp in locus | of which in SDs |
|---|---|---|
| 22q11.2 | 2,018,147 | 194,679 |
| 17q21.31 | 0 (HG002 not scored, as in Tier 4) | 0 |
| SMN1/SMN2 | 150,650 | 0 |
| 16p11.2 | 2,139,963 | 969,695 |
| 7q11.23 | 2,522,516 | 1,025,013 |

**Scoring.** `tier3/score_vs_truth.py`, unchanged except for a `--vcf` input
that skips `vg deconstruct`. The calls go through `vcfbub` (or not), then
`bcftools view -a -c 1` (drop alleles none of the three samples carries),
`vcfwave`, one haploid VCF per haplotype, `bcftools norm`, and `truvari bench`
inside each haplotype's callable BED, for all sizes and for SVs of 50 bp or
more, with calls split by whether they sit in a GIAB SD. Three variants of
the calls:

- **released**: every record, all nesting levels, no `vcfbub`;
- **a10k**: `vcfbub -l 0 -a 10000`;
- **a100k**: `vcfbub -l 0 -a 100000` (PGGB's default).

**No-calls.** For each haplotype, the share of top-level records (`LV=0`)
where its allele is `.`, inside and outside SDs (`e2.py nocalls`).

**HG002 phase.** The released HG002 genotypes were scored with GIAB's
haplotypes in both orders. As-is order gives F1 0.946 to 0.985 in 22q11.2,
SMN and 7q11.23 (p98-k311, a10k); the swapped order gives 0.467 to 0.640.
So the release's first HG002 haplotype is GIAB's hap 1 (paternal), and all
HG002 numbers below use that order.

Run: GitHub Actions run 46223357278 (stage `frontier-e2`), summary in
[`docs/frontier_runs/frontier_e2_rep1.json`](frontier_runs/frontier_e2_rep1.json).
All numbers below come from that file, rounded to three decimals.

## Results

F1 for all variant sizes over the six haplotypes (four in 17q21.31), unless
stated. "In SDs" and "outside SDs" split the same comparison by GIAB SD.

| Locus | Build | F1 all: released / a10k / a100k | F1 in SDs: released / a10k | F1 outside SDs (a10k) | Recall / precision in SDs (a10k) | SV F1 (a10k) | HG002 vs GIAB, hap 1 / hap 2 (a10k) | No-call share in SDs (range over 6 haplotypes) |
|---|---|---|---|---|---|---|---|---|
| 22q11.2 | p98-k311 | 0.890 / 0.885 / 0.885 | 0.696 / 0.647 | 0.971 | 0.505 / 0.899 | 0.790 | 0.971 / 0.968 | 2.1% to 5.7% |
| 22q11.2 | p95-k79 | 0.858 / 0.859 / 0.862 | 0.592 / 0.577 | 0.967 | 0.478 / 0.730 | 0.736 | 0.958 / 0.954 | 0.9% to 3.9% |
| 17q21.31 | p98-k311 | 0.876 / 0.819 / 0.820 | 0.822 / 0.710 | 0.955 | 0.637 / 0.801 | 0.667 | not scored | 0.5% to 15.4% |
| 17q21.31 | p95-k79 | 0.797 / 0.743 / 0.744 | 0.711 / 0.616 | 0.935 | 0.678 / 0.565 | 0.667 | not scored | 0.2% to 2.1% |
| SMN1/SMN2 | p98-k311 | 0.704 / 0.701 / 0.694 | 0.644 / 0.638 | 0.960 | 0.529 / 0.803 | 0.524 | 0.985 / 0.981 | 0.6% to 0.9% |
| SMN1/SMN2 | p95-k79 | 0.708 / 0.706 / 0.700 | 0.654 / 0.647 | 0.951 | 0.539 / 0.810 | 0.583 | 0.977 / 0.961 | 0.5% to 0.9% |
| 16p11.2 | p98-k311 | 0.886 / 0.618 / 0.596 | 0.819 / 0.255 | 0.883 | 0.148 / 0.940 | 0.562 | 0.630 / 0.785 | 0.1% to 0.3% |
| 16p11.2 | p95-k79 | 0.732 / 0.738 / 0.740 | 0.568 / 0.566 | 0.953 | 0.586 / 0.546 | 0.641 | 0.709 / 0.671 | 0.2% to 0.8% |
| 7q11.23 | p98-k311 | 0.932 / 0.928 / 0.929 | 0.913 / 0.895 | 0.953 | 0.863 / 0.928 | 0.903 | 0.946 / 0.948 | 0.7% to 1.1% |
| 7q11.23 | p95-k79 | 0.870 / 0.873 / 0.873 | 0.782 / 0.773 | 0.954 | 0.847 / 0.712 | 0.820 | 0.884 / 0.894 | 0.3% to 0.6% |

Truth SVs (50 bp or more, all haplotypes): 159 in 22q11.2, 9 in 17q21.31, 43
in SMN, 87 in 16p11.2, 102 in 7q11.23. The 17q21.31 SV figures rest on 9
SVs and should not be ranked.

Our Tier 4 graphs of the same two loci, same truth and same haplotypes, at
`-p 98 -s 10000 -k 47`, `vcfbub -a 10000`, replicates 1 / 2
(`docs/tier4_runs/tier4_hard_n6_p98_rep{1,2}.json`):

| Locus | Graph | F1 all | F1 in SDs | Recall / precision in SDs (rep 1) | F1 outside SDs (rep 1) | HG002 hap 1 / hap 2 (rep 1) |
|---|---|---|---|---|---|---|
| 22q11.2 | Tier 4 chunked (windows0) | 0.968 / 0.968 | 0.947 / 0.946 | 0.935 / 0.958 | 0.978 | 0.982 / 0.982 |
| 22q11.2 | Tier 4 monolithic | 0.944 / 0.943 | 0.869 / 0.868 | 0.863 / 0.876 | 0.979 | 0.982 / 0.982 |
| 22q11.2 | HPRC release 2, p98-k311 | 0.885 | 0.647 | 0.505 / 0.899 | 0.971 | 0.971 / 0.968 |
| 17q21.31 | Tier 4 chunked (windows0) | 0.939 / 0.938 | 0.919 / 0.917 | 0.877 / 0.964 | 0.965 | not scored |
| 17q21.31 | Tier 4 monolithic | 0.857 / 0.854 | 0.789 / 0.785 | 0.830 / 0.752 | 0.954 | not scored |
| 17q21.31 | HPRC release 2, p98-k311 | 0.819 | 0.710 | 0.637 / 0.801 | 0.955 | not scored |

### What the numbers show

- **Outside SDs the released calls are as good as ours.** F1 outside SDs is
  0.94 to 0.97 in every locus and build (0.88 only where `vcfbub` removes
  calls in 16p11.2), close to Tier 4's 0.95 to 0.98.
- **Inside SDs they are much worse, in every locus.** With `-a 10000`, F1 in
  SDs is 0.65 (22q11.2), 0.71 (17q21.31), 0.64 (SMN), 0.26 (16p11.2, 0.82
  without `vcfbub`) and 0.90 (7q11.23) for the current build. In 22q11.2 and
  17q21.31 this is below both of our Tier 4 graphs, including the monolithic
  one (0.87 and 0.79), scored against the same truth.
- **The main failure in the current build is missed variants.** In SDs,
  p98-k311's precision is 0.80 to 0.94 but its recall is 0.51 in 22q11.2,
  0.53 at SMN and 0.64 in 17q21.31. About half of the truth variants inside the
  22q11.2 and SMN duplications match no call.
- **The earlier `-k 79` build adds false calls in SDs.** Its precision in
  SDs is lower than p98-k311's in four of five loci (0.73 against 0.90 in
  22q11.2, 0.57 against 0.80 in 17q21.31, 0.55 against 0.94 in 16p11.2,
  0.71 against 0.93 in 7q11.23; equal at SMN, 0.81 against 0.80). This is
  the pattern expected when shorter matches let paralogous copies merge, as
  in our own `-k 29`/`-k 47` monolithic graphs. The longer `-k 311` removes
  most of these false calls but does not recover the missing ones.
- **The vcfbub trap is in the released 16p11.2 calls.** In p98-k311 the
  locus has only 983 top-level records inside SDs (10,626 in p95-k79):
  most SD variation sits inside large top-level bubbles. `vcfbub -l 0`
  with `-a 10000` or `-a 100000` drops those bubbles and SD recall falls to
  0.15 (0.14), F1 overall from 0.886 to 0.618 (0.596), and HG002's F1 against
  GIAB to 0.630 / 0.785. Anyone filtering the release the way PGGB's own
  pipeline does would lose most calls in the 16p11.2 duplications. The other
  loci change by at most 0.06 between the three variants.
- **No-calls are confined to SDs.** Outside SDs the share of top-level
  records with a no-call is 0 in every locus and haplotype, except in
  17q21.31 (at most 1.8%, HG002 hap 1 in p98-k311). Inside SDs it reaches
  5.7% in 22q11.2 and 15.4% for HG002 hap 1 in 17q21.31 (p98-k311). A no-call
  means the haplotype's path does not give an allele at that site, which a
  clinical pipeline would read as missing data.
- **HG002 against GIAB looks better than the assembly-based truth, because
  GIAB leaves out most of the hard sequence.** At SMN, GIAB covers 150 kb of
  the 2.1 Mb locus and none of its SDs, so HG002's 0.98 measures only unique
  flanking sequence. In 16p11.2 and 7q11.23, where GIAB covers most SDs,
  HG002's F1 is 0.63 to 0.95 depending on build and filter.

### Collapsed paralogs in the released chr22 graph

`e2.py revisits` streamed the released `p98-k311` chr22 GFA
(`20251014_hprc25272.p98-k311.chr22.gfa.zst`, 3.5 GB) and measured, as
Tier 3's `path_revisits.py` does, how much of each path re-enters nodes it
already used: the GRCh38 path over 22q11.2, and each haplotype's contig
from its first to its last step on a node that GRCh38 visits once inside
the locus (job `e2-gfa`, run 46226042318, merged into the same summary JSON).

| Path over 22q11.2 | bp | Share of bp revisiting nodes |
|---|---|---|
| GRCh38 | 2,900,111 | 11.8% |
| HG00673 hap 1 / hap 2 | 4,185,337 / 4,003,076 | 14.2% / 12.2% |
| HG00733 hap 1 / hap 2 | 4,018,611 / 4,177,820 | 12.4% / 15.6% |
| HG002 hap 1 / hap 2 | 4,396,292 / 3,492,144 | 19.8% / 26.2% |

For comparison, at `-p 98 -k 47` our Tier 4 monolithic 22q11.2 graph had
9.25% for GRCh38 and 5.8% to 9.7% for these haplotypes, and the chunked graph
1.5% and 1.1% to 5.5% (`tier4_hard_n6_p98_rep1.json`). So the released
graph merges more of the LCR22 copies than either of our graphs, despite
its longer minimum match length. The haplotype spans are cut by a different
rule than Tier 4's projected contigs, so the comparison is approximate; the
GRCh38 path covers the same 2.9 Mb in both.

## Genes in the affected sequence

Protein-coding genes (Ensembl 112) with more than half of their length in a
GIAB SD inside each locus, where the released calls score worst. The
disorders listed are the standard clinical associations of these loci, not
something this experiment tested.

| Locus | F1 in SDs vs outside (p98-k311, a10k) | Genes mostly inside SDs | Clinical relevance |
|---|---|---|---|
| SMN1/SMN2 | 0.638 vs 0.960 | SMN1, SMN2, NAIP, GTF2H2, GTF2H2C, SERF1A, SERF1B | SMN1 loss causes spinal muscular atrophy; SMN2 copy number modifies severity and guides treatment; NAIP deletions occur in severe SMA |
| 22q11.2 | 0.647 vs 0.971 | PRODH, DGCR6, DGCR6L, RTN4R, HIC2, RIMBP3, RIMBP3B, TMEM191C, FAM246A/B/C, CCDC188, LRRC74B | LCR22 duplications bound the 22q11.2 deletion (TBX1, CRKL, COMT lie in unique sequence between them); PRODH variants cause hyperprolinemia type I |
| 17q21.31 | 0.710 vs 0.955 | LRRC37A, LRRC37A2, ARL17A, ARL17B, NSF, PLEKHM1, ARHGAP27 | The duplications flank KANSL1 (Koolen-de Vries syndrome) and MAPT and mediate the 17q21.31 deletion and the H1/H2 inversion; 15.4% of HG002 hap 1's SD sites are no-calls |
| 16p11.2 | 0.255 vs 0.883 (0.819 vs 0.954 without vcfbub) | SULT1A1-SULT1A4, NPIPB6-NPIPB13, BOLA2, BOLA2B, SLX1A, SLX1B, EIF3C, EIF3CL | SDs at BP1-BP5 mediate recurrent deletions and duplications (BP4-BP5 includes TBX6, KCTD13, MAPK3; BP2-BP3 includes SH2B1); SULT1A1 copy number affects drug metabolism |
| 7q11.23 | 0.895 vs 0.953 | NCF1, GTF2IRD2, NSUN5, TRIM50, POM121, TYW1B, SPDYE8-SPDYE12, TRIM74 | Flanking LCRs mediate the Williams-Beuren deletion (ELN, GTF2I, LIMK1 in unique sequence); NCF1 loss causes autosomal recessive chronic granulomatous disease and is hard to call because of its pseudogenes |

7q11.23 is the locus where the current build does best (0.895 in SDs), so the
SD problem is not uniform: it is worst at SMN, 22q11.2 and (with `vcfbub`)
16p11.2.

## Caveats

- **The truth is itself uncertain inside SDs.** The HG00673 and HG00733 truth
  comes from assembly-to-GRCh38 alignments and is scored only where one long
  alignment covers the reference; an alignment to the wrong paralog would
  make the truth wrong. The same truth gave our Tier 4 graphs 0.95 (22q11.2)
  and 0.92 (17q21.31) F1 in SDs, so it does not by itself cap F1 near 0.65,
  but we have no independent truth for SMN, 16p11.2 and 7q11.23 SDs beyond
  GIAB's partial coverage.
- **Not a like-for-like comparison with Tier 4.** The released graph holds
  233 samples and was built genome-wide with different PGGB settings and
  versions; our Tier 4 graphs hold six haplotypes of one region. The
  comparison shows that the released calls are less accurate in these SDs
  than graphs we built, not which difference causes it.
- **Our processing of the released VCF.** We drop alleles none of the three
  samples carries before `vcfwave` and score all nesting levels in the
  "released" variant. Other reasonable processing (top level only, no
  `vcfwave`) would give different absolute numbers.
- **GIAB's HG002 calls come from the same Q100 assembly that is in the
  graph**, so they test whether the graph reproduces that assembly. GIAB
  has no benchmark regions in 17q21.31 and none in the SMN SDs.
- **Three samples, one run.** The scoring is deterministic for fixed inputs,
  but six haplotypes are a small sample of the 233, and HG00673 and
  HG00733 were chosen for earlier tiers, not for these loci.
- **No-call share counts top-level records, not bp**, and the CONFLICT flag
  in the VCF is per sample, not per haplotype.

## Reproduce

Dispatch `.github/workflows/experiment.yml` with stage `frontier-e2` on this
branch. Jobs: `e2-truth` (truth for the five loci), `e2-score` (one job per
build and locus: subset, no-calls, scoring), `e2-gfa` (path revisits in the
chr22 graph) and `e2-summary`, which commits
`docs/frontier_runs/frontier_e2_rep<rep>.json`. `from_run` re-summarizes an
earlier run's scores without recomputing them.
