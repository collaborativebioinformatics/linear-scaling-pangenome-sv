# Frontier held-out test: PanGenie panels from path-walk and from vg deconstruct, on a sample not in the graph

Gate review must-fix 2 ([FRONTIER_GATE1_REVIEW.md](FRONTIER_GATE1_REVIEW.md)): every haplotype scored so far
was in the graph, so path-walk was in part reading back its own input. The use that matters for a reference
pangenome is genotyping a new sample from short reads. This test builds the 22q11.2 graph without HG00733,
makes two PanGenie panels from that one graph, genotypes HG00733's Illumina reads with each, and scores the
genotypes against HG00733's assembly truth.

Question: inside the 22q11.2 segmental duplications (chr22:18.6-21.5 Mb, `sets.py` r22), does a panel
made by path-walk calling give better genotypes for a held-out sample than a panel made by vg deconstruct?

Run summary: [`frontier_runs/frontier_heldout_rep1.json`](frontier_runs/frontier_heldout_rep1.json)
(workflow stage `frontier-heldout`, run 46289852817). Every number below is from that file.

## Design

**Panel samples.** [`tier4/haps_heldout.tsv`](../pipeline/benchmark/tier4/haps_heldout.tsv): 20 HPRC
release 2 samples (40 haplotypes) whose two haplotypes each cover chr22:18.55-21.55 Mb with one
minigraph-cactus GRCh38 chain. The selection is Tier 2's
[`select_samples.py`](../pipeline/benchmark/tier2/select_samples.py) run on r22 (default 50 kb pad):
213 of the 217 release 2 samples listed in the HPRC bucket on 2026-11-29 were eligible. The order is
HG00733, HG00673, then the seeded draw (seed 1); HG00733 was then removed, leaving HG00673 and 19 drawn
samples. HG00733's parents (HG00731, HG00732) are not in the panel. HG002 is not in it.
(The release index CSV lives on GitHub, which this container cannot reach, so the assembly-to-haplotype
table was rebuilt from the bucket listing: `pat`/`hap1` is haplotype 1, `mat`/`hap2` is haplotype 2, as
in `haps_hard.tsv`.)

**Graph.** One monolithic PGGB build of GRCh38 chr22:18.6-21.5 Mb plus the 40 panel haplotype slices
(Tier 4 projection with `prep_sample.sh` and `chunk_fasta.py`), `pggb -p 98 -s 10000 -k 47` with the
repository's numeric `-B 100000000`, pinned PGGB v0.6.0 image. All 20 samples fitted on one runner, so
no smaller panel was needed: 41 paths, 4,440.8 s wall, 16,541.3 CPU s, peak RSS 10,559.9 MB on a 4-vCPU,
16 GB runner.

**Two panels from the same graph.**
- *deconstruct*: `vg deconstruct -P GRCh38 -a`, `vcfbub -l 0 -a 10000`, `vcfwave -I 1000`
  (`score_vs_truth.graph_vcf`, as in every earlier deconstruct score).
- *path-walk*: [`pathwalk_call.py`](../pipeline/benchmark/frontier/pathwalk_call.py) on every panel
  haplotype (with the inversion fix from [FRONTIER_VALIDATION.md](FRONTIER_VALIDATION.md)).

Both are phased per-haplotype records that can overlap. PanGenie needs non-overlapping multi-allelic
bubbles, so both go through the same converter,
[`heldout.py bubbles`](../pipeline/benchmark/frontier/heldout.py): records that overlap or lie closer
than 31 bp (PanGenie's k-mer size) form one bubble; each haplotype's allele is GRCh38 over the bubble with
that haplotype's own records applied; the distinct sequences are the ALT alleles; one GRCh38 base anchors
each bubble. A haplotype that is `.` at any merged record is `.` in the bubble, and bubbles with more than
20% of haplotypes missing are dropped, the filter HPRC applied before PanGenie. A side table keeps which
original records make each allele. No script was copied from PanGenie or the HGSVC pipelines: GitHub
pages are not reachable from this container, so the converter was written here from PanGenie's stated
input requirements (phased, multi-sample, non-overlapping, sequence-resolved) and checked on a toy panel
(below). Unit tests: `tests/test_heldout.py`.

**Reads.** 1000 Genomes 30x NovaSeq CRAMs (NYGC, GRCh38 with alt contigs, decoys and HLA), from the
`1000genomes` S3 bucket: HG00733 is ERR3988823, HG00673 is ERR3988814 (both in the 698 related-samples
set). Extracted with samtools 1.22.1: reads aligned to chr22:18,000,001-22,000,000, every read aligned to
the nine chr22 alt contigs, and the unplaced unmapped reads (`*`); secondary, supplementary, duplicate
and QC-fail records excluded (`-F 0xF00`). Read counts are in the JSON (`reads`).

**Genotyping.** PanGenie 4.2.1 (biocontainer `quay.io/biocontainers/pangenie:4.2.1--h077b44d_0`, pinned by
digest in the JSON), `PanGenie-index` on the panel and chr22, then `PanGenie` on the reads with default
settings except the jellyfish hash size (`-e 400000000`; the default 3e9 needs 17 GB). Before the long
jobs, the same image genotyped a toy panel with and without a `.` allele correctly. No genotype-quality
filter was applied.

**Scoring.** `heldout.py primitives` maps each bubble genotype back to the panel's own records (a record
on both called alleles is 1/1, on one is 0/1). `heldout.py score` makes HG00733's diploid truth from the
two haplotype truth sets of `tier4/truth.sh` (dipcall-style calls from HPRC's winnowmap GRCh38
alignments), inside the intersection of the two haplotypes' callable BEDs, and runs `truvari bench` with
`tier3/score_vs_truth.py`'s settings (left-aligned with bcftools norm, `--pick multi --refdist 500
--pctseq 0.7 --pctsize 0.7`; SVs at 50 bp and up). Calls are split by GIAB v3.3 segmental duplications.
Genotype concordance is the share of matched calls whose zygosity matches the truth (truvari `GTMatch`).
The panel ceiling is the share of truth variants whose normalised allele (position, REF, ALT after
bcftools norm) is exactly one of the panel's alleles, so a panel cannot be expected to recall more than
that in exact terms (truvari's looser matching can exceed it slightly for indels and SVs).

## Panels

Both panels come from the same 41-path graph and cover the same 40 haplotypes.

| | deconstruct | path-walk |
|---|---|---|
| Input records (per-haplotype calls) | 31,349 | 29,968 |
| Clusters after merging | 15,546 | 14,864 |
| Dropped: more than 20% of haplotypes missing | 795 | 0 |
| Bubbles given to PanGenie | 14,751 | 14,864 |
| ALT alleles | 23,638 | 23,723 |
| Records left out of a haplotype's allele because they overlap one already applied | 1 | 3,829 |
| Distinct normalised alleles (for the ceiling) | 24,657 | 29,463 |

Two converter effects work against each panel and should be read with the results. The missing-allele
filter removed 795 deconstruct bubbles (haplotypes that do not traverse a snarl are `.` in vg's output);
path-walk writes no `.`. In the other direction, 3,829 path-walk records overlapped another record of the
same haplotype (for example an SNV and an indel anchored on the same base) and were left out of that
haplotype's allele, so they could not be genotyped; this removes path-walk alleles and cannot add any.

## Reads

| Sample | Reads on chr22:18-22 Mb and the chr22 alt contigs | Unplaced unmapped reads |
|---|---|---|
| HG00733 (held out) | 922,123 | 97,524 |
| HG00673 (in the graph) | 883,452 | 136,654 |

## Results: HG00733, not in the graph

Diploid scoring inside HG00733's callable region (2,401,692 bp, both haplotypes callable). SD = inside a
GIAB v3.3 segmental duplication.

| All sizes | deconstruct panel | path-walk panel |
|---|---|---|
| F1, all | 0.9130 | 0.9480 |
| F1, inside SDs | 0.8538 | 0.9465 |
| F1, outside SDs | 0.9381 | 0.9487 |
| Recall / precision, inside SDs | 0.7959 / 0.9208 | 0.9401 / 0.9531 |
| Recall / precision, outside SDs | 0.9132 / 0.9644 | 0.9389 / 0.9587 |
| TP / FN (truth), inside SDs | 1,248 / 320 | 1,474 / 94 |
| FP (calls), inside SDs | 105 | 72 |
| Genotype concordance, all matched calls | 0.9663 (4,238 / 4,386) | 0.9611 (4,595 / 4,781) |
| Genotype concordance, inside SDs | 0.9197 (1,122 / 1,220) | 0.9275 (1,356 / 1,462) |

| SVs (50 bp and up) | deconstruct panel | path-walk panel |
|---|---|---|
| Truth SVs in truvari's SV pass (inside SDs) | 34 (13) | 34 (13) |
| TP / FN, all | 17 / 17 | 22 / 12 |
| F1, all | 0.5818 | 0.6725 |
| TP / FN, inside SDs | 2 / 11 | 7 / 6 |
| F1, inside SDs | 0.2353 | 0.5419 |

(Truvari's SV pass counts 34 truth SVs, TP + FN; the ceiling table counts truth variants with a REF/ALT
length difference of 50 bp or more by start position and finds 35, 14 in SDs.)

**Panel ceiling** (share of HG00733's truth variants whose exact normalised allele is in the panel):

| | deconstruct panel | path-walk panel |
|---|---|---|
| All sizes, all | 0.8492 (4,337 / 5,107) | 0.9344 (4,772 / 5,107) |
| All sizes, inside SDs | 0.7489 (1,175 / 1,569) | 0.9414 (1,477 / 1,569) |
| All sizes, outside SDs | 0.8937 (3,162 / 3,538) | 0.9313 (3,295 / 3,538) |
| SVs, all | 0.3429 (12 / 35) | 0.4857 (17 / 35) |
| SVs, inside SDs | 0.1429 (2 / 14) | 0.3571 (5 / 14) |

Most of the SD difference is in what the panel contains. Inside SDs the deconstruct panel holds 0.7489 of
HG00733's alleles exactly and the path-walk panel 0.9414; PanGenie's SD recall (0.7959 and 0.9401) sits close
to each ceiling. Where both panels hold an allele, PanGenie's genotypes are about equally good: SD
genotype concordance 0.9197 against 0.9275, and overall 0.9663 against 0.9611 (deconstruct slightly
higher). Precision inside SDs is also higher with the path-walk panel (0.9531 against 0.9208), so the
extra recall did not come with more false calls there. Outside SDs the two panels are close (F1 0.9381
against 0.9487).

## In-graph control: HG00673 (its haplotypes are in the panel)

Same steps; HG00673 is labelled `in_graph_control` in the JSON. Callable region 2,430,343 bp.

| | deconstruct panel | path-walk panel |
|---|---|---|
| F1, all | 0.9313 | 0.9749 |
| F1, inside SDs | 0.8557 | 0.9617 |
| F1, outside SDs | 0.9677 | 0.9817 |
| Genotype concordance, inside SDs | 0.8876 | 0.9420 |
| SV F1, all (TP / FN) | 0.4671 (13 / 21) | 0.6725 (22 / 12) |
| Panel ceiling, all / inside SDs | 0.8736 / 0.7506 | 0.9674 / 0.9553 |

For each panel the held-out sample scores below the in-graph sample (overall F1 0.9130 against 0.9313 with
deconstruct, 0.9480 against 0.9749 with path-walk), as expected when the sample's own haplotypes are not
in the panel. The ordering of the two panels is the same in both samples.

## What this does and does not show

In this one test, a PanGenie panel built from path-walk calls genotyped a sample that is not in the graph
better inside the 22q11.2 SDs than a panel built from vg deconstruct (F1 0.9465 against 0.8538), mainly
because the path-walk panel contains more of the sample's alleles (ceiling 0.9414 against 0.7489). This
answers the gate review's objection that path-walk was only reading back haplotypes stored in the graph:
HG00733's haplotypes were not in it, and the truth is HG00733's own assembly.

Limits:
- **One held-out sample, one locus, one graph setting** (22q11.2, 40 haplotypes, `-p 98 -s 10000 -k 47`,
  one PanGenie version with default settings and no GQ filter). No interval can be put on the difference;
  the second sample is an in-graph control, not a replicate.
- **The truth is still alignment-based.** HG00733's truth is dipcall-style calling from HPRC's winnowmap
  alignments, and path-walk places sequence by colinear chaining, which is a similar rule (gate review
  must-fix 1). That risk is smaller here, because PanGenie genotypes from read k-mers and the panel holds
  other people's haplotypes, but alleles placed the same way by path-walk and by winnowmap still count as
  matches. Only the callable part of the region is scored (2,401,692 bp for HG00733); SD
  sequence that the truth cannot call is not assessed.
- **Reads were restricted** to chr22:18-22 Mb, the chr22 alt contigs and the unplaced unmapped reads.
  Reads from paralogous sequence elsewhere in the genome (for example LCR22 copies distal to 22 Mb) are
  absent, which makes PanGenie's k-mer counts cleaner than a whole-genome run would. This applies to both
  panels equally but may raise both sets of numbers.
- **Converter choices** (31 bp merge distance, the 20% missing-allele filter, overlapping records left
  out) are ours, not taken from PanGenie's or HGSVC's scripts; they cut 795 deconstruct bubbles and 3,829
  path-walk records (above). A rerun without the missing filter, or with deconstruct bubbles passed to
  PanGenie unsplit, would show how much of the deconstruct ceiling gap they explain.
- **SV counts are small** (34 truth SVs in truvari's SV pass, 13 of them in SDs); the SV rows are counts, not rates to quote.
- The ceiling is exact-allele; truvari matching is looser, so recall can exceed it slightly (deconstruct
  SD recall 0.7959 against ceiling 0.7489).

## Runs

- 46289102261: cancelled; no PanGenie 3.x biocontainer tag was active on quay.io (only 4.2.1).
- 46289227325: PanGenie 4.2.1 stopped on the toy panel (default jellyfish hash asked for 17 GB); reads,
  truth and projection jobs completed. Its partial summary was overwritten by the next run.
- 46289852817: complete; `frontier_heldout_rep1.json`.

## Fairness rerun without the missing-haplotype filter (run 46350486301)

The first run dropped bubbles with more than 20% of panel haplotypes missing. That filter removed 795 deconstruct bubbles and none of the path-walk records, so it may have handicapped the standard panel. The rerun keeps every bubble (`max_missing = 1`, `docs/frontier_runs/frontier_heldout_repmm1.json`):

| HG00733 (held out) | deconstruct, filtered | deconstruct, unfiltered | path-walk, unfiltered |
|---|---|---|---|
| F1, all | 0.913 | 0.936 | 0.948 |
| F1, inside SDs | 0.854 | 0.914 | 0.947 |
| Genotype concordance inside SDs | 0.920 | 0.901 | 0.930 |
| Panel ceiling inside SDs | 0.749 | 0.887 | 0.940 |
| SV F1 (35 truth SVs) | 0.582 | 0.783 | 0.882 |

The filter explained about two thirds of the original gap. Inside the SDs, path-walk still leads after the rerun: F1 0.947 vs 0.914, and the panel ceiling is 0.940 vs 0.887. These are still single-sample numbers with no interval, and the unfiltered numbers are the ones to quote.

## Three samples held out (run 46365370981)

`leave_out = HG00673`, `max_missing = 1`; panel of 19 release 2 samples (38 haplotypes), a fresh PGGB build of the same 22q11.2 region. HG00733 and HG00673 are scored against their assembly truth; HG002 is scored against GIAB Q100 v5.0q, which does not come from our pipeline. `docs/frontier_runs/frontier_heldout_reploo3.json`.

| Held out | Panel | F1, all | F1, inside SDs | GT concordance, SDs | Panel ceiling, SDs | SV F1 |
|---|---|---|---|---|---|---|
| HG00733 | deconstruct | 0.934 | 0.917 | 0.922 | 0.892 | 0.781 |
| HG00733 | path-walk | 0.948 | 0.951 | 0.925 | 0.947 | 0.787 |
| HG00673 | deconstruct | 0.942 | 0.909 | 0.867 | 0.866 | 0.655 |
| HG00673 | path-walk | 0.954 | 0.942 | 0.929 | 0.935 | 0.663 |
| HG002 (GIAB) | deconstruct | 0.783 | 0.809 | 0.765 | 0.922 | 0.536 |
| HG002 (GIAB) | path-walk | 0.793 | 0.803 | 0.678 | 0.955 | 0.640 |

- **HG00733 replicates.** On a new graph and a smaller panel, the in-SD gap is 0.917 vs 0.951, against 0.914 vs 0.947 in the fairness rerun.
- **HG00673, newly held out, shows the same gap.** In-SD F1 0.909 vs 0.942, and genotype concordance inside SDs 0.867 vs 0.929, the largest genotype difference so far.
- **HG002 does not answer the question yet.** Recall is about 0.70 inside and outside SDs, though the panel ceiling is above 0.92, so the reads limit it, not the panels. The GIAB 60x file gave 561,095 region reads after subsampling, against about 900,000 for the 1000 Genomes samples: the 67x estimate came from one 1 kb window, so the sample ran at roughly 19x. The 2014 HiSeq reads also brought 34.8 million unmapped reads (about 100,000 for the others). GIAB's benchmark also covers only 399 SD variants here (about 1,600 to 1,700 for the assembly truths), because v5.0q excludes much of 22q11.2's duplicated sequence. HG002 was rerun with the read count matched to the other samples (next section).
- SV counts stay small (34 to 47 truth SVs per sample); the SV column is for direction only.

## Replicate with HG002 at matched read depth (run 46382662330)

Same design, a third PGGB build; HG002 subsampled at 0.72, which gave 899,154 region reads (HG00673 883,452, HG00733 922,123). `docs/frontier_runs/frontier_heldout_reploo3b.json`.

| Held out | Panel | F1, all | F1, inside SDs | GT concordance, SDs | Panel ceiling, SDs | SV F1 |
|---|---|---|---|---|---|---|
| HG00733 | deconstruct | 0.935 | 0.915 | 0.917 | 0.892 | 0.715 |
| HG00733 | path-walk | 0.948 | 0.944 | 0.923 | 0.945 | 0.756 |
| HG00673 | deconstruct | 0.941 | 0.911 | 0.877 | 0.869 | 0.590 |
| HG00673 | path-walk | 0.953 | 0.943 | 0.912 | 0.943 | 0.746 |
| HG002 (GIAB) | deconstruct | 0.789 | 0.814 | 0.773 | 0.925 | 0.523 |
| HG002 (GIAB) | path-walk | 0.800 | 0.816 | 0.732 | 0.955 | 0.601 |

**Across five held-out measurements on assembly truth** (HG00733 on three graphs, HG00673 on two), the in-SD F1 gap is 0.029 to 0.034 every time: deconstruct 0.909-0.917, path-walk 0.942-0.951. The replicates measure graph-build noise, not new people, so this is two samples, not five.

**HG002 against GIAB shows no in-SD difference** (0.814 vs 0.816) and lower path-walk genotype concordance (0.732 vs 0.773). Matching read depth did not lift recall (0.76 in and out of SDs, ceiling 0.92), so depth was not the cause. The suspect is the read set itself: the GIAB file's unplaced bin held 55.6 million reads (about 2.7x of the genome) against about 100,000 in the 1000 Genomes CRAMs, which would inflate PanGenie's counts for any panel k-mer that also occurs elsewhere in the genome, and the SDs are exactly such sequence. A rerun with region reads only for HG002 tested that (next section).

## HG002 with region reads only (run 46403695658)

The unplaced bin was the cause. With HG002's 55.6 million unplaced reads dropped (region reads only, 899,154), HG002's recall against GIAB rose from 0.76 to 0.93-0.94, and the path-walk advantage appears on the independent truth too. `docs/frontier_runs/frontier_heldout_reploo3c.json`; HG00733 and HG00673 are a fourth and third graph replicate.

| Held out | Panel | F1, all | F1, inside SDs | GT concordance, SDs | Panel ceiling, SDs | SV F1 |
|---|---|---|---|---|---|---|
| HG002 (GIAB Q100) | deconstruct | 0.948 | 0.949 | 0.978 | 0.922 | 0.618 |
| HG002 (GIAB Q100) | path-walk | 0.954 | 0.966 | 0.968 | 0.955 | 0.745 |
| HG00733 | deconstruct | 0.934 | 0.916 | 0.922 | 0.891 | 0.781 |
| HG00733 | path-walk | 0.948 | 0.948 | 0.922 | 0.945 | 0.783 |
| HG00673 | deconstruct | 0.940 | 0.908 | 0.872 | 0.865 | 0.590 |
| HG00673 | path-walk | 0.953 | 0.944 | 0.920 | 0.940 | 0.703 |

- **On GIAB's truth the in-SD gap is 0.017** (0.949 vs 0.966), about half the 0.029-0.036 seen on assembly truth. GIAB v5.0q covers only 399 SD variants here, the more tractable part of the duplications, so a smaller gap is what one would expect if the gain sits in the hardest copies.
- **Genotype concordance inside SDs is not better with path-walk for HG002** (0.968 vs 0.978) or HG00733 (0.922 vs 0.922); the gain is in finding the variant, not in its zygosity. HG00673 is the exception (0.920 vs 0.872).
- **SV F1 rises with path-walk for all three** (HG002 0.618 to 0.745), but the counts are 34 to 47 truth SVs per sample.
- **Disclosure:** the HG002 read handling was changed twice after seeing results (depth, then the unplaced bin). Both changes bring HG002's read set into line with the 1000 Genomes samples' and apply to both panels equally, and neither touches the callers.

### Where this leaves the held-out test (revised after the advisor review, `docs/FRONTIER_HELDOUT_REVIEW.md`)

**Supported claim, worded narrowly:** with reads restricted to the region, PanGenie calls from a path-walk panel have higher recall and precision than calls from a vg deconstruct panel in the callable SD sequence of 22q11.2, in all three held-out people. This is variant detection, not zygosity.

- **Three people, not eight comparisons.** The graph-build replicates share reads and truth (HG00733 path-walk in-SD F1 0.944 to 0.951) and show build noise only. Three of three agreeing is a one-sided sign-test p of 0.125.
- **HG002 counts only after a post hoc read-set change.** With the earlier read sets it gave -0.006 (run 46365370981) and +0.002 (run 46382662330). On the final read set the GIAB gain is small in counts: 382 of 399 SD truth variants found against 379, with 10 false calls against 20.
- **Genotype-exact recall favours path-walk in all three:** genotype-correct SD calls 368 vs 359 (HG002), 1,355 vs 1,264 (HG00733), 1,541 vs 1,351 (HG00673), run 46403695658. Conditional concordance alone hides this.
- **Open threats, ranked:** (1) region-only reads and a chr22-only PanGenie index are not a clinical setup, and the read-handling effect on HG002 (recall 0.93 vs 0.76) was 5 to 10 times the panel effect; (2) truvari matching is not haplotype-aware for small variants and the two panels write alleles differently, so the deltas need a vcfeval genotype-match rescore; (3) both truths and the panel slices place sequence on GRCh38 by alignment; (4) the three samples are the ones path-walk was developed on; (5) the baseline is PGGB + deconstruct + our bubble merger, not HPRC's Minigraph-Cactus PanGenie panel.
- **Not a clinical result.** 22q11.2 is clinically a deletion and breakpoint question, which this test does not touch, and diploid zygosity is poorly defined in copy-number-variable LCR22s.
- Bookkeeping: the leave-out runs record `panel_haplotypes = 40`; with HG00673 removed the panel held 38 haplotypes (`panels.*.haplotypes`).
