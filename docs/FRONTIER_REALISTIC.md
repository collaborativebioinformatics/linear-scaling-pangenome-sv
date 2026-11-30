# Frontier realistic held-out test: pre-registration

Fixed on 2026-11-30, before any run of this test, after Khoa chose the realistic test on the decision card. It answers the advisor review (`FRONTIER_HELDOUT_REVIEW.md`): region-only reads, a chr22-only PanGenie index, truvari scoring, and n = 3 development samples.

## Design

- **Graph:** one monolithic PGGB build of 22q11.2 (chr22:18.6-21.5 Mb, `-p 98 -s 10000 -k 47`, the pinned image) from release 2 samples that are not held out. The held-out people never enter the graph.
- **Held-out people:** about 10 HPRC release 2 samples that were not used to develop path-walk (not HG00673 or HG00733), each with 1000 Genomes 30x Illumina reads and HPRC winnowmap GRCh38 assembly alignments, plus HG002 (GIAB 60x HiSeq BAM, subsampled to 30x).
- **Panels:** the same two as before, from the one graph: vg deconstruct (`vcfbub -l 0 -a 10000`, vcfwave) and path-walk, merged into bubbles by `frontier/heldout.py` with `max_missing = 1`.
- **Reads:** the whole sample, not a region. Every read the sequencer produced goes into PanGenie (or every read that shares a k-mer with the panel or its flanks, if whole-genome counting does not fit a 6-hour job; the choice is recorded per run).
- **Index:** PanGenie is told about k-mers elsewhere in the genome: full GRCh38 as the reference if it fits in 16 GB, otherwise chr22 plus every UCSC genomicSuperDups partner interval of 22q11.2. Which one ran is recorded.
- **Scoring:** rtg vcfeval in genotype-match mode (the default, not `--squash-ploidy`) against each person's diploid truth, inside the truth's callable regions, split by the GIAB v3.3 segdups stratification. truvari numbers are reported alongside but are not the primary metric.

## Primary metric

Per person, the paired difference in in-SD genotype-aware F1 (vcfeval, path-walk minus deconstruct).

## Kill criteria (any one drops the claim that path-walk panels genotype SDs better)

1. The median paired in-SD gain across held-out people is below 0.01.
2. The 95% bootstrap interval of the mean gain (10,000 resamples of people) includes 0.
3. The HG002 gain against GIAB Q100 v5.0q is 0.005 or less.

## Transfer check

If either panel's in-SD recall on whole-genome reads is more than 0.05 below its region-only value for the same person, the earlier region-only numbers do not carry over, and every one of them is labelled "region reads only" wherever it is quoted.

## What is not changed after seeing results

The samples, the region, the PGGB settings, the panels, the scorer and the three criteria above. Any later change is listed in a "Deviations" section with its reason.
