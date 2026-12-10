# Advisor review of the held-out test (2026-11-30)

Reviewer: Claude Opus 5.5 acting as a skeptical pangenome/GIAB reviewer, given `FRONTIER_HELDOUT.md`, `FRONTIER_GATE1_REVIEW.md`, `FRONTIER_VALIDATION.md`, the run JSONs and the code. The genotype-correct counts below were checked against `docs/frontier_runs/`. Changes made in response are in the last section of `FRONTIER_HELDOUT.md`.

## 1. Is the claim supported?

Partly; the wording overstated it. In all three people the path-walk panel gives higher in-SD F1, and the mechanism is clear: the panel holds more of the sample's alleles (SD ceiling 0.94-0.955 against 0.865-0.925) and precision also rises, so recall is not bought with false calls. The planted-variant test (490/500 right copy against 428/500) supports the same mechanism without the truth sets. Gate must-fix 2 (genotype a sample not in the graph) is addressed.

Wording changes asked for:
- "Better genotyping" becomes "better variant detection"; zygosity is not better.
- "8 paired comparisons" becomes "3 people"; build replicates show build noise. Three of three is a one-sided sign-test p of 0.125.
- Name the excluded HG002 runs: -0.006 (reploo3) and +0.002 (reploo3b) before the read set was changed post hoc.
- Give the GIAB gain in counts: 382 vs 379 of 399 SD truth variants, 10 vs 20 false calls. GIAB v5.0q is dipcall of an assembly against GRCh38: independent of this pipeline, not of alignment-based allele placement.
- "Inside SDs" becomes "inside the callable SD sequence" (2.0-2.4 Mb callable).

## 2. Threats to validity, most serious first

1. **Read and k-mer setup is not realistic.** Reads are limited to chr22:18-22 Mb and `PanGenie-index` uses chr22 only, so k-mers repeated on other chromosomes are never flagged. Adding HG002's unplaced reads moved recall from 0.93 to 0.76 for both panels, an effect 5-10 times the panel effect; a clinical run uses all reads.
2. **Scoring depends on allele representation.** Gate should-fix 6 is still open: truvari `--pick multi --refdist 500 --pctseq 0.7` is not haplotype-aware for small variants, and the two panels write alleles differently (vcfwave + bubble merger vs dipcall-like). HG002 deconstruct tp_base 379 vs tp_comp 367 hints at representation splitting. Rescore with vcfeval/hap.py in genotype-match mode before quoting deltas of 0.017-0.036.
3. **Circularity reduced, not removed.** Truths, panel slices and path-walk's minimap2 fallback all place sequence on GRCh38 by alignment, and only alignable SD is scored.
4. **n = 3, and they are the development samples** (E1/E1b, the inversion fix and the planted test used them, on this locus).
5. **The baseline is not what HPRC ships.** HPRC's PanGenie panels come from the Minigraph-Cactus graph through its own prepare-VCF pipeline.
6. **Converter effects both ways:** 4,262 path-walk records dropped as same-haplotype overlaps (against path-walk, but a sign of inconsistent haplotypes); allele counts differ (29,240 vs 26,622).
7. **Bookkeeping:** `panel_haplotypes = 40` recorded where the panel had 38.

## 3. Genotype concordance and the clinical framing

A partial problem. Concordance is conditional on a match. Genotype-exact recall favours path-walk in all three: genotype-correct SD calls 368 vs 359 (HG002), 1,355 vs 1,264 (HG00733), 1,541 vs 1,351 (HG00673). Diploid zygosity is poorly defined in copy-number-variable LCR22s, and 22q11.2 is clinically a CNV and breakpoint question that this test does not address. No GQ filter or calibration was tested. The clinical framing should not rest on these results.

## 4. Most valuable next experiment

Realistic whole-genome input on new held-out people:
- One PGGB 22q11.2 build leaving out about 10 new HPRC r2 samples with 1000 Genomes 30x reads (not HG00673 or HG00733), plus HG002.
- Stream each full CRAM and keep reads sharing any k-mer with the panel plus flanks (genome-wide recruitment, paralog reads included, no alignment).
- Index PanGenie against full GRCh38, or chr22 plus all genomicSuperDups partner intervals of 22q11.2 if 16 GB is not enough.
- Score with vcfeval in genotype-match mode inside the GIAB v3.3 SD stratification.

Kill criterion, to be fixed before running: drop the claim if the median paired in-SD genotype-aware F1 gain is below 0.01, or the per-person bootstrap 95% CI includes 0, or the HG002 GIAB gain is 0.005 or less. If either panel's in-SD recall falls more than 0.05 below its region-only value, label every region-only number as such.
