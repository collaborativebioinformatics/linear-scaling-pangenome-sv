# Frontier research plan: where partitioned pangenome graphs go wrong in segmental duplications

Approved by Khoa on 2026-11-29. Written 2026-11-28 and revised after an independent advisor review. The literature briefs and the review are kept in the project files (`pangenome/frontier-plan/`). Most literature claims rest on search snippets, because biorxiv.org, PMC and Zenodo do not resolve from the cloud environment.

## 1. Summary

Chunk-and-stitch PGGB is not new. HPRC release 2 built its explicit graph with `impg partition`, per-partition PGGB and `impg lace`, and it published no accuracy check, cost or parameters for that graph. Our Tier 1-4 measurements are, as far as we could find, the first evaluation of partitioned PGGB against monolithic builds and assembly truth. The frontier question is no longer "can we parallelise PGGB" but "where do PGGB graphs, partitioned or not, give wrong answers in segmental duplications (SDs), why, and can it be fixed without rebuilding the reference pangenome". The plan below asks that with about 50-70 GitHub runner-hours and three threads, and the two cheapest experiments need no graph builds at all.

## 2. What the literature scan and the review changed

**Mechanism not new, evaluation new.** The HPRCv2 README documents the partition-and-lace build. The impg README says partitioned builds do not cap peak memory (the laced graph must fit in memory) and tells users to measure. No source was found on laced-vs-monolithic fidelity, per-chunk memory, SD collapse scored against truth, PGGB non-determinism, cut placement, or the vcfbub and seqwish `-B` traps. All six are in our docs.

**Our construction is not HPRC's.** Our chunks are positional GRCh38 windows, each haplotype projected with a minimap2 colinear chain. HPRC's partitions are homology sets seeded from CHM13 and collected by following a `wfmash -p 95` all-vs-all PAF transitively (`--max-depth 5`). Transitive collection can pull paralogs into one partition, which looks like our `sdgroup` arm, and that arm collapsed more than monolithic did (Tier 3). So we call our method *reference-projected partitioning* and claim "evaluation of HPRC release 2" only for experiments that use HPRC's exact flags.

**The fair numbers are smaller than the ones we have been quoting.** F1 0.96 vs 0.88 in 22q11.2 came from `-p 90` with `vcfbub -a 100000`, and part of that gap is the vcfbub artefact. The fair comparison (Tier 4, `-p 98`, `-a 10000`):

| 22q11.2, `-p 98` | Overall F1 | F1 inside SDs | HG002 vs GIAB |
|---|---|---|---|
| monolithic | 0.944 | 0.869 | 0.982 |
| zero-overlap chunks | 0.968 | 0.947 | 0.982 |

In 17q21.31 the result is mixed: SV F1 fell with chunking at `-p 90` (0.90 to 0.72). HPRC used `-p 95`, which we never ran. New builds use `-p 95` and `-p 98`, and `-p 90` is dropped.

**The mechanism has a rival.** Chunk slices are picked by alignment to GRCh38, and the truth calls come from unique winnowmap alignments to GRCh38, which drop 10-25% of SD sequence. So "partitioning separates paralogs" is confounded with "an outside aligner already decided orthology". A second rival: wfmash keeps several mappings per segment, and in a monolithic SD region those slots can go to paralogs. If a monolithic build fed a one-mapping-per-target PAF matches chunked accuracy, the finding is *orthology filtering, not partitioning*, which would be a one-flag fix.

**Two parts of the first draft are out.** A 460-haplotype rebuild of SD loci is not new (the released r2 PGGB graph already holds them, and the impg authors already show 17q21 analyses) and does not fit: Tier 4 memory grew linearly, 1.5 to 3.0 GB per 1 Mb chunk from 20 to 40 haplotypes, which extrapolates to about 35 GB and about 29 hours per chunk at 460, past both the 16 GB runner and GitHub's 6-hour job limit. The Vietnamese angle is parked until there are Vietnamese assemblies to work with.

## 3. The experiments

### E1. Is the graph wrong, or only the VCF? (frontier idea, no runners)
The loop that a collapsed paralog creates is how PGGB is designed to represent homology. The errors may come from deconstructing it against one reference path, not from the graph. On the existing 22q11.2 `-p 98` monolithic graph, call each haplotype by walking its own path, map each traversal of a looped node back to GRCh38 through that haplotype's winnowmap coordinates, and score against truth.
- **Kill:** in-SD F1 closes less than half the gap to chunked (needs 0.869 → at least 0.91).
- **If it passes:** the released HPRC r2 graph can be called correctly without a rebuild. That is a bigger result than any cut rule.

### E2. Audit of the released HPRC release 2 products (no builds first)
- **E2a:** tabix the released `vg deconstruct` VCF over 22q11.2, 17q21.31, 16p11.2, 7q11.23 and SMN1/2, and score HG00673, HG00733 and HG002 (if present) with our truth pipeline. This also shows whether the vcfbub trap is in the release.
- **E2b:** stream-parse the released chr22 GFA (check its size first), and for each locus measure path revisits, *locus consistency* (how many distinct GRCh38 loci one node's traversals map to, using the released `hprc465vsgrch38` PAF) and traversal copy number against assembly k-mer copy number.
- **E2c:** run the exact HPRC `impg partition` flags on the five loci and report which partition each paralog copy lands in.
- **Gate:** if the released products are worse than our builds in SDs, the audit becomes the paper's headline.

### E3. Partitioning or orthology filtering? (about 25 runner-hours)
22q11.2 and 17q21.31, `-p 95` and `-p 98`, at least 10 samples with truth calls (HPRC dipcall-style; HG002 also against GIAB v5.0q). Arms:
1. monolithic;
2. monolithic with a PAF filtered to one mapping per segment per target haplotype;
3. zero-overlap chunks;
4. chunk with one paralog copy masked (co-presence at fixed size);
5. chunk padded with unrelated sequence from another chromosome (size without new anchors);
6. aligner and filter separated: wfmash without filter, wfmash with sweepga's plane-sweep filter, FastGA with that filter.

Statistics: paired per-haplotype F1 differences with block-bootstrap 95% intervals. One replicate per arm plus one spot-check replicate, because Tier 1-4 replicates measure PGGB noise (at most 0.015 F1), not biological variance. **Gate, set in advance:** an arm "explains" the chunk advantage if it recovers at least half the in-SD F1 gap with an interval that excludes zero.

### E4. Orthology-ambiguity map (genome-wide, no rebuild)
Run `impg query -x` on released alignments for about 20 haplotypes, chr22 first. For each 10 kb CHM13 window, record the share of haplotypes that return more than one copy. The result is a "distrust" mask any PGGB graph or VCF user could apply.
- **Kill:** it fails to predict where per-window graph error sits in our Tier 3/4 results (AUC below 0.7).

### E5. Paralog-separating cut rule (about 15 runner-hours, only if E3 says separation is the mechanism)
Generalise Tier 5's `paralog_cuts.py`: cut between haplotype paralog pairs above an identity threshold (sweep 95, 98, 99%), chunks 300 kb to 2 Mb. Compare with fixed 414 kb windows, HPRC flags and random cut sets of the same count on the five loci.
- **Kill:** it does not beat fixed windows by more than replicate noise.

### E6. Two small additions
- **Cost point at 100 haplotypes:** 17q21.31 only, with and without `-x auto` sparsification, plus stitch peak memory (TIER4 reports only stitch time, and the impg README says lacing does not cap memory). About 10 runner-hours.
- **Reproducibility floor:** graph edit distance (Bioinformatics 2025, threading genomes through both graphs) between existing replicate pairs from Tiers 1, 3 and 4. No new runs.

### Parked
460-haplotype SD rebuilds (biology comes from the released graph instead), GPU construction, incremental haplotype addition, the Vietnamese genotyping angle, recombination-aware cuts (a null result, reported as one).

## 4. Order, gates and budget

| Step | Work | Runners | Thread |
|---|---|---|---|
| 0 | Provenance: `pggb --version` inside the pinned image digest (our docs say v0.6.0; the scan found no release after v0.5.4); search seqwish, vcfbub and pggb issue trackers for the `-B` and nested-site problems; read the HPRC2 preprint and supplement | none | A |
| 1 | E1 loop-aware calling and E2a released-VCF scoring | none | A |
| 2 | E3 mechanism (needs Tier 5 results folded in) | ~25 h | B |
| 3 | E2b, E2c, E4 | ~10 h | A |
| 4 | E5 (only if E3 passes), E6 | ~25 h | B |
| 5 | Paper revision: reframed claim, fair numbers, new sections | none | C |

About 50-70 runner-hours if every gate passes, against 175-245 in the first draft. Runner time on the public fork costs nothing. The budget that matters is Claude usage, so each thread works inline, Sonnet does literature checks, Opus writes the paper, and the advisor reviews at the step 1 and step 2 gates and on the manuscript.

## 5. What could make results obsolete
- The HPRC2 supplement may already evaluate the laced graph. Nothing gets written before step 0 reads it.
- impg's default engine is now sweepga/FastGA, not wfmash. E3 arm 6 covers it.
- A deterministic PGGB, a seqwish release after v0.7.10, or a change in vcfbub or `vg deconstruct` nested-site handling would mean re-running the affected comparisons.
- Tier 3 strata used GIAB v3.3 segdups. Re-score on v5.0q stratifications where they differ.

## 6. Decisions (2026-11-29)

Khoa approved the plan and the reframing. Steps 0-1 have started without the HPRC2 preprint; the preprint is still to be read before anything is written for publication.

## 7. Why it matters clinically

Segmental duplications hold some of the most studied disease loci, and they are exactly where a linear reference fails and a pangenome is supposed to help. If the released HPRC graph calls variants wrongly there, every study that uses its VCFs in these genes inherits the error. If E1 works, a re-calling recipe fixes that without a rebuild.

| Locus (GRCh38) | Genes | Conditions |
|---|---|---|
| 22q11.2, LCR22A-D | TBX1, COMT, CRKL, HIRA | 22q11.2 deletion syndrome (DiGeorge/velocardiofacial), the most common microdeletion syndrome |
| 17q21.31 | MAPT, KANSL1, CRHR1 | Koolen-de Vries syndrome; the H1/H2 inversion haplotypes are associated with Parkinson's disease and progressive supranuclear palsy |
| 5q13.2 | SMN1, SMN2, NAIP | Spinal muscular atrophy; SMN2 copy number guides the use of nusinersen, risdiplam and gene therapy |
| 16p11.2 | SH2B1, KCTD13, TBX6 | 16p11.2 deletion and duplication, linked to autism, schizophrenia and obesity |
| 7q11.23 | ELN, GTF2I, NCF1 | Williams-Beuren syndrome |

## 8. Facts found while starting (2026-11-29)

- HPRC release 2 published two GRCh38 PGGB builds as whole-genome VCFs: `p95-k79` (2025-08-23) and `p98-k311` (2025-09-30, the current one). The minimum match length differs (79 vs 311 bp, against our 29 or 47), and a long minimum match should collapse fewer paralogs. Comparing the two releases is a natural experiment on collapse, and E2 scores both.
- Both VCFs include HG00673, HG00733 and HG002, the three samples our truth sets already cover. The files have no tabix index, so E2 streams them on GitHub runners.
- The pinned PGGB image is commit 4225c6c (ghcr.io build of 2026-07-24), not the v0.6.0 release (README, Configuration).
