# Frontier E1: calling variants by walking haplotype paths, on our graphs and on HPRC's released graph

> **Status after the gate review (2026-11-29, [FRONTIER_GATE1_REVIEW.md](FRONTIER_GATE1_REVIEW.md)).** Read these
> results as: in 22q11.2, re-calling the released HPRC r2 PGGB graph by colinear path-walking recovers most of the
> segmental-duplication variants that assembly-to-GRCh38 alignment finds but the released VCF omits (in-SD recall
> 0.51 to 0.94; 3 samples, 6 haplotypes, all of them in the graph). Two limits stop a stronger claim. First, the
> caller and the truth both place sequence on GRCh38 by colinear alignment, so they partly agree by construction.
> Second, every scored haplotype is in the graph. Not yet tested: calls for samples outside the graph, a truth set
> independent of alignment, more than 3 samples. At SMN the two callers put the duplicated block's variation on
> different copies (SMN2 0/65 vs SMN1 57/60), which is copy assignment, not accuracy. No SMN number here is
> clinically meaningful.

## Question

Inside segmental duplications (SDs), PGGB can merge paralogous copies into the same nodes. The GRCh38
path then loops back through nodes it already used, and `vg deconstruct`, which reads bubbles off the
reference walk, can place a haplotype's variant in the wrong copy or miss it. Tier 4 showed this as a
gap between our monolithic and our chunked graphs ([TIER4.md](TIER4.md)); E2 showed that HPRC release
2's released PGGB VCF misses about half of the truth variants inside the 22q11.2 and SMN1/SMN2 SDs
([FRONTIER_E2.md](FRONTIER_E2.md)).

E1 asks whether a different caller fixes this without rebuilding the graph:

- **(a)** on our own monolithic Tier 4 graphs, does path-walk calling close the gap to the chunked graph?
- **(b)** on HPRC's released p98-k311 graph, does it recover the calls the released VCF misses?

**Short answer.** In 22q11.2, yes: on the released graph, path-walk raises F1 in SDs from 0.647 (the
released VCF) to 0.937 and recall in SDs from 0.505 to 0.940, close to our chunked graph (0.950), with
no rebuild. At SMN1/SMN2 it raises F1 in SDs from 0.638 to 0.816 and recovers SMN1 and NAIP, but calls
nothing in SMN2 and loses precision outside SDs (0.960 to 0.917 F1). In 17q21.31 the plain caller is no
better than the released VCF (0.685 against 0.710); `--refill-ends` reaches 0.955, but that option was
designed on this locus. On our own monolithic graphs path-walk matches the chunked graph in 22q11.2 at
all three PGGB settings (F1 in SDs 0.942 to 0.947 against 0.946 to 0.950).

## Method

**Caller.** `pipeline/benchmark/frontier/pathwalk_call.py` compares each haplotype path with the GRCh38
path directly. Shared node occurrences are anchors (a node GRCh38 visits k times gives k candidates);
the heaviest colinear chain of anchors picks, for each looped node, the reference copy that fits the
haplotype's order; between chained anchors the two sequences are aligned and written as SNVs, indels
and sequence-resolved SVs. No snarls and no `vcfbub`. Sequence before the first and after the last
chained anchor is not called.

**`--refill-ends`.** An option that also calls the GRCh38 stretches outside the chain, from the
haplotype's own traversal of the same nodes. **It was designed after seeing the 17q21.31 results of the
plain caller on our own monolithic graph.** 17q21.31 is therefore in-sample for `--refill-ends`; 22q11.2
and SMN1/SMN2 are the out-of-sample checks.

**Truth and scoring** are unchanged from Tier 4 and E2: assembly-based truth for HG00673 and HG00733
(`tier4/truth.sh`), GIAB HG002 Q100 v5.0q for HG002 where GIAB has benchmark regions (none in
17q21.31, none in the SMN SDs), and `tier3/score_vs_truth.py --score-vcf` (truvari inside each
haplotype's callable BED, split by GIAB SD). "vg deconstruct" rows below use `vcfbub -l 0 -a 10000`.

**Released graph (part b).** HPRC release 2's p98-k311 by-chromosome GFAs
(`20251014_hprc25272.p98-k311.{chr22,chr17,chr5}.gfa.zst`, 3.5, 2.9 and 5.6 GB compressed) are too
large to load, so `pipeline/benchmark/frontier/extract_locus.py` streams each one twice from S3 through
`curl | zstd -dc`. Pass 1 keeps segment lengths and the steps of the GRCh38, HG00673, HG00733 and HG002
paths; pass 2 keeps only the sequences and links of the nodes it needs. The GRCh38 path is cut at node
boundaries to cover the locus. Each haplotype contig is cut to its longest run of steps on nodes of that
GRCh38 subpath (a run ends after 200 kb without one), from its first to its last such step; a haplotype
split across contigs keeps one stretch per contig as long as their GRCh38 spans overlap by less than half.
The GRCh38 subpath matched the Ensembl GRCh38 FASTA at its offset with identity 1.0 in all three loci.
In every locus each of the six haplotypes came out as one stretch on one contig. The cut graphs have
122,232 (22q11.2), 47,103 (17q21.31) and 44,534 (SMN1/SMN2) nodes. Path-walk then runs on the cut graph
exactly as on our own graphs. The released VCF was re-scored in the same job (`vcfbub -l 0 -a 10000`,
as in E2) to count truth variants per gene; its totals are identical to E2's `a10k` numbers.

**Per-gene recall.** For each Ensembl 112 protein-coding gene overlapping the locus, the truth variants
inside the gene (all scored haplotypes summed, within the callable BEDs) that truvari matched
(`tp-base`) or missed (`fn`), with the share of the gene's length in GIAB SDs.

## (a) Our monolithic Tier 4 graphs

Six haplotypes (HG00673, HG00733, HG002), one graph per locus, three PGGB settings, all with
`-s 10000`: `p98` = `-p 98 -k 47`, `p98k311` = `-p 98 -k 311` (HPRC release 2's current build), and
`p95k79` = `-p 95 -k 79` (its earlier build). Runs 46224290455 (p98), 46224295108 (p98k311) and
46224292857 (p95k79), stage `tier4-hard` with `pathwalk=true`; summaries in
`docs/tier4_runs/tier4_hard_n6_{p98,p98k311,p95k79}_repe1.json`.

| Locus | PGGB | Calls | F1 all | F1 in SDs | F1 outside SDs | Recall / precision in SDs | SV F1 | HG002 hap 1 / hap 2 |
|---|---|---|---|---|---|---|---|---|
| 22q11.2 | p98 | vg deconstruct (monolithic) | 0.943 | 0.868 | 0.978 | 0.863 / 0.873 | 0.822 | 0.982 / 0.983 |
| 22q11.2 | p98 | path-walk (monolithic) | 0.972 | 0.942 | 0.986 | 0.944 / 0.939 | 0.808 | 0.989 / 0.988 |
| 22q11.2 | p98 | path-walk --refill-ends (monolithic) | 0.972 | 0.942 | 0.986 | 0.944 / 0.939 | 0.808 | 0.989 / 0.988 |
| 22q11.2 | p98 | vg deconstruct (chunked windows0) | 0.968 | 0.946 | 0.978 | 0.935 / 0.956 | 0.859 | 0.982 / 0.982 |
| 22q11.2 | p98k311 | vg deconstruct (monolithic) | 0.928 | 0.808 | 0.979 | 0.736 / 0.895 | 0.830 | 0.981 / 0.983 |
| 22q11.2 | p98k311 | path-walk (monolithic) | 0.973 | 0.945 | 0.986 | 0.941 / 0.949 | 0.809 | 0.984 / 0.988 |
| 22q11.2 | p98k311 | path-walk --refill-ends (monolithic) | 0.973 | 0.945 | 0.986 | 0.941 / 0.949 | 0.809 | 0.984 / 0.988 |
| 22q11.2 | p98k311 | vg deconstruct (chunked windows0) | 0.967 | 0.950 | 0.975 | 0.935 / 0.966 | 0.780 | 0.981 / 0.983 |
| 22q11.2 | p95k79 | vg deconstruct (monolithic) | 0.922 | 0.812 | 0.977 | 0.854 / 0.775 | 0.841 | 0.943 / 0.979 |
| 22q11.2 | p95k79 | path-walk (monolithic) | 0.972 | 0.947 | 0.984 | 0.939 / 0.956 | 0.779 | 0.987 / 0.983 |
| 22q11.2 | p95k79 | path-walk --refill-ends (monolithic) | 0.972 | 0.947 | 0.984 | 0.939 / 0.956 | 0.779 | 0.987 / 0.983 |
| 22q11.2 | p95k79 | vg deconstruct (chunked windows0) | 0.968 | 0.946 | 0.978 | 0.931 / 0.961 | 0.836 | 0.982 / 0.982 |
| 17q21.31 | p98 | vg deconstruct (monolithic) | 0.856 | 0.789 | 0.953 | 0.829 / 0.752 | 0.667 | not scored |
| 17q21.31 | p98 | path-walk (monolithic) | 0.824 | 0.699 | 0.959 | 0.550 / 0.960 | 0.762 | not scored |
| 17q21.31 | p98 | path-walk --refill-ends (monolithic) | 0.969 | 0.976 | 0.959 | 0.980 / 0.973 | 0.762 | not scored |
| 17q21.31 | p98 | vg deconstruct (chunked windows0) | 0.938 | 0.917 | 0.965 | 0.876 / 0.963 | 1.000 | not scored |
| 17q21.31 | p98k311 | vg deconstruct (monolithic) | 0.902 | 0.852 | 0.971 | 0.848 / 0.856 | 0.941 | not scored |
| 17q21.31 | p98k311 | path-walk (monolithic) | 0.825 | 0.695 | 0.968 | 0.552 / 0.938 | 0.727 | not scored |
| 17q21.31 | p98k311 | path-walk --refill-ends (monolithic) | 0.971 | 0.973 | 0.968 | 0.982 / 0.964 | 0.727 | not scored |
| 17q21.31 | p98k311 | vg deconstruct (chunked windows0) | 0.949 | 0.932 | 0.972 | 0.898 / 0.969 | 0.941 | not scored |
| 17q21.31 | p95k79 | vg deconstruct (monolithic) | 0.757 | 0.647 | 0.964 | 0.834 / 0.528 | 0.706 | not scored |
| 17q21.31 | p95k79 | path-walk (monolithic) | 0.764 | 0.661 | 0.971 | 0.765 / 0.583 | 0.500 | not scored |
| 17q21.31 | p95k79 | path-walk --refill-ends (monolithic) | 0.796 | 0.716 | 0.971 | 0.875 / 0.606 | 0.500 | not scored |
| 17q21.31 | p95k79 | vg deconstruct (chunked windows0) | 0.810 | 0.734 | 0.962 | 0.857 / 0.642 | 0.750 | not scored |

What the numbers show:

- **22q11.2 (out-of-sample for both caller variants): path-walk on the monolithic graph matches the
  chunked graph at all three settings.** F1 in SDs goes from 0.868 to 0.942 (p98), 0.808 to 0.945
  (p98k311) and 0.812 to 0.947 (p95k79), against 0.946, 0.950 and 0.946 for the chunked graph. F1
  overall and outside SDs is slightly above the chunked graph (0.972 to 0.973 against 0.967 to 0.968).
  `--refill-ends` changes nothing here: every 22q11.2 number is identical with and without it.
- **The gain in 22q11.2 is mostly recall in SDs** at p98 and p98k311 (0.863 to 0.944, 0.736 to 0.941),
  and mostly precision at p95k79 (0.775 to 0.956), the build whose shorter matches merge more paralogs.
- **17q21.31, plain path-walk, is worse than vg deconstruct** at p98 and p98k311 (F1 in SDs 0.699 and
  0.695 against 0.789 and 0.852): its recall in SDs drops to 0.55, because GRCh38 sequence outside the
  chain is not called. With `--refill-ends` F1 in SDs is 0.976 (p98) and 0.973 (p98k311), above the
  chunked graph (0.917, 0.932). This option was tuned on this locus, so these two numbers are not an
  independent test.
- **At p95k79, 17q21.31 stays poor with every caller** (F1 in SDs 0.647 to 0.734, precision in SDs
  0.53 to 0.64): when `-k 79` merges the paralogs, neither re-calling nor chunking recovers the
  accuracy of the `-k 311` and `-k 47` builds.
- **SVs do not improve.** SV F1 with path-walk is 0.779 to 0.809 in 22q11.2 (0.822 to 0.841 with vg
  deconstruct) and 0.500 to 0.762 in 17q21.31, on 159 and 9 truth SVs; the 17q21.31 SV figures should
  not be ranked.
- **HG002 against GIAB** in 22q11.2 is 0.983 to 0.989 with path-walk and 0.943 to 0.983 with vg
  deconstruct.
- With `vcfbub -a 100000` (PGGB's default), two monolithic graphs lose nearly all calls outside SDs
  (22q11.2 at p98: F1 0.189 overall, 0.002 outside SDs; 17q21.31 at p98k311: 0.473 and 0.045; field
  `truth_a100k`). Path-walk does not use `vcfbub`.

## (b) HPRC release 2's released p98-k311 graph

Run 46227023030 (stage `frontier-e1b`), summary in
[`docs/frontier_runs/frontier_e1b_rep1.json`](frontier_runs/frontier_e1b_rep1.json), which also carries
E2's released-VCF numbers for the same locus and haplotypes (run 46223357278). Same six haplotypes, same
truth, same scoring as E2; HG002 is not scored in 17q21.31 (no GIAB regions). We have no chunked graph of
the SMN locus.

| Locus | Calls | F1 all | F1 in SDs | F1 outside SDs | Recall / precision in SDs | SV F1 | HG002 hap 1 / hap 2 |
|---|---|---|---|---|---|---|---|
| 22q11.2 | released VCF, every record | 0.890 | 0.696 | 0.962 | 0.573 / 0.886 | 0.823 | 0.968 / 0.963 |
| 22q11.2 | released VCF, vcfbub -a 10000 | 0.885 | 0.647 | 0.971 | 0.505 / 0.899 | 0.790 | 0.971 / 0.968 |
| 22q11.2 | path-walk on the released graph | 0.962 | 0.937 | 0.973 | 0.940 / 0.935 | 0.741 | 0.977 / 0.978 |
| 22q11.2 | path-walk --refill-ends on the released graph | 0.962 | 0.937 | 0.973 | 0.940 / 0.935 | 0.741 | 0.977 / 0.978 |
| 22q11.2 | our chunked graph (Tier 4, p98k311, a10k; 6 haplotypes) | 0.967 | 0.950 | 0.975 | 0.935 / 0.966 | 0.780 | 0.981 / 0.983 |
| 17q21.31 | released VCF, every record | 0.876 | 0.822 | 0.954 | 0.875 / 0.775 | 0.889 | not scored |
| 17q21.31 | released VCF, vcfbub -a 10000 | 0.819 | 0.710 | 0.955 | 0.637 / 0.801 | 0.667 | not scored |
| 17q21.31 | path-walk on the released graph | 0.794 | 0.685 | 0.907 | 0.546 / 0.916 | 0.783 | not scored |
| 17q21.31 | path-walk --refill-ends on the released graph | 0.934 | 0.955 | 0.907 | 0.975 / 0.935 | 0.783 | not scored |
| 17q21.31 | our chunked graph (Tier 4, p98k311, a10k; 6 haplotypes) | 0.949 | 0.932 | 0.972 | 0.898 / 0.969 | 0.941 | not scored |
| SMN1/SMN2 | released VCF, every record | 0.704 | 0.644 | 0.950 | 0.546 / 0.786 | 0.569 | 0.985 / 0.981 |
| SMN1/SMN2 | released VCF, vcfbub -a 10000 | 0.701 | 0.638 | 0.960 | 0.529 / 0.803 | 0.524 | 0.985 / 0.981 |
| SMN1/SMN2 | path-walk on the released graph | 0.833 | 0.816 | 0.917 | 0.803 / 0.828 | 0.581 | 0.980 / 0.967 |
| SMN1/SMN2 | path-walk --refill-ends on the released graph | 0.833 | 0.816 | 0.917 | 0.803 / 0.828 | 0.581 | 0.980 / 0.967 |

What the numbers show:

- **22q11.2 (out-of-sample): path-walk on the released graph recovers most of the calls the released
  VCF misses.** F1 in SDs goes from 0.647 (0.696 with every record kept) to 0.937, recall in SDs from
  0.505 to 0.940 at about the same precision (0.899 to 0.935). The matched truth variants in SDs go
  from 3,227 to 6,003 of 6,388. F1 overall rises from 0.885 to 0.962 and outside SDs is unchanged
  (0.971 to 0.973). This is within 0.013 of our chunked Tier 4 graph built with the same `-p 98 -k 311`
  (F1 in SDs 0.950). HG002 against GIAB rises from 0.971 / 0.968 to 0.977 / 0.978. `--refill-ends`
  changes nothing.
- **SMN1/SMN2 (out-of-sample): a partial recovery.** F1 in SDs goes from 0.638 to 0.816, recall in SDs
  from 0.529 to 0.803, precision in SDs from 0.803 to 0.828; F1 overall from 0.701 to 0.833. But outside
  SDs F1 falls from 0.960 to 0.917 (precision 0.941 to 0.871, on 1,302 truth variants), and HG002 hap 2
  against GIAB from 0.981 to 0.967 (GIAB covers only 150 kb of unique sequence here). `--refill-ends`
  changes nothing.
- **17q21.31: plain path-walk does not help; `--refill-ends` does, but it was designed on this locus.**
  Plain path-walk scores F1 in SDs 0.685 against the released VCF's 0.710 (recall in SDs 0.546).
  With `--refill-ends`, F1 in SDs is 0.955 and recall in SDs 0.975, above our chunked graph (0.932).
  Because `--refill-ends` was built after looking at 17q21.31 on our own graph, this is an in-sample
  result. Outside SDs path-walk is worse than the released VCF (F1 0.907 against 0.955; precision 0.846
  against 0.957, on 1,392 truth variants).
- **SVs: mixed, on few events.** SV F1 falls in 22q11.2 (0.790 to 0.741, 159 truth SVs; precision 0.933
  to 0.781) and rises at SMN (0.524 to 0.581, 43 SVs) and in 17q21.31 (0.667 to 0.783, 9 SVs, not to be
  ranked).

### Genes where calls are recovered or still missed

Protein-coding genes with more than half their length in SDs and at least one truth variant, plus the
key genes in unique sequence. Counts are truth variants matched, with recall in brackets.

**22q11.2**

| Gene | GRCh38 start | Share in SDs | Truth variants | Recall: released VCF (a10k) | path-walk | path-walk --refill-ends |
|---|---|---|---|---|---|---|
| RIMBP3 | 18,605,814 | 1.00 | 4 | 4 (1.000) | 4 (1.000) | 4 (1.000) |
| DGCR6 | 18,906,027 | 1.00 | 62 | 62 (1.000) | 62 (1.000) | 62 (1.000) |
| PRODH | 18,912,776 | 1.00 | 268 | 266 (0.993) | 266 (0.993) | 266 (0.993) |
| FAM246C | 19,029,523 | 1.00 | 10 | 0 (0.000) | 10 (1.000) | 10 (1.000) |
| HIRA | 19,330,697 | 0.00 | 547 | 532 (0.973) | 537 (0.982) | 537 (0.982) |
| TBX1 | 19,756,702 | 0.00 | 199 | 189 (0.950) | 197 (0.990) | 197 (0.990) |
| COMT | 19,941,370 | 0.00 | 293 | 286 (0.976) | 286 (0.976) | 286 (0.976) |
| CCDC188 | 20,148,415 | 1.00 | 26 | 26 (1.000) | 26 (1.000) | 26 (1.000) |
| RTN4R | 20,241,414 | 0.51 | 284 | 284 (1.000) | 284 (1.000) | 284 (1.000) |
| DGCR6L | 20,314,237 | 1.00 | 25 | 25 (1.000) | 25 (1.000) | 25 (1.000) |
| CRKL | 20,917,406 | 0.00 | 438 | 412 (0.941) | 426 (0.973) | 426 (0.973) |
| TUBA3FP | 21,008,192 | 0.64 | 94 | 90 (0.957) | 94 (1.000) | 94 (1.000) |
| LRRC74B | 21,045,945 | 0.54 | 153 | 151 (0.987) | 152 (0.993) | 152 (0.993) |
| FAM246A | 21,360,600 | 1.00 | 5 | 0 (0.000) | 4 (0.800) | 4 (0.800) |
| RIMBP3B | 21,383,750 | 1.00 | 15 | 2 (0.133) | 15 (1.000) | 15 (1.000) |
| HIC2 | 21,417,370 | 0.75 | 58 | 58 (1.000) | 34 (0.586) | 34 (0.586) |
| TMEM191C | 21,466,422 | 1.00 | 61 | 61 (1.000) | 17 (0.279) | 17 (0.279) |

**17q21.31**

| Gene | GRCh38 start | Share in SDs | Truth variants | Recall: released VCF (a10k) | path-walk | path-walk --refill-ends |
|---|---|---|---|---|---|---|
| ARHGAP27 | 45,393,901 | 0.52 | 115 | 0 (0.000) | 114 (0.991) | 114 (0.991) |
| PLEKHM1 | 45,435,899 | 1.00 | 163 | 0 (0.000) | 152 (0.933) | 152 (0.933) |
| CRHR1 | 45,784,276 | 0.00 | 137 | 132 (0.964) | 134 (0.978) | 134 (0.978) |
| MAPT | 45,894,526 | 0.00 | 290 | 276 (0.952) | 279 (0.962) | 279 (0.962) |
| KANSL1 | 46,029,915 | 0.17 | 420 | 400 (0.952) | 406 (0.967) | 406 (0.967) |
| ARL17B | 46,274,783 | 1.00 | 151 | 137 (0.907) | 147 (0.974) | 147 (0.974) |
| LRRC37A | 46,292,732 | 1.00 | 76 | 76 (1.000) | 75 (0.987) | 75 (0.987) |
| ARL17A | 46,499,779 | 1.00 | 715 | 480 (0.671) | 66 (0.092) | 709 (0.992) |
| LRRC37A2 | 46,511,507 | 1.00 | 464 | 277 (0.597) | 28 (0.060) | 460 (0.991) |
| NSF | 46,590,668 | 0.70 | 21 | 21 (1.000) | 9 (0.429) | 21 (1.000) |

**SMN1/SMN2**

| Gene | GRCh38 start | Share in SDs | Truth variants | Recall: released VCF (a10k) | path-walk | path-walk --refill-ends |
|---|---|---|---|---|---|---|
| OCLN | 69,492,291 | 0.37 | 310 | 300 (0.968) | 295 (0.952) | 295 (0.952) |
| GTF2H2C | 69,560,190 | 1.00 | 293 | 67 (0.229) | 280 (0.956) | 280 (0.956) |
| SERF1B | 70,025,250 | 1.00 | 37 | 33 (0.892) | 0 (0.000) | 0 (0.000) |
| SMN2 | 70,049,637 | 1.00 | 65 | 56 (0.862) | 0 (0.000) | 0 (0.000) |
| SERF1A | 70,900,668 | 1.00 | 77 | 0 (0.000) | 69 (0.896) | 69 (0.896) |
| SMN1 | 70,925,029 | 1.00 | 60 | 32 (0.533) | 57 (0.950) | 57 (0.950) |
| NAIP | 70,968,165 | 0.90 | 281 | 187 (0.665) | 277 (0.986) | 277 (0.986) |
| GTF2H2 | 71,035,015 | 1.00 | 216 | 124 (0.574) | 215 (0.995) | 215 (0.995) |

- **SMN1/SMN2: path-walk recovers SMN1, NAIP, GTF2H2, GTF2H2C and SERF1A, and loses SMN2 and SERF1B.**
  The released VCF matches 32 of 60 truth variants in SMN1 and 187 of 281 in NAIP; path-walk matches 57
  and 277. But in the centromeric copy it matches 0 of 65 in SMN2 and 0 of 37 in SERF1B, where the
  released VCF matched 56 and 33. The two callers fail on opposite copies of the same duplication. For
  spinal muscular atrophy, where SMN1 is the disease gene and SMN2 copy number modifies severity,
  neither caller alone gives both copies; we have not yet established why path-walk leaves the SMN2
  copy uncalled. These counts come from HG00673 and HG00733 only (GIAB has no regions in the SMN SDs).
- **22q11.2: recovered in the LCR22 genes FAM246C (0 to 10 of 10), RIMBP3B (2 to 15 of 15) and FAM246A
  (0 to 4 of 5), and slightly in the unique-sequence genes TBX1 (189 to 197 of 199) and CRKL (412 to 426
  of 438); lost in HIC2 (58 to 34 of 58) and TMEM191C (61 to 17 of 61)**, two genes at the distal end of
  the locus (21.42 to 21.47 Mb). PRODH, DGCR6, DGCR6L and RTN4R are called equally well by both.
- **17q21.31: the released VCF misses all 163 truth variants in PLEKHM1 and all 115 in ARHGAP27;
  path-walk matches 152 and 114, with or without `--refill-ends`.** In ARL17A and LRRC37A2, plain
  path-walk matches fewer than the released VCF (66 against 480 of 715; 28 against 277 of 464), and
  `--refill-ends` matches 709 and 460. MAPT and KANSL1, which sit mostly in unique sequence between the
  duplications, are called at 0.95 to 0.97 recall by all three.

## Caveats

- **`--refill-ends` was designed after seeing 17q21.31.** Its 17q21.31 numbers are in-sample. On
  22q11.2 (all three of our builds) it changed nothing. SMN1/SMN2 is the other out-of-sample locus.
- **The truth is itself uncertain inside SDs** (assembly-to-GRCh38 alignments, callable only where one
  long alignment covers the reference), as in E2. GIAB has no benchmark regions in 17q21.31 and none in
  the SMN SDs, so HG002 adds nothing inside those duplications.
- **Six haplotypes, one run per setting.** Scoring is deterministic for fixed inputs, but HG00673,
  HG00733 and HG002 are three of the 233 samples in the release.
- **Path-walk adds false calls outside SDs in two loci of the released graph** (precision outside SDs
  0.846 in 17q21.31 and 0.871 at SMN, against 0.957 and 0.941 for the released VCF). We have not
  examined these calls.
- **Per-gene counts** sum haplotypes, count a variant in every gene that overlaps it, and cover only
  the callable BEDs; small genes rest on a few variants (FAM246A: 5).
- **Path-walk does not call nested variation separately** (it writes each haplotype's sequence as
  flat records), gives inversions as replacement records, and does not call sequence outside the chain
  unless `--refill-ends` is set.

## Reproduce

Part (a): dispatch `.github/workflows/experiment.yml` with stage `tier4-hard`, `pathwalk=true` and
`pggb` = `p98`, `p98k311` or `p95k79`. Part (b): stage `frontier-e1b`. Jobs: `e1b-truth` (truth for
22q11.2, 17q21.31 and SMN1/SMN2, as in E2), `e1b-call` (one job per locus: extract the locus from the
released GFA, path-walk with and without `--refill-ends`, score, re-score the released VCF, count per
gene) and `e1b-summary`, which commits `docs/frontier_runs/frontier_e1b_rep<rep>.json`. Each locus job
took 7 to 12 minutes; the two streaming passes over a chromosome GFA took 2 to 5 minutes.
