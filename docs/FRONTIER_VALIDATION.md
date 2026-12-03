# Frontier validation: SMN copy assignment and a planted-variant test

Two follow-ups to the advisor's gate review ([FRONTIER_GATE1_REVIEW.md](FRONTIER_GATE1_REVIEW.md)):
must-fix 4 (at SMN, path-walk and the released VCF put the duplicated block's variation on different copies)
and must-fix 1 (path-walk and the truth both place sequence on GRCh38 by colinear alignment, so their
agreement may be circular).

## A. SMN1/SMN2: why path-walk called nothing in SMN2, and the fix

### Diagnosis

Locus: E1b's SMN cut of HPRC release 2's p98-k311 chr5 graph (chr5:69,399,946-71,500,091; 44,534 nodes;
six haplotype stretches, each one contig). For each haplotype the path-walk chain was compared with the
contig's own alignment to GRCh38: HPRC's winnowmap BAMs for HG00673 and HG00733; for HG002, which has no
winnowmap BAM at the HPRC path, an asm5 alignment (mappy) of the stretch to chr5:69.4-71.5 Mb. The rows
cover the SERF1B-SMN2 block (SERF1B 70,025,250; SMN2 70,049,637-70,078,522). Hap coordinates are on the
contig. This table comes from a local re-cut of the same graph with the same code and from the alignments
named, not from a run summary.

| Haplotype | Path-walk chain (strand +) | Chain gap (no anchors) | Contig's own alignment over the block |
|---|---|---|---|
| HG00673#1 | 71,509,839-71,598,270 → 69,900,036-69,988,426; 71,739,563-71,990,515 → 70,129,680-70,377,169 | hap 71,598,270 +141,293 bp, GRCh38 69,988,426 +141,254 bp | winnowmap 71,518,061-71,797,925 → 69,930,074-70,209,881, **strand −** |
| HG00673#2 | 71,143,374-71,231,809 → 69,900,036-69,988,426; 71,373,107-71,624,218 → 70,129,680-70,377,169 | hap +141,298, GRCh38 69,988,426 +141,254 | winnowmap 71,178,082-71,465,675 → 69,895,039-70,183,389, **−** (and 71,743,445-71,921,953 → 69,895,039-70,073,978, +) |
| HG00733#1 | 70,234,691-70,323,113 → 69,900,036-69,988,426; 70,458,071-70,708,988 → 70,129,680-70,377,169 | hap +134,958, GRCh38 69,988,426 +141,254 | winnowmap 70,222,050-70,550,619 → 69,895,039-70,228,331, **−** |
| HG00733#2 | 73,178,861-73,267,346 → 69,900,036-69,988,426; 73,408,984-73,495,281 → 70,129,680-70,216,024 | hap +141,638, GRCh38 69,988,426 +141,254 | winnowmap: none from this contig over 69.66-70.25 Mb; another contig (JAHEPP020000018.1:0-125,922 → 70,043,987-70,169,841, +) |
| HG002#1 | 77,366,148-77,545,937 → 69,789,453-69,967,886; 77,672,721-77,759,038 → 70,129,680-70,216,024 | hap +126,784, GRCh38 69,967,886 +161,794 | asm5 77,480,300-77,865,143 → 69,797,439-70,215,952, **−** |
| HG002#2 | 71,621,762-71,710,188 → 69,900,036-69,988,426; 71,851,468-72,237,732 → 70,129,680-70,511,317 | hap +141,280, GRCh38 69,988,426 +141,254 | asm5: the block falls inside 71,476,532-72,135,303 → 70,577,539-71,337,101, − (the SMN1 copy) |

What the table shows:

- **All six haplotypes carry the 141 kb block GRCh38 chr5:69,988,427-70,129,680, which holds SERF1B and
  SMN2, in the opposite orientation to GRCh38.** The block sits between two inverted repeats: GRCh38
  69,902,115-69,988,426 aligns to the reverse complement of 70,129,680-70,216,028 (85,954 of 86,463 bp
  matched). The chain anchors each haplotype's repeat arms on the forward strand and leaves the block as a
  gap of the same length on both sides; winnowmap instead aligns arm, block and arm as one reverse-strand
  alignment. Both agree that the block is inverted.
- **Inside the gap, mappy (asm20) finds one reverse-strand hit spanning it** in every haplotype (for
  example HG00673#1: 141,096 bp matched over 141,359), and no forward hit.
- **`diff()` kept forward hits only** (`h.strand == 1`, the old line 198), so it fell back to one
  replacement record per haplotype (REF 141,254 bp, ALT 126,784 to 141,638 bp). Truvari cannot match the
  small truth variants inside such a record, hence SMN2 0/65 and SERF1B 0/37.
- It was not chain penalty or the fallback order: the chain was correct on both sides of the block, and
  it was not copy assignment in the sense of the variation being moved to SMN1. SMN1's 57/60 were
  already right; SMN2's variation was not called anywhere.
- Aligners also disagree on where the block goes: winnowmap puts HG00733#2's SMN2 copy on a second contig,
  and the region-level asm5 alignment of HG002#2 places the inverted block on the SMN1 copy.

### Fix

`pathwalk_call.py`, `diff()`: keep mappy hits on both strands; for a reverse hit, read the variants inside
it against the reverse complement of the haplotype interval (minimap2's CIGAR for a reverse hit aligns the
reference to the reverse-complemented query). The flanks are recursed as before. This calls an inversion
in place as the SNVs, indels and SVs inside it, as the winnowmap truth does; no record is written for the
inversion itself. Regression test `test_inverted_block_is_called_in_place` (a 1.5 kb block walked in
reverse with one SNP inside; before the fix: one replacement record; after: the SNP at its GRCh38
position).

### Before and after (released p98-k311 graph, E1b)

Before: run 46227023030 (`frontier_e1b_rep1.json`); after: run 46230424250 (`frontier_e1b_rep2.json`).
Same graph cut, truth and scoring. Truth variants matched / truth variants in the gene (HG00673 and HG00733
summed; GIAB has no HG002 regions in the SMN SDs). `--refill-ends` gives identical numbers in both runs.

| Gene | Released VCF (a10k) | path-walk before | path-walk after |
|---|---|---|---|
| GTF2H2C | 67/293 | 280/293 | 280/293 |
| SERF1B | 33/37 | 0/37 | 37/37 |
| SMN2 | 56/65 | 0/65 | 65/65 |
| SERF1A | 0/77 | 69/77 | 69/77 |
| SMN1 | 32/60 | 57/60 | 57/60 |
| NAIP | 187/281 | 277/281 | 277/281 |
| GTF2H2 | 124/216 | 215/216 | 215/216 |
| OCLN | 300/310 | 295/310 | 295/310 |

Locus totals, path-walk before → after: SMN F1 in SDs 0.816 → 0.857 (recall 0.803 → 0.876, precision 0.828
→ 0.839); SV F1 0.581 → 0.604; outside SDs unchanged (F1 0.917, precision 0.871, so the extra false calls
outside SDs that the gate review flagged are not explained by this bug).

The same bug cost calls in 22q11.2: there in-SD recall rose from 0.940 to 0.985 (F1 0.937 → 0.960;
precision 0.935 → 0.937), and the two distal genes the gate review flagged recovered fully: HIC2 34/58 →
58/58 and TMEM191C 17/61 → 61/61. So those losses were inverted segments, not edge effects of the cut graph.
17q21.31 is unchanged (plain F1 in SDs 0.685, refill 0.955). This is again agreement with an
alignment-based truth, now also inside inverted blocks; it does not answer must-fix 1.

### c.840C>T, the SMN1/SMN2 paralog-distinguishing site

Located from the exon 7 sequence (c.840 is exon 7 +6; `GGTTT[C/T]AGACAAAATCAAAAAGAAGG`): GRCh38
chr5:70,951,946 (C, in SMN1) and chr5:70,076,526 (T, in SMN2), each inside its Ensembl 112 gene and each the
only match in the locus. `extract_locus.py c840` reports, per haplotype, the exon 7 copies of each type in
the haplotype's own locus sequence and what truth and each call set say at both sites (`loci.r5.c840` in
`frontier_e1b_rep2.json`):

| Haplotype | Exon 7 copies in the assembly (C / T type) | Truth at SMN1 / SMN2 site | path-walk after | Released VCF |
|---|---|---|---|---|
| HG00673#1 | 1 / 1 | ref / ref | ref / ref | ref / ref |
| HG00673#2 | 1 / 1 | ref / ref | ref / ref | ref / ref |
| HG00733#1 | 1 / 0 | ref / deleted (6,310 bp) | ref / deleted (6,310 bp) | ref / ref |
| HG00733#2 | 1 / 1 | not callable / ref | ref / ref | ref / ref |
| HG002#1 | 1 / 1 | not callable / not callable | ref / ref | ref / ref |
| HG002#2 | 1 / 1 | not callable / not callable | ref / ref | ref / ref |

Every haplotype has one C-type (SMN1) exon 7, and every caller leaves the C base at the SMN1 site, so the
SMN1-type copy lands in SMN1 for all six. HG00733#1 has no T-type exon 7: its SMN2 copy carries a 6,310 bp
deletion over chr5:70,072,862-70,079,172 that removes the site; truth and path-walk (after the fix) both
call it, and the released VCF gives no non-reference allele there. Before the fix path-walk covered the
SMN2 site with the 141 kb replacement record in all six haplotypes (local re-run of the same cut). "ref"
means no record with a non-reference allele covers the site, which for path-walk and the released VCF
cannot be told apart from "not called". This is six haplotypes of three people and says nothing clinical.

## B. Planted variants: copy assignment with the truth set by construction

### Method

`pipeline/benchmark/frontier/plant.py` takes the Tier 4 `tier4-hard` monolithic 22q11.2 input (GRCh38
chr22:18,600,000-21,500,000 and the six haplotype stretches of HG00673, HG00733 and HG002, cut exactly as
Tier 4 cuts them) and writes 500 variants into the haplotypes: 400 SNVs, 80 indels of 1-10 bp and 20 SVs of
100-500 bp (half insertions, half deletions for indels and SVs), each into one haplotype at a random base.

- **Truth by construction.** Before planting, each haplotype is aligned to the GRCh38 region (asm5, the
  preset Tier 4 cuts its inputs with). A site is accepted only where the base and 200 bp on each side (plus
  any deleted bases) match GRCh38 exactly, colinearly, through one forward primary alignment with MAPQ >= 50,
  and only inside a GIAB v3.3 segmental duplication. The variant's GRCh38 position is that base's projection;
  nothing is realigned after planting.
- **Paralog copies.** The same 401+ bp window is aligned to the whole GRCh38 region (asm20, up to 20 hits);
  every other hit covering >= 90% of the window at >= 95% identity is a paralog copy, and the window's site in
  that copy is where a call in the wrong copy would land (base complemented for a reverse-strand copy).
  Sites whose window is identical to at least one paralog (no paralog difference within 200 bp) were drawn
  first; all 500 sites came from this group, so for each variant the 401 bp around it does not say which copy
  it is in. Sites in one haplotype are >= 2 kb apart.
- **Graph and calls.** Stage `frontier-plant` (run 46281167479) builds the monolithic graph from the planted
  haplotypes with Tier 4's p98 settings (`-p 98 -s 10000 -k 47`), then calls it with `vg deconstruct -P GRCh38
  -a`, `vcfbub -l 0 -a 10000` and `vcfwave` (as Tier 4 scores it), and with `pathwalk_call.py` (plain, with
  the inversion fix of part A).
- **Scoring, planted variants only, per haplotype.** Right copy: a call in that haplotype at the true
  position with the same SNV base, the same indel length change within 10 bp, or an SV of the same type with
  >= 70% size similarity within 500 bp. Wrong copy: no such call at the true position, but one at a paralog's
  matching site. Missed: neither. All 500 planted variants are inside SDs. Summary:
  [`docs/frontier_runs/frontier_plant_rep1.json`](frontier_runs/frontier_plant_rep1.json) (seed 1).

### Results

| Caller | Variants | Right copy | Wrong copy | Missed |
|---|---|---|---|---|
| vg deconstruct (vcfbub -a 10000) | all 500 | 428 | 54 | 18 |
| | SNVs (400) | 344 | 42 | 14 |
| | indels (80) | 68 | 11 | 1 |
| | SVs (20) | 16 | 1 | 3 |
| path-walk | all 500 | 490 | 5 | 5 |
| | SNVs (400) | 392 | 4 | 4 |
| | indels (80) | 79 | 0 | 1 |
| | SVs (20) | 19 | 1 | 0 |

No planted variant was found in both its own copy and a paralog by either caller.

What this shows: on variants whose copy is known by construction and whose 200 bp context is shared with
another GRCh38 copy, path-walk puts 490 of 500 in the right copy, against 428 of 500 for vg deconstruct on the
same graph. vg deconstruct's errors are mostly placement, not loss: 54 variants land only in a paralog, 18
are missed. This test does not use the alignment-based truth, so this part of the 22q11.2 result does not
rest on it.

### Limits

- **The projection is still an alignment.** Each site's GRCh38 position is where the haplotype's own asm5
  alignment puts it. Sites are restricted to exact 401+ bp colinear stretches of a single primary alignment,
  but if that alignment put a whole haplotype copy on the wrong GRCh38 paralog, the "right copy" would be
  wrong for both callers alike.
- **In-graph haplotypes** (gate must-fix 2): every planted haplotype is in the graph it is called from.
  Out-of-sample genotyping is not tested here.
- **One seed, one locus, one PGGB setting**, six haplotypes of three people. No chunked graph was built for
  the planted haplotypes (planting changes the haplotype sequence, so the chunk projections would have to
  be redone).
- **Matching is by position and allele, not sequence**, for indels and SVs; a call in a paralog with the same
  allele that the haplotype carried naturally would count as wrong copy. The windows were chosen identical
  to the paralog in GRCh38, which makes such a coincidence unlikely but not excluded.

## Files

`pipeline/benchmark/frontier/pathwalk_call.py` (reverse mappy hits), `pipeline/benchmark/frontier/extract_locus.py`
(`c840`), `pipeline/benchmark/frontier/plant.py`, `.github/workflows/experiment.yml` (c.840 step in `e1b-call`,
stage `frontier-plant`), tests in `tests/test_pathwalk_call.py`, `tests/test_extract_locus.py`,
`tests/test_plant.py`. Runs: 46230424250 (E1b after the fix), 46281167479 (planted variants; an earlier
dispatch, 46230846426, failed in input prep for want of the chr17 reference).
