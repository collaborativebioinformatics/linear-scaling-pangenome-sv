"""Frontier held-out: heldout.py turns per-haplotype calls into PanGenie bubbles and genotypes back into calls."""
import os
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import heldout  # noqa: E402

REF = "ACGTACGTAC" * 20  # 200 bp, chr1


def _write(tmp_path, recs, samples=("S1", "S2")):
    pysam = pytest.importorskip("pysam")
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{REF}\n")
    pysam.faidx(str(fa))
    v = tmp_path / "in.vcf"
    v.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"
                 + "".join(f"chr1\t{p}\t.\t{r}\t{a}\t60\tPASS\t.\tGT\t" + "\t".join(g) + "\n" for p, r, a, g in recs))
    return str(v), str(fa)


def _body(path):
    return [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#")]


def test_overlapping_calls_become_one_bubble_with_anchor(tmp_path):
    # REF 1-based 12-14 = "CGT". S1#1 deletes 13-14 (anchor at 12), S2#2 has a SNV at 13 (G>T).
    assert REF[11:14] == "CGT"
    v, fa = _write(tmp_path, [(12, "CGT", "C", ("1|0", "0|0")), (13, "G", "T", ("0|0", "0|1"))])
    st = heldout.bubbles(v, fa, str(tmp_path / "b.vcf"), str(tmp_path / "b.tsv"))
    (rec,) = _body(tmp_path / "b.vcf")
    # anchor base at 11 (1-based), bubble spans 11-14: REF "ACGT"
    assert rec[1] == "11" and rec[3] == "ACGT"
    assert rec[4].split(",") == ["AC", "ACTT"]
    assert rec[9:] == ["1|0", "0|2"]
    assert st["bubbles"] == 1 and st["samples"] == ["S1", "S2"]
    t = heldout.load_alleles(str(tmp_path / "b.tsv"))
    assert t[11] == {"AC": [("12", "CGT", "C")], "ACTT": [("13", "G", "T")]}


def test_calls_within_gap_merge_and_far_calls_stay_apart(tmp_path):
    # SNVs at 20 and 40 (20 bp apart, < 31) merge; one at 120 is a bubble of its own
    recs = [(20, REF[19], "A" if REF[19] != "A" else "C", ("1|0", "0|0")),
            (40, REF[39], "A" if REF[39] != "A" else "C", ("0|0", "1|0")),
            (120, REF[119], "A" if REF[119] != "A" else "C", ("0|1", "0|0"))]
    v, fa = _write(tmp_path, recs)
    heldout.bubbles(v, fa, str(tmp_path / "b.vcf"), str(tmp_path / "b.tsv"))
    body = _body(tmp_path / "b.vcf")
    assert [r[1] for r in body] == ["19", "119"]
    assert len(body[0][4].split(",")) == 2 and body[0][9:] == ["1|0", "2|0"]
    heldout.bubbles(v, fa, str(tmp_path / "c.vcf"), str(tmp_path / "c.tsv"), gap=5)
    assert len(_body(tmp_path / "c.vcf")) == 3


def test_missing_haplotype_and_missing_filter(tmp_path):
    recs = [(50, REF[49], "A" if REF[49] != "A" else "C", ("1|.", "0|0"))]
    v, fa = _write(tmp_path, recs)
    heldout.bubbles(v, fa, str(tmp_path / "b.vcf"), str(tmp_path / "b.tsv"), max_missing=0.5)
    (rec,) = _body(tmp_path / "b.vcf")
    assert rec[9:] == ["1|.", "0|0"]
    st = heldout.bubbles(v, fa, str(tmp_path / "c.vcf"), str(tmp_path / "c.tsv"), max_missing=0.2)  # 1 of 4 > 20%
    assert _body(tmp_path / "c.vcf") == [] and st["dropped_missing"] == 1


def test_reference_sample_column_is_ignored(tmp_path):
    recs = [(50, REF[49], "A" if REF[49] != "A" else "C", ("0", "1|1"))]
    v, fa = _write(tmp_path, recs, samples=("GRCh38", "S1"))
    st = heldout.bubbles(v, fa, str(tmp_path / "b.vcf"), str(tmp_path / "b.tsv"))
    assert st["samples"] == ["S1"] and _body(tmp_path / "b.vcf")[0][9:] == ["1|1"]


def test_primitives_from_bubble_genotypes(tmp_path):
    t = tmp_path / "a.tsv"
    t.write_text("pos\tallele\tcalls\n10\tAC\t11:CGT:C\n10\tACTT\t12:G:T;13:T:A\n10\tACTA\t12:G:T\n")
    g = tmp_path / "g.vcf"
    g.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG00733\n"
                 "chr1\t10\t.\tACGT\tAC,ACTT,ACTA\t.\tPASS\t.\tGT:GQ\t2/3:50\n"
                 "chr1\t90\t.\tA\tC\t.\tPASS\t.\tGT:GQ\t0/0:50\n")
    st = heldout.primitives(str(g), str(t), str(tmp_path / "o.vcf"))
    got = {(r[1], r[3], r[4]): r[9] for r in _body(tmp_path / "o.vcf")}
    # 12:G>T is on both alleles (1/1); 13:T>A only on ACTT (0/1); 11:CGT>C not called
    assert got == {("12", "G", "T"): "1/1", ("13", "T", "A"): "0/1"}
    assert st["hom_ref"] == 1 and st.get("unmatched_alleles", 0) == 0


def test_intersect_beds_and_ceiling(tmp_path):
    pytest.importorskip("pysam")   # ceiling() goes through tier3/score_vs_truth.py, which imports pysam
    a, b = tmp_path / "a.bed", tmp_path / "b.bed"
    a.write_text("chr1\t0\t100\nchr1\t200\t300\n")
    b.write_text("chr1\t50\t250\n")
    out = heldout.intersect_beds(str(a), str(b), str(tmp_path / "o.bed"))
    assert open(out).read() == "chr1\t50\t100\nchr1\t200\t250\n"
    sd = ([60], [70])  # SD at 60-70
    truth = {(65, "A", "C"), (80, "G", "T"), (210, "A", "A" + "T" * 60), (400, "A", "G")}
    panel = {(65, "A", "C"), (210, "A", "A" + "T" * 60)}
    c = heldout.ceiling(truth, panel, out, "chr1", sd, sv=False)
    assert c["sd"] == {"truth": 1, "in_panel": 1, "fraction": 1.0}
    assert c["total"] == {"truth": 3, "in_panel": 2, "fraction": 0.6667}   # 400 is outside the BED
    assert heldout.ceiling(truth, panel, out, "chr1", sd, sv=True)["total"]["truth"] == 1
