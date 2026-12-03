"""Frontier E1: pathwalk_call.py calls each haplotype path against GRCh38 by colinear chaining.

Tiny hand-made GFAs; expected records are worked out by hand from the node sequences.
The reference path GRCh38#0#chr1:1000-1100 starts at 1000, so POS = 1000 + 0-based offset + 1.
"""
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import pathwalk_call  # noqa: E402

REF = "GRCh38#0#chr1:1000-1100"


def gfa(tmp_path, segs, paths):
    lines = ["H\tVN:Z:1.0"] + [f"S\t{n}\t{s}" for n, s in segs.items()]
    edges = set()
    for steps in paths.values():
        st = steps.split(",")
        edges.update(zip(st, st[1:]))
    lines += [f"L\t{a[:-1]}\t{a[-1]}\t{b[:-1]}\t{b[-1]}\t0M" for a, b in sorted(edges)]
    lines += [f"P\t{n}\t{s}\t*" for n, s in paths.items()]
    p = tmp_path / "g.gfa"
    p.write_text("\n".join(lines) + "\n")
    return str(p)


def call(tmp_path, segs, paths, *args):
    out = tmp_path / "out.vcf"
    pathwalk_call.main([gfa(tmp_path, segs, paths), str(out), *args])
    head = [l for l in out.read_text().splitlines() if l.startswith("#CHROM")][0].split("\t")
    body = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    return head[9:], [f[:2] + f[3:5] + f[9:] for f in body]


SEGS = {"1": "ACGTACGT", "2": "A", "3": "G", "4": "TTGCATGC"}


def test_snp_bubble_phased_per_sample(tmp_path):
    samples, recs = call(tmp_path, SEGS, {
        REF: "1+,2+,4+", "S1#1#c": "1+,3+,4+", "S1#2#c": "1+,2+,4+", "S2#1#c": "1+,2+,4+", "S2#2#c": "1+,3+,4+"})
    assert samples == ["S1", "S2"]
    assert recs == [["chr1", "1009", "A", "G", "1|0", "0|1"]]


def test_insertion(tmp_path):
    _, recs = call(tmp_path, dict(SEGS, **{"5": "CCC"}), {REF: "1+,4+", "S1#1#c": "1+,5+,4+", "S1#2#c": "1+,4+"})
    assert recs == [["chr1", "1008", "T", "TCCC", "1|0"]]


def test_deletion_is_left_aligned(tmp_path):
    # R = ACGTACGT GT TTGCATGC; deleting the GT at offsets 8-9 equals deleting offsets 6-7 (anchor C at 5)
    _, recs = call(tmp_path, dict(SEGS, **{"6": "GT"}), {REF: "1+,6+,4+", "S1#1#c": "1+,4+", "S1#2#c": "1+,4+"})
    assert recs == [["chr1", "1006", "CGT", "C", "1|1"]]


LOOP = {"1": "AAAAC", "2": "GATTACA", "3": "C", "4": "T", "5": "CCTGG", "6": "TTTTG", "7": "GGGAA"}


def test_looping_reference_places_variant_in_second_copy(tmp_path):
    # GRCh38 walks the collapsed paralog (nodes 2, 3, 5) twice: copy A at offsets 5-18, copy B at 23-36.
    # The haplotype's C>T is in copy B (offset 30, POS 1031); the first reference visit of node 3 is 1013.
    # vg deconstruct on this graph reports the whole loop as one site (POS 6) and gives the nested
    # C>T site no genotype (CONFLICT), so the call survives only if that loop-sized site is kept.
    _, recs = call(tmp_path, LOOP, {REF: "1+,2+,3+,5+,6+,2+,3+,5+,7+", "S1#1#c": "1+,2+,3+,5+,6+,2+,4+,5+,7+"})
    assert recs == [["chr1", "1031", "C", "T", "1|."]]


def test_refill_reads_a_collapsed_reference_tail_from_the_haplotype(tmp_path):
    # GRCh38 ends by re-walking copy A (offsets 23-36); the haplotype passes those nodes once, then a
    # private node. Plain: only copy A's C>T (1013). --refill-ends: copy B's (1031) too.
    paths = {REF: "1+,2+,3+,5+,6+,2+,3+,5+", "S1#1#c": "1+,2+,4+,5+,6+,7+"}
    assert call(tmp_path, LOOP, paths)[1] == [["chr1", "1013", "C", "T", "1|."]]
    assert call(tmp_path, LOOP, paths, "--refill-ends")[1] == [["chr1", "1013", "C", "T", "1|."],
                                                                ["chr1", "1031", "C", "T", "1|."]]


def test_chain_stays_colinear_when_a_segment_moves(tmp_path):
    # R = u1 X u2 u3, H = u1 u2 X u3: the heavier colinear chain u1 u2 u3 gives X deleted after u1
    # and inserted after u2; following H's order back to R's X would drop u2 instead.
    segs = {"u1": "GGGGA", "X": "CTCTAG", "u2": "TTCATTCATC", "u3": "AAGGT"}
    _, recs = call(tmp_path, segs, {REF: "u1+,X+,u2+,u3+", "S1#1#c": "u1+,u2+,X+,u3+"})
    assert recs == [["chr1", "1005", "ACTCTAG", "A", "1|."], ["chr1", "1021", "C", "CCTCTAG", "1|."]]


def test_reverse_oriented_haplotype_path(tmp_path):
    # the same haplotype as the SNP test, stored on the other strand
    _, recs = call(tmp_path, SEGS, {REF: "1+,2+,4+", "S1#1#c": "4-,3-,1-", "S1#2#c": "1+,2+,4+"})
    assert recs == [["chr1", "1009", "A", "G", "1|0"]]


def test_long_insertion_is_one_sequence_resolved_record(tmp_path):
    ins = "ACGGTC" * 10  # 60 bp ending in C, so it cannot shift left past the anchor T
    _, recs = call(tmp_path, dict(SEGS, **{"5": ins}), {REF: "1+,4+", "S1#1#c": "1+,5+,4+", "S1#2#c": "1+,4+"})
    assert recs == [["chr1", "1008", "T", "T" + ins, "1|0"]]


def test_large_interval_goes_through_mappy(tmp_path):
    pytest.importorskip("mappy")
    rnd = random.Random(7)
    X = "".join(rnd.choice("ACGT") for _ in range(1500))
    snp = "A" if X[50] != "A" else "C"
    ins = "".join(rnd.choice("ACGT") for _ in range(59)) + ("G" if X[1449] != "G" else "T")
    Y = X[:50] + snp + X[51:1450] + ins + X[1450:]
    segs = {"1": "ACGTACGTACGTACGTACGT", "X": X, "Y": Y, "4": "TTGCATGC"}
    _, recs = call(tmp_path, segs, {REF: "1+,X+,4+", "S1#1#c": "1+,Y+,4+"})
    # SNP at offset 20 + 50, insertion after offset 20 + 1449 (its last base differs from the anchor)
    assert recs == [["chr1", "1071", X[50], snp, "1|."], ["chr1", "2470", X[1449], X[1449] + ins, "1|."]]


def test_inverted_block_is_called_in_place(tmp_path):
    # SMN (E1b): every haplotype carries GRCh38's ~141 kb SERF1B-SMN2 block inverted. The haplotype walks the
    # block's nodes in reverse, so they give no anchors; mappy's only hit across the gap is on the reverse
    # strand. The SNP inside the inverted block belongs at its GRCh38 position, not in one replacement record.
    pytest.importorskip("mappy")
    rnd = random.Random(11)
    rs = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    segs = {"1": rs(2000), "a": rs(700), "s": "A", "t": "G", "b": rs(799), "4": rs(2000)}
    _, recs = call(tmp_path, segs, {REF: "1+,a+,s+,b+,4+", "S1#1#c": "1+,b-,t-,a-,4+"})
    assert recs == [["chr1", "3701", "A", "G", "1|."]]
