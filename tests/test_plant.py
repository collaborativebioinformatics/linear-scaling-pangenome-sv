"""Frontier validation: plant.py plants variants in known paralog copies and scores callers on them."""
import csv
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import plant  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402


def test_plant_records_true_position_and_inverted_paralog(tmp_path, monkeypatch):
    monkeypatch.setattr(plant, "TRIES", 5000)
    pytest.importorskip("mappy")
    rnd = random.Random(5)
    s = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    A = s(3000)
    R = s(4000) + A + s(6000) + revcomp(A) + s(4000)  # copy 1 at 4000-7000, inverted copy 2 at 13000-16000
    fa = tmp_path / "in.fa"
    fa.write_text(f">GRCh38#0#chr1:1000-{1000 + len(R)}\n{R}\n>S1#1#c:0-{len(R)}\n{R}\n>S1#2#c:0-{len(R)}\n{R}\n")
    sd = tmp_path / "sd.bed"
    sd.write_text("chr1\t5000\t8000\nchr1\t14000\t17000\n")
    rows = plant.plant(str(fa), str(sd), str(tmp_path / "out.fa"), str(tmp_path / "t.tsv"), n=5, seed=2)
    assert any(r["type"] == "SNV" for r in rows)
    for r in rows:
        p0 = int(r["pos"]) - 1001  # 0-based offset in R
        (pp, st, nm), = [x.split(":") for x in r["paralogs"].split(";")]
        assert (st, nm) == ("-", "0")
        q0 = int(pp) - 1001
        if r["type"] == "SNV":  # copy 1 offset i <-> copy 2 offset 16000 - 1 - (i - 4000), base complemented
            assert q0 == 16000 - 1 - (p0 - 4000) if p0 < 10000 else p0 == 16000 - 1 - (q0 - 4000)
            assert R[p0] == r["ref"] and R[q0] == revcomp(r["ref"])


def test_score_right_wrong_missed(tmp_path):
    t = tmp_path / "t.tsv"
    rows = [{"id": 1, "hap": "S1#1", "type": "SNV", "len": 1, "chrom": "chr1", "pos": 100, "ref": "A", "alt": "G",
             "tier": "diff_free_200bp", "paralog_min_nm": 0, "paralogs": "900:-:0"},
            {"id": 2, "hap": "S1#2", "type": "INDEL", "len": 3, "chrom": "chr1", "pos": 200, "ref": "C", "alt": "CTTT",
             "tier": "diff_free_200bp", "paralog_min_nm": 0, "paralogs": "800:+:0"},
            {"id": 3, "hap": "S1#1", "type": "SNV", "len": 1, "chrom": "chr1", "pos": 300, "ref": "A", "alt": "T",
             "tier": "nearest", "paralog_min_nm": 2, "paralogs": "700:+:2"}]
    with open(t, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    v = tmp_path / "c.vcf"
    v.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                 "chr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t1|0\n"       # 1: right copy
                 "chr1\t803\t.\tG\tGAAA\t60\tPASS\t.\tGT\t0|1\n"    # 2: in its paralog only
                 "chr1\t300\t.\tA\tT\t60\tPASS\t.\tGT\t0|1\n")      # 3: other haplotype, so missed
    res = plant.score(str(t), str(tmp_path / "o.json"), {"c": str(v)})
    assert res["callers"]["c"]["all"] == {"right_copy": 1, "wrong_copy": 1, "missed": 1, "also_in_paralog": 0}
