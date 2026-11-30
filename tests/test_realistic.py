"""Frontier realistic held-out test: sample table, intervals, truth records, vcfeval parsing, bootstrap and verdict."""
import gzip
import json
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import realistic  # noqa: E402


def test_sample_table_has_ten_hprc_people_plus_hg002_and_no_panel_member():
    rows = realistic.load_table()
    names = [r["sample"] for r in rows]
    assert len(names) == 11 and names[-1] == "HG002" and len(set(names)) == 11
    panel = {l.split("\t")[1] for l in open(os.path.join(ROOT, "pipeline", "benchmark", "tier4", "haps_heldout.tsv"))
             if not l.startswith("region")}
    assert not panel & set(names) and not {"HG00673", "HG00733"} & set(names)
    assert {r["superpopulation"] for r in rows[:10]} == {"AFR", "AMR", "EAS", "EUR", "SAS"}
    assert all(r["reads_url"].endswith(".final.cram") and r["truth"] in ("HPRC", "HPRC_PLUS") for r in rows[:10])
    assert rows[-1]["truth"] == "GIAB" and rows[-1]["subsample"] == "42.72"


def test_cli_samples_reads_truth(capsys):
    realistic.main(["samples", "--only", "HG002, HG00350"])
    assert json.loads(capsys.readouterr().out) == ["HG00350", "HG002"]
    realistic.main(["reads", "HG00350"])
    url, sub = capsys.readouterr().out.split()
    assert url.endswith("HG00350.final.cram") and sub == "-"
    realistic.main(["truth-samples"])
    out = capsys.readouterr().out.split()
    assert len(out) == 10 and "NA18906:HPRC_PLUS" in out and not any(x.startswith("HG002:") for x in out)


def test_interval_ops():
    a = [("c", 0, 100), ("c", 200, 300)]
    b = [("c", 50, 250)]
    assert realistic.intersect(a, b) == [("c", 50, 100), ("c", 200, 250)]
    assert realistic.subtract(a, b) == [("c", 0, 50), ("c", 250, 300)]
    assert realistic.merge([("c", 5, 10), ("c", 0, 6), ("d", 1, 2)]) == [("c", 0, 10), ("d", 1, 2)]
    assert realistic.inside("c", 99, a) and not realistic.inside("c", 100, a)


def test_partners_keep_other_chromosomes_overlapping_the_region(tmp_path):
    p = tmp_path / "sd.txt.gz"
    rows = ["0\tchr22\t100\t200\tx\t0\t+\tchr1\t1000\t1100",
            "0\tchr22\t150\t260\tx\t0\t+\tchr1\t1050\t1200",    # merges with the first partner
            "0\tchr22\t100\t200\tx\t0\t+\tchr22\t5000\t5100",   # same chromosome: already in the reference
            "0\tchr22\t900\t950\tx\t0\t+\tchr2\t10\t60",        # outside the region
            "0\tchr7\t100\t200\tx\t0\t+\tchr22\t120\t220"]      # other direction: listed under chr22 too in UCSC
    with gzip.open(p, "wt") as fh:
        fh.write("\n".join(rows) + "\n")
    assert realistic.partners(str(p), "chr22", 50, 500, str(tmp_path / "o.bed")) == [("chr1", 1000, 1200)]


def test_diploid_records():
    h1 = {(10, "A"): "G", (20, "C"): "T", (30, "G"): "A"}
    h2 = {(10, "A"): "G", (20, "C"): "CA", (40, "T"): "C"}
    assert realistic.diploid_records(h1, h2) == [(10, "A", ["G"], "1|1"), (20, "C", ["T", "CA"], "1|2"),
                                                (30, "G", ["A"], "1|0"), (40, "T", ["C"], "0|1")]


def test_parse_vcfeval_summary_takes_the_none_row():
    text = ("Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure\n"
            "----------------------------------------------------------------------------------------------------\n"
            "   60.000                 382            380         10         17     0.9744       0.9574     0.9658\n"
            "     None                 383            381         11         16     0.9719       0.9599     0.9659\n")
    assert realistic.parse_summary(text) == {"tp_base": 383, "tp_call": 381, "fp": 11, "fn": 16,
                                             "precision": 0.9719, "recall": 0.9599, "f1": 0.9659}


def test_prf():
    r = realistic.prf(90, 10, 80, 20)
    assert (r["precision"], r["recall"], r["f1"]) == (0.8, 0.9, round(2 * 0.8 * 0.9 / 1.7, 4))
    assert realistic.prf(0, 0, 0, 0)["f1"] is None


def test_bootstrap_is_seeded_and_brackets_the_mean():
    x = [0.03, 0.02, 0.04, 0.01, 0.05, 0.03, 0.02, 0.04, 0.03, 0.02, 0.017]
    ci = realistic.bootstrap_ci(x)
    assert ci == realistic.bootstrap_ci(x) and ci[0] < sum(x) / len(x) < ci[1] and ci[0] > 0
    assert realistic.bootstrap_ci([]) is None


def test_verdict_survives_and_each_criterion_kills():
    good = [0.03, 0.02, 0.04, 0.01, 0.05, 0.03, 0.02, 0.04, 0.03, 0.02, 0.017]
    assert realistic.verdict(good, 0.017)["claim"] == "survives"
    v = realistic.verdict([0.005, 0.006, 0.02, 0.004, 0.008], 0.02)   # median 0.006 < 0.01
    assert v["1_median"]["killed"] and v["claim"] == "dropped"
    v = realistic.verdict([0.05, 0.04, -0.06, 0.03, -0.05], 0.02)     # CI of the mean spans 0
    assert not v["1_median"]["killed"] and v["2_bootstrap_ci"]["killed"] and v["claim"] == "dropped"
    v = realistic.verdict(good, 0.005)                               # HG002 gain exactly 0.005 kills
    assert v["3_hg002"]["killed"] and v["claim"] == "dropped"
    assert realistic.verdict(good, None)["claim"] == "not confirmed (HG002 missing)"


def test_transfer_check_flags_a_recall_drop_over_005():
    sd = lambda r: {"score": {"all": {"sd": {"recall": r}}}}  # noqa: E731
    prev = {"run": 1, "samples": {"HG002": {"deconstruct": sd(0.95), "pathwalk": sd(0.96)}}}
    ok = realistic.transfer_check({"HG002": {"deconstruct": sd(0.93), "pathwalk": sd(0.95)}, "X": {}}, prev)
    assert ok["label_region_only_numbers"] is False and set(ok["people"]) == {"HG002"}
    bad = realistic.transfer_check({"HG002": {"deconstruct": sd(0.80), "pathwalk": sd(0.95)}}, prev)
    assert bad["label_region_only_numbers"] is True and bad["people"]["HG002"]["deconstruct"]["fails"]


def test_summarize_pairs_people_and_writes_verdict(tmp_path):
    res = tmp_path / "res"
    res.mkdir()
    gains = {"HG00350": 0.03, "HG00320": 0.02, "HG002": 0.017}
    for s, g in gains.items():
        for p, f1 in (("deconstruct", 0.9), ("pathwalk", 0.9 + g)):
            json.dump({"sd": {"f1": f1, "recall": f1, "precision": f1}}, open(res / f"vcfeval_{s}_{p}.json", "w"))
    json.dump({"reference": "GRCh38"}, open(res / "index_pathwalk.json", "w"))
    d = realistic.summarize(str(res), str(tmp_path / "o.json"))
    a = d["analysis"]
    assert a["n"] == 3 and a["paired_in_sd_f1_gain"]["HG002"] == 0.017 and a["median_gain"] == 0.02
    assert d["index"]["pathwalk"]["reference"] == "GRCh38" and a["verdict"]["claim"] == "survives"
    assert "NA18906" in a["missing"] and a["sensitivity_without_hg002"]["n"] == 2


def test_toy_check(tmp_path):
    def vcf(path, uk2000):
        path.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                        "chrT\t1000\t.\tA\tC\t.\tPASS\tAF=0.5;UK=60\n"
                        f"chrT\t2000\t.\tG\tA\t.\tPASS\tAF=0.5;UK={uk2000}\n")
        return str(path)
    r = realistic.toy_check(vcf(tmp_path / "s.vcf", 60), vcf(tmp_path / "m.vcf", 31), str(tmp_path / "o.json"))
    assert r["copied_bubble_kmers_flagged_nonunique"] is True and r["control_bubble_unchanged"] is True
