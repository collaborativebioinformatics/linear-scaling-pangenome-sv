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


def test_shard_regions_cover_every_contig_once_and_balance():
    hdr = ["@HD\tVN:1.6\n"] + [f"@SQ\tSN:c{i}\tLN:{l}\n" for i, l in enumerate([100, 90, 80, 50, 40, 30, 10, 5])]
    sh = realistic.shard_regions(hdr, 3)
    names = [r for s in sh for r in s]
    assert sorted(names) == sorted([f"c{i}" for i in range(8)] + ["*"]) and len(names) == len(set(names))
    load = [sum(dict((f"c{i}", l) for i, l in enumerate([100, 90, 80, 50, 40, 30, 10, 5])).get(r, 20) for r in s) for s in sh]
    assert max(load) - min(load) <= 30
    assert realistic.shard_regions(hdr, 3) == sh   # deterministic


def test_canon():
    assert realistic.canon("TTT") == "AAA" and realistic.canon("ACG") == "ACG" and realistic.revcomp("AACG") == "CGTT"


def test_kmer_filter_drops_repeated_kmers_and_splits_runs(tmp_path, monkeypatch):
    monkeypatch.setattr(realistic, "K", 3)
    seq = "ACGTTGCAAC"
    (tmp_path / "c.fa").write_text(f">region\n{seq}\n")
    bad = realistic.canon("TTG")                     # k-mer at offset 3
    (tmp_path / "all.tsv").write_text(f"{bad}\t50\n{realistic.canon('ACG')}\t12\n")
    (tmp_path / "in.tsv").write_text(f"{bad}\t2\n{realistic.canon('ACG')}\t5\n")   # ACG: 7 outside, kept
    st = realistic.kmer_filter(str(tmp_path / "c.fa"), str(tmp_path / "all.tsv"), str(tmp_path / "in.tsv"),
                               str(tmp_path / "o.fa"), max_outside=10)
    out = dict(realistic.read_fasta(str(tmp_path / "o.fa")))
    # TTG (offset 3) and its reverse complement CAA (offset 6) are one canonical k-mer: both dropped
    assert list(out.values()) == ["ACGTT", "TGCA", "AAC"]
    assert st["candidate_kmers"] == 8 and st["dropped_kmers"] == 2 and st["distinct_dropped_kmers"] == 1


def test_bbduk_counts_and_reads_merge(tmp_path):
    (tmp_path / "b.log").write_text("Input:                  \t1000 reads \t\t150000 bases.\n"
                                    "Contaminants:           \t12 reads (1.20%) \t1800 bases (1.20%)\n")
    assert realistic.bbduk_counts(str(tmp_path / "b.log")) == (1000, 12)
    for k, (i, kept, sec) in enumerate([(1000, 12, 60), (500, 3, 90)], 1):
        json.dump({"shard": k, "reads_in": i, "reads_kept": kept, "seconds": sec}, open(tmp_path / f"s{k}.json", "w"))
    r = realistic.reads_merge("S", str(tmp_path / "r.json"), [str(tmp_path / "s2.json"), str(tmp_path / "s1.json")])
    assert (r["reads_streamed"], r["reads_recruited"], r["max_shard_seconds"], r["shards"]) == (1500, 15, 90, 2)


def test_batches_keep_big_contigs_and_unplaced_alone():
    hdr = ["@SQ\tSN:chr1\tLN:248956422\n", "@SQ\tSN:chrUn_x\tLN:5000\n", "@SQ\tSN:chr21\tLN:46709983\n",
           "@SQ\tSN:HLA-A\tLN:3000\n"]
    assert realistic.batches(["chr1", "*", "chrUn_x", "HLA-A", "chr21"], hdr) == [["chr1"], ["*"], ["chr21"], ["chrUn_x", "HLA-A"]]


def test_post_hoc_arm_is_separate_and_never_the_verdict(tmp_path):
    res = tmp_path / "res"
    res.mkdir()
    for s, g, gph in (("HG00350", 0.03, -0.01), ("HG002", 0.02, 0.0)):
        for p, f1 in (("deconstruct", 0.9), ("pathwalk", 0.9 + g), ("deconstruct-posthoc", 0.8), ("pathwalk-posthoc", 0.8 + gph)):
            json.dump({"sd": {"f1": f1}}, open(res / f"vcfeval_{s}_{p}.json", "w"))
    a = realistic.summarize(str(res), str(tmp_path / "o.json"))["analysis"]
    assert a["paired_in_sd_f1_gain"] == {"HG002": 0.02, "HG00350": 0.03} and a["verdict"]["claim"] == "survives"
    ph = a["post_hoc_index_elsewhere"]
    assert ph["label"].startswith("POST HOC") and ph["paired_in_sd_f1_gain"] == {"HG002": 0.0, "HG00350": -0.01}
    assert ph["verdict"]["claim"].startswith("post hoc arm")


def test_combine_later_runs_win(tmp_path):
    one = {"run": 1, "samples": {"A": {"x": 1}, "B": {"x": 1}}, "reads": {"A": {}}, "kmers": {"k": 1}}
    two = {"run": 2, "samples": {"B": {"x": 2}}, "reads": {"B": {}}}
    json.dump(one, open(tmp_path / "1.json", "w")); json.dump(two, open(tmp_path / "2.json", "w"))
    d = realistic.combine(str(tmp_path / "o.json"), [str(tmp_path / "1.json"), str(tmp_path / "2.json")])
    assert d["samples"] == {"A": {"x": 1}, "B": {"x": 2}} and set(d["reads"]) == {"A", "B"} and d["kmers"] == {"k": 1}
    assert [r["run"] for r in d["runs"]] == [1, 2]


def test_kmer_filter_writes_kmers_seen_elsewhere(tmp_path, monkeypatch):
    monkeypatch.setattr(realistic, "K", 3)
    (tmp_path / "c.fa").write_text(">region\nACGTTG\n")
    (tmp_path / "all.tsv").write_text("ACG\t3\nCAA\t1\nAAC\t2\n")
    (tmp_path / "in.tsv").write_text("ACG\t3\nCAA\t0\nAAC\t1\n")
    st = realistic.kmer_filter(str(tmp_path / "c.fa"), str(tmp_path / "all.tsv"), str(tmp_path / "in.tsv"),
                               str(tmp_path / "o.fa"), elsewhere_fa=str(tmp_path / "e.fa"))
    assert sorted(dict(realistic.read_fasta(str(tmp_path / "e.fa"))).values()) == ["AAC", "CAA"]
    assert st["kmers_seen_elsewhere"] == 2
