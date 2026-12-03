"""Frontier E1b: cutting a locus out of a whole-chromosome GFA (P and W lines) for pathwalk_call.py."""
import io
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import extract_locus  # noqa: E402
import pathwalk_call  # noqa: E402

# GRCh38 offsets: 1 0-4, 2 4-8, 3 8-12, 4 12-16, 3 16-20 (paralog revisit), 5 20-24, 6 24-28
GFA = """H\tVN:Z:1.0
S\t1\tAAAA
S\t2\tCCCC
S\t3\tGGGG
S\t4\tTTTT
S\t5\tACGT
S\t6\tGATC
S\t7\tTTGG
S\t8\tCAAC
L\t1\t+\t2\t+\t0M
L\t3\t+\t7\t+\t0M
L\t7\t+\t4\t+\t0M
L\t6\t+\t8\t+\t0M
P\tGRCh38#0#chr1\t1+,2+,3+,4+,3+,5+,6+\t*
P\tGRCh38#0#chr10\t2+,3+,4+\t*
P\tCHM13#0#chr1\t1+,2+,3+,4+,3+,5+,6+\t*
W\tHG002\t1\tctgA\t100\t148\t>1>2>3>7>4>3>5>6>8>8>8>2
P\tHG002#2#c1\t1+,2+,3+\t*
P\tHG002#2#c2\t6-,5-,3-,4-\t*
P\tHG00733#1#main\t2+,3+,4+,3+,5+\t*
P\tHG00733#1#para\t4+,3+\t*
P\tHG00733#1#dup\t3+,3+,3+\t*
"""


def test_extract_cuts_paths_and_calls(tmp_path, monkeypatch):
    monkeypatch.setattr(extract_locus, "GAP", 10)
    monkeypatch.setattr(extract_locus, "MIN_BP", 4)
    out = tmp_path / "locus.gfa"
    info = extract_locus.extract(lambda: io.StringIO(GFA), "chr1", 5, 22, str(out))
    assert info["grch38_offset"] == 4 and info["grch38_bp"] == 20
    assert info["gfa"] == {"segments": 5, "links": 2}   # flank nodes 1, 6 and the far node 8 dropped
    text = out.read_text()
    paths = {f[1]: f[2] for f in (l.split("\t") for l in text.splitlines()) if f[0] == "P"}
    assert paths == {
        "GRCh38#0#chr1:4-24": "2+,3+,4+,3+,5+",
        "HG002#1#ctgA:104-128": "2+,3+,7+,4+,3+,5+",   # the stray hit 16 bp past the locus is cut off
        "HG002#2#c2:4-16": "5-,3-,4-",                  # split haplotype: both contigs, reverse strand kept
        "HG002#2#c1:4-12": "2+,3+",
        "HG00733#1#main:0-20": "2+,3+,4+,3+,5+",       # 'para' overlaps main's span, 'dup' has no unique node
    }
    vcf = tmp_path / "pw.vcf"
    pathwalk_call.main([str(out), str(vcf)])
    recs = [l.split("\t") for l in vcf.read_text().splitlines() if not l.startswith("#")]
    assert len(recs) == 1
    chrom, pos, _, ref, alt = recs[0][:5]
    assert chrom == "chr1" and len(alt) - len(ref) == 4 and 4 < int(pos) <= 4 + 20
    assert recs[0][9:] == ["1|0", "0|."]   # HG002, HG00733 (no hap 2 path)


def test_no_reference_over_locus_fails():
    try:
        extract_locus.extract(lambda: io.StringIO(GFA), "chr1", 5, 99, "/dev/null")
    except SystemExit as e:
        assert "covers" in str(e)
    else:
        raise AssertionError("expected SystemExit")


def test_genes_counts_truth_variants_per_gene(tmp_path):
    import gzip
    for k, positions in (("tp-base", [101, 150, 400]), ("fn", [120, 901])):
        d = tmp_path / "work" / "truvari_all_HG002_1"
        d.mkdir(parents=True, exist_ok=True)
        with gzip.open(d / f"{k}.vcf.gz", "wt") as fh:
            fh.write("#CHROM\tPOS\n" + "".join(f"chr1\t{p}\t.\tA\tC\n" for p in positions))
    (tmp_path / "genes.bed").write_text("chr1\t100\t200\tGENEA\nchr1\t300\t1000\tGENEB\n")
    (tmp_path / "sd.bed").write_text("chr1\t150\t200\nchr1\t5000\t6000\n")
    res = extract_locus.genes(str(tmp_path / "genes.bed"), str(tmp_path / "sd.bed"), str(tmp_path / "work"),
                              str(tmp_path / "g.json"))
    assert res["GENEA"] == {"region": ["chr1", 100, 200], "tp_base": 2, "fn": 1, "sd_share": 0.5}
    assert (res["GENEB"]["tp_base"], res["GENEB"]["fn"], res["GENEB"]["sd_share"]) == (1, 1, 0.0)


def test_site_allele_reads_one_haplotype_at_a_site(tmp_path):
    v = tmp_path / "c.vcf"
    v.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                 "chr5\t100\t.\tC\tT\t60\tPASS\t.\tGT\t1|0\n"
                 "chr5\t200\t.\tACGTA\tA\t60\tPASS\t.\tGT\t0|1\n"
                 "chr5\t300\t.\tACG\tTTTTT\t60\tPASS\t.\tGT\t1|1\n")
    f = extract_locus.site_allele
    assert [f(str(v), 100, "S1", 1), f(str(v), 100, "S1", 2)] == ["T", "ref"]
    assert [f(str(v), 202, "S1", 2), f(str(v), 200, "S1", 2)] == ["deleted (4 bp)", "ref"]
    assert f(str(v), 301, "S1", 1) == "complex (REF 3 bp, ALT 5 bp)"
    assert f(str(v), 100, "S9", 1) is None
