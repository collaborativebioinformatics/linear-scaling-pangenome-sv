"""Frontier E2: subsetting an unindexed BGZF VCF over HTTP ranges, and no-call counting."""
import io
import json
import os
import random
import struct
import sys
import zlib

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import e2  # noqa: E402

SAMPLES = ["CHM13", "HG00673", "HG002", "HG00733", "HG01891"]


def bgzf(text, per_block=3):
    """BGZF bytes: `per_block` lines per block, then the empty EOF block."""
    def block(data):
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        cdata = c.compress(data) + c.flush()
        head = b"\x1f\x8b\x08\x04" + b"\0" * 4 + b"\0\xff" + struct.pack("<H", 6) + b"BC" + struct.pack("<HH", 2, 18 + len(cdata) + 8 - 1)
        return head + cdata + struct.pack("<II", zlib.crc32(data), len(data))
    lines = text.encode().splitlines(keepends=True)
    return b"".join(block(b"".join(lines[i:i + per_block])) for i in range(0, len(lines), per_block)) + block(b"")


def released_vcf():
    rnd = random.Random(1)
    head = ["##fileformat=VCFv4.2", '##INFO=<ID=LV,Number=1,Type=Integer,Description="Level">']
    head += [f"##contig=<ID=GRCh38#0#{c},length={n}>" for c, n in (("chr16", 90338345), ("chr17", 83257441), ("chr18", 80373285))]
    head.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + SAMPLES))
    recs, inside = [], []
    for chrom, positions in (("chr16", range(1_000_000, 90_000_000, 60_000)),
                             ("chr17", range(40_000_000, 50_000_000, 10_000)),
                             ("chr18", range(1_000_000, 2_000_000, 50_000))):
        for p in positions:
            pad = "%0640x" % rnd.getrandbits(2560)  # incompressible, so the file is large enough to bisect
            recs.append(f"GRCh38#0#{chrom}\t{p}\t.\tA\tC\t60\t.\tLV=0;X={pad}\tGT\t0|0\t0|1\t1|.\t.|0\t1|1")
            if chrom == "chr17" and 45_400_000 <= p <= 46_600_000:
                inside.append(p)
    return "\n".join(head + recs) + "\n", inside


def test_subset_bisects_to_the_locus(tmp_path, monkeypatch):
    text, inside = released_vcf()
    data = bgzf(text)
    assert len(data) > 1 << 19
    probes = []
    monkeypatch.setattr(e2, "_open", lambda url, off: probes.append(off) or io.BytesIO(data[off:]))
    out = tmp_path / "r17.vcf"
    info = e2.subset("http://x", "r17", str(out), size=len(data))
    lines = out.read_text().splitlines()
    body = [l.split("\t") for l in lines if not l.startswith("#")]
    assert [int(f[1]) for f in body] == inside and len(inside) == 121
    assert {f[0] for f in body} == {"chr17"}
    assert lines[-len(body) - 1].split("\t")[9:] == ["HG00673", "HG00733", "HG002"]
    assert body[0][9:] == ["0|1", ".|0", "1|."]                 # columns follow the sample order
    assert "##contig=<ID=chr17,length=83257441>" in lines and not any("GRCh38#0#" in l for l in lines)
    assert info["start_offset"] > 0 and len(probes) > 5          # it bisected rather than reading from the start


def test_nocalls_counts_top_level_sites(tmp_path):
    vcf = tmp_path / "r17.vcf"
    rows = [  # pos, info, HG00673, HG00733, HG002
        (45_500_100, "LV=0", "0|1", "0|0", ".|1"),          # in the SD
        (45_500_200, "LV=0;CONFLICT=HG002", "0|.", "0|0", ".|."),
        (45_500_300, "LV=1;PS=x", ".|.", ".|.", ".|."),     # nested: ignored
        (46_000_000, "LV=0", "0|0", ".|0", "0|0"),          # outside the SD
    ]
    head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG00673\tHG00733\tHG002\n"
    vcf.write_text(head + "".join(f"chr17\t{p}\t.\tA\tC\t60\t.\t{i}\tGT\t{a}\t{b}\t{c}\n" for p, i, a, b, c in rows))
    sd = tmp_path / "sd.bed"
    sd.write_text("chr17\t45500000\t45600000\nchr16\t1\t2\n")
    truth = tmp_path / "t"
    (tmp_path / "t_HG002_1.bed").write_text("chr17\t45550000\t45650000\n")
    r = e2.nocalls(str(vcf), str(sd), "r17", str(tmp_path / "o.json"), truth=str(truth))
    s = r["top_level_sites"]
    assert s["HG002#1"]["sd"] == {"sites": 2, "nocall": 2, "conflict": 1, "nocall_share": 1.0, "conflict_share": 0.5}
    assert s["HG002#2"]["sd"]["nocall"] == 1 and s["HG00673#2"]["sd"]["nocall"] == 1
    assert s["HG00733#1"]["other"] == {"sites": 1, "nocall": 1, "conflict": 0, "nocall_share": 1.0, "conflict_share": 0.0}
    assert r["sd_bp"] == 100_000
    assert r["truth_bed_bp"] == {"HG002#1": {"total": 100_000, "sd": 50_000}}
    assert json.load(open(tmp_path / "o.json")) == r


def test_revisits_over_a_locus_of_a_chromosome_gfa(tmp_path, monkeypatch):
    monkeypatch.setitem(e2.REGIONS, "t", ("chr22", 10, 40))
    gfa = ["H\tVN:Z:1.0"] + [f"S\t{i}\t{'ACGTACGTAC'}" for i in range(1, 7)] + [
        "P\tGRCh38#0#chr22\t1+,2+,3+,4+,5+,6+\t*",
        "W\tHG002\t1\tctg1\t0\t70\t>1>2>3<2>3>4>5",      # re-enters nodes 2 and 3 inside the locus
        "P\tHG00673#1#ctg2\t2+,3+,4+\t*",
        "P\tHG01891#1#ctg3\t2+,2+\t*",                   # not one of the three samples
        "L\t1\t+\t2\t+\t0M"]
    r = e2.revisits(io.StringIO("\n".join(gfa) + "\n"), "t", str(tmp_path / "rv.json"))
    assert r["GRCh38"] == {"path_bp": 30, "revisit_bp": 0, "share": 0.0}
    assert r["haplotypes"] == {"HG002#1": {"path_bp": 50, "revisit_bp": 20, "share": 0.4},
                               "HG00673#1": {"path_bp": 30, "revisit_bp": 0, "share": 0.0}}
