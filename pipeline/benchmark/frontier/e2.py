#!/usr/bin/env python3
"""Frontier E2: HPRC release 2 PGGB variant calls in clinically important segmental-duplication loci.

    e2.py subset URL LOCUS OUT.vcf          the locus out of a released whole-genome VCF (BGZF over HTTPS),
                                            HG00673, HG00733, HG002 only, CHROM renamed GRCh38#0#chrN -> chrN
    e2.py nocalls VCF SEGDUPS LOCUS OUT.json [--truth PREFIX]
                                            per haplotype, at top-level sites (LV=0) inside and outside SDs:
                                            share with no call ('.') and share flagged CONFLICT; with --truth,
                                            the bp of each haplotype's truth BED inside and outside SDs
    e2.py revisits LOCUS OUT.json < GFA     path revisit shares over the locus of a released chromosome GFA
    e2.py summarize RESULTS_DIR OUT.json    RESULTS_DIR/<build>/<locus>/ -> one JSON

The VCF has no index, so `subset` bisects over byte offsets: from any offset it finds the next BGZF block,
reads the first whole record and compares (contig order in the header, POS) with the locus start; then it
streams from the last offset before the locus to the first record past its end. Loci are in tier4/sets.py.
"""
import array
import bisect
import collections
import json
import os
import re
import struct
import sys
import urllib.request
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tier4"))
from sets import REGIONS  # noqa: E402

SAMPLES = ("HG00673", "HG00733", "HG002")
BGZF = b"\x1f\x8b\x08\x04"


def _open(url, off):
    req = urllib.request.Request(url, headers={"Range": f"bytes={off}-"} if off else {})
    return urllib.request.urlopen(req, timeout=300)


def blocks(read, first):
    """Decompressed BGZF blocks from a byte stream; `first` = True if the stream starts on a block."""
    buf = b""
    if not first:   # find the first real block header: magic, the 'BC' subfield, and a block that inflates
        buf = read(1 << 17)
        i = 0
        while True:
            i = buf.find(BGZF, i)
            if i < 0 or i > 1 << 16:
                raise ValueError("no BGZF block in 64 kb")
            if buf[i + 12:i + 16] == b"BC\x02\x00":
                n = struct.unpack("<H", buf[i + 16:i + 18])[0] + 1
                try:
                    zlib.decompress(buf[i + 18:i + n - 8], -15)
                    break
                except zlib.error:
                    pass
            i += 1
        buf = buf[i:]
    while True:
        while len(buf) < 18 or len(buf) < struct.unpack("<H", buf[16:18])[0] + 1:
            more = read(1 << 16)
            if not more:
                return
            buf += more
        n = struct.unpack("<H", buf[16:18])[0] + 1
        data = zlib.decompress(buf[18:n - 8], -15)
        buf = buf[n:]
        if not data:   # the empty end-of-file block
            return
        yield data


def lines(read, first):
    """Text lines; when the stream does not start at the file start, the first (partial) line is dropped."""
    rest, skip = b"", not first
    for data in blocks(read, first):
        parts = (rest + data).split(b"\n")
        rest = parts.pop()
        for p in parts:
            if skip:
                skip = False
                continue
            yield p.decode()
    if rest and not skip:
        yield rest.decode()


def header(url):
    r = _open(url, 0)
    out = []
    for line in lines(r.read, True):
        out.append(line)
        if line.startswith("#CHROM"):
            r.close()
            return out
    raise ValueError("no #CHROM line")


def first_key(url, off, order):
    """(contig rank, POS) of the first whole record after byte `off`; None at end of file."""
    r = _open(url, off)
    try:
        for line in lines(r.read, off == 0):
            if not line.startswith("#"):
                c, p = line.split("\t", 2)[:2]
                return order[c], int(p)
    finally:
        r.close()
    return None


def locus_offset(url, size, order, target, probe=first_key):
    """Largest offset (to within 64 kb) whose first record sorts before `target`."""
    lo, hi = 0, size
    while hi - lo > 1 << 16:
        mid = (lo + hi) // 2
        k = probe(url, mid, order)
        if k is not None and k < target:
            lo = mid
        else:
            hi = mid
    return lo


def subset(url, locus, out, size=None):
    chrom, start, end = REGIONS[locus]
    head = header(url)
    contigs = [h.split("ID=")[1].split(",")[0] for h in head if h.startswith("##contig")]
    order = {c: i for i, c in enumerate(contigs)}
    full = next(c for c in contigs if c.split("#")[-1] == chrom)
    length = next(h for h in head if f"ID={full}," in h).split("length=")[1].rstrip(">")
    cols = head[-1].split("\t")
    idx = [cols.index(s) for s in SAMPLES]
    if size is None:
        size = int(urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=120).headers["Content-Length"])
    off = locus_offset(url, size, order, (order[full], start))
    n, first_pos, last_pos = 0, None, None
    with open(out, "w") as fh:
        for h in head[:-1]:
            if not h.startswith("##contig"):
                fh.write(h + "\n")
            elif h.startswith(f"##contig=<ID={full},"):
                fh.write(f"##contig=<ID={chrom},length={length}>\n")
        fh.write("\t".join(cols[:9] + [cols[i] for i in idx]) + "\n")
        r = _open(url, off)
        for line in lines(r.read, off == 0):
            if line.startswith("#"):
                continue
            f = line.split("\t")
            k = (order[f[0]], int(f[1]))
            if first_pos is None:
                first_pos = k
                if k >= (order[full], start) and off:   # the bisection must land before the locus
                    raise ValueError(f"first record {k} is not before the locus start")
            if k < (order[full], start):
                continue
            if f[0] != full or k[1] > end:
                break
            fh.write("\t".join([chrom] + f[1:9] + [f[i] for i in idx]) + "\n")
            n += 1
            last_pos = k[1]
        r.close()
    if not n:
        raise ValueError(f"no records in {chrom}:{start}-{end}")
    info = {"url": url, "locus": locus, "region": [chrom, start, end], "records": n, "last_pos": last_pos,
            "start_offset": off, "file_bytes": size}
    print(json.dumps(info))
    return info


def load_bed(path, chrom):
    iv = sorted((int(x[1]), int(x[2])) for x in (l.split() for l in open(path)) if x and x[0] == chrom)
    return [s for s, _ in iv], [e for _, e in iv]


def in_bed(pos0, bed):
    i = bisect.bisect_right(bed[0], pos0) - 1
    return i >= 0 and pos0 < bed[1][i]


def overlap_bp(path, bed):
    """bp of the intervals in `path` that fall inside `bed` (both sorted and non-overlapping), and in total."""
    tot = sd = 0
    for x in (l.split() for l in open(path)):
        s, e = int(x[1]), int(x[2])
        tot += e - s
        for a, b in zip(*bed):
            sd += max(0, min(b, e) - max(a, s))
    return tot, sd


def nocalls(vcf, segdups, locus, out, truth=None):
    chrom, start, end = REGIONS[locus]
    sd = load_bed(segdups, chrom)
    zones = ("sd", "other")
    haps = [f"{s}#{h}" for s in SAMPLES for h in (1, 2)]
    c = {h: {z: {"sites": 0, "nocall": 0, "conflict": 0} for z in zones} for h in haps}
    for line in open(vcf):
        if line.startswith("#"):
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in f[7].split(";"))
        if info.get("LV", "0") != "0":
            continue
        z = "sd" if in_bed(int(f[1]) - 1, sd) else "other"
        conflict = set(info.get("CONFLICT", "").split(","))
        for s in SAMPLES:
            gt = f[cols.index(s)].split(":")[0].replace("/", "|").split("|")
            for h in (1, 2):
                d = c[f"{s}#{h}"][z]
                d["sites"] += 1
                d["nocall"] += len(gt) < h or gt[h - 1] == "."
                d["conflict"] += s in conflict
    for h in haps:
        for z in zones:
            d = c[h][z]
            for k in ("nocall", "conflict"):
                d[f"{k}_share"] = round(d[k] / d["sites"], 4) if d["sites"] else None
    res = {"locus": locus, "region": [chrom, start, end],
           "sd_bp": sum(max(0, min(b, end) - max(a, start)) for a, b in zip(*sd)), "top_level_sites": c}
    if truth:
        res["truth_bed_bp"] = {}
        for h in haps:
            s, hp = h.split("#")
            p = f"{truth}_{s}_{hp}.bed"
            if os.path.exists(p):
                tot, insd = overlap_bp(p, sd)
                res["truth_bed_bp"][h] = {"total": tot, "sd": insd}
    json.dump(res, open(out, "w"), indent=1)
    return res


def gfa_paths(stream, keep):
    """Segment lengths and the steps (node ids) of the P/W paths whose name starts with one of `keep`."""
    seglen, paths = array.array("I"), {}
    for line in stream:
        t = line[:1]
        if t == "S":
            _, sid, seq = line.split("\t", 3)[:3]
            i = int(sid)
            if i >= len(seglen):
                seglen.extend([0] * (i + 1 - len(seglen)))
            seglen[i] = len(seq.rstrip("\n"))
        elif t == "P":
            name, steps = line.split("\t", 3)[1:3]
            if name.startswith(keep):
                paths[name] = array.array("I", (int(s[:-1]) for s in steps.split(",")))
        elif t == "W":
            f = line.rstrip("\n").split("\t")
            name = f"{f[1]}#{f[2]}#{f[3]}"
            if name.startswith(keep):
                paths[f"{name}:{f[4]}-{f[5]}"] = array.array("I", map(int, re.split("[<>]", f[6])[1:]))
    return seglen, paths


def revisit(steps, seglen):
    seen, tot, rep = set(), 0, 0
    for n in steps:
        tot += seglen[n]
        if n in seen:
            rep += seglen[n]
        seen.add(n)
    return tot, rep


def revisits(stream, locus, out):
    """Tier 3 path_revisits.py over one locus of a whole-chromosome GFA: the GRCh38 path cut to the locus,
    and each sample haplotype's contigs cut from their first to their last step on a node that the GRCh38
    path visits once, inside the locus."""
    chrom, start, end = REGIONS[locus]
    ref = f"GRCh38#0#{chrom}"
    seglen, paths = gfa_paths(stream, (ref,) + tuple(f"{s}#" for s in SAMPLES))
    g = next(v for k, v in paths.items() if k.startswith(ref))
    pos, lo, hi = 0, None, None
    for i, n in enumerate(g):
        if lo is None and pos + seglen[n] > start:
            lo = i
        pos += seglen[n]
        if pos >= end:
            hi = i + 1
            break
    once = collections.Counter(g)
    anchors = {n for n in g[lo:hi] if once[n] == 1}
    tot, rep = revisit(g[lo:hi], seglen)
    res = {"locus": locus, "GRCh38": {"path_bp": tot, "revisit_bp": rep, "share": round(rep / tot, 4)}, "contigs": {}}
    per_hap = collections.defaultdict(lambda: [0, 0])
    for name, steps in paths.items():
        if name.startswith(ref):
            continue
        hit = [i for i, n in enumerate(steps) if n in anchors]
        if not hit:
            continue
        tot, rep = revisit(steps[hit[0]:hit[-1] + 1], seglen)
        res["contigs"][name] = {"path_bp": tot, "revisit_bp": rep}
        h = "#".join(name.split("#")[:2])
        per_hap[h][0] += tot
        per_hap[h][1] += rep
    res["haplotypes"] = {h: {"path_bp": t, "revisit_bp": r, "share": round(r / t, 4) if t else None}
                         for h, (t, r) in sorted(per_hap.items())}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({"GRCh38": res["GRCh38"], **res["haplotypes"]}))
    return res


def summarize(results, out):
    from summarize import truth   # tier4/summarize.py
    run = {"loci": {k: REGIONS[k] for k in sorted(REGIONS) if k != "arm"}, "builds": {}}
    for b in sorted(os.listdir(results)):
        for loc in sorted(os.listdir(os.path.join(results, b))):
            d = os.path.join(results, b, loc)
            j = lambda n: json.load(open(os.path.join(d, n))) if os.path.exists(os.path.join(d, n)) else None  # noqa: E731
            sw = truth(os.path.join(d, "truth_a10k_hg002swap.json"))
            run["builds"].setdefault(b, {})[loc] = {
                "subset": j("subset.json"), "nocalls": j("nocalls.json"),
                **{m: truth(os.path.join(d, f"truth_{m}.json")) for m in ("released", "a10k", "a100k")},
                "hg002_swapped_a10k": sw and sw["per_hap"], "revisits": j("revisits.json")}
    json.dump(run, open(out, "w"), indent=1)
    for b, locs in run["builds"].items():
        for loc, v in locs.items():
            f = lambda m, k, z="total": v[m][k][z]["f1"] if v[m] else None  # noqa: E731
            print(b, loc, {m: (f(m, "all"), f(m, "all", "sd"), f(m, "sv")) for m in ("released", "a10k", "a100k")})


def main():
    cmd, *a = sys.argv[1:]
    if cmd == "subset":
        info = subset(a[0], a[1], a[2])
        json.dump(info, open(os.path.join(os.path.dirname(os.path.abspath(a[2])), "subset.json"), "w"), indent=1)
    elif cmd == "nocalls":
        t = a[a.index("--truth") + 1] if "--truth" in a else None
        nocalls(*a[:4], truth=t)
    elif cmd == "revisits":
        revisits(sys.stdin, *a)
    elif cmd == "summarize":
        summarize(*a)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
