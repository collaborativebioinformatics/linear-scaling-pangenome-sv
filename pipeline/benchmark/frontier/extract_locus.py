#!/usr/bin/env python3
"""Frontier E1b: cut one locus out of a released whole-chromosome GFA, for pathwalk_call.py.

    extract_locus.py LOCUS SOURCE OUT.gfa [--ref CHROM.fa]
        SOURCE: a GFA file, or an https URL of a .gfa.zst (streamed with curl | zstd -dc, twice)
    extract_locus.py genes GENES.bed SEGDUPS.bed WORK OUT.json   truth variants matched / missed per gene, from the
        truvari_all_* directories score_vs_truth.py leaves in WORK (all haplotypes summed)
    extract_locus.py c840 LOCUS.gfa TRUTH_PREFIX OUT.json NAME=VCF [NAME=VCF ...]   SMN1/SMN2 c.840C>T per haplotype
    extract_locus.py summarize RESULTS_DIR E2_JSON OUT.json

Two streaming passes; memory holds segment lengths and the steps of the GRCh38 path and of the
HG00673, HG00733 and HG002 paths, never the whole graph.
  pass 1  segment lengths and those paths' steps. The GRCh38 subpath covering the locus (sets.py REGIONS)
          is cut at node boundaries. For each haplotype contig, the steps on nodes of that subpath are
          grouped into runs (a new run after GAP bp of the contig with no such step); the run with the
          most such bp is the contig's stretch, from its first to its last step on a locus node. A
          haplotype split across contigs keeps one stretch per contig, best first, while a stretch's GRCh38
          span (from its steps on nodes GRCh38 visits once) overlaps the ones already kept by under half;
          that also drops contigs that only carry a paralogous copy.
  pass 2  the sequences of the nodes these stretches use and the links between them.
Output paths: GRCh38#0#CHROM:START-END (START = 0-based GRCh38 offset of the first base, as Tier 4 names
its reference so pathwalk_call.py reads the offset from it) and SAMPLE#HAP#CONTIG:FROM-TO (bp along the
contig). With --ref the GRCh38 subpath is checked against the reference FASTA (pysam) at that offset.
"""
import array
import collections
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tier4"))
from sets import REGIONS  # noqa: E402

SAMPLES = ("HG00673", "HG00733", "HG002")
GAP = 200_000      # bp of a contig without a locus node that ends a run
MIN_BP = 10_000    # a stretch needs this many bp on locus nodes
RANGE = re.compile(r"^(.*):(\d+)-(\d+)$")


def parse_path(line):
    """(name, offset of the first base, steps as signed node ids) of a P or W line."""
    f = line.rstrip("\n").split("\t")
    if f[0] == "P":
        m = RANGE.match(f[1])
        steps = array.array("q", ((-1 if s[-1] == "-" else 1) * int(s[:-1]) for s in f[2].split(",")))
        return (m.group(1), int(m.group(2))) if m else (f[1], 0), steps
    steps = re.findall(r"([<>])(\d+)", f[6])
    return (f"{f[1]}#{f[2]}#{f[3]}", int(f[4])), array.array("q", (int(n) if d == ">" else -int(n) for d, n in steps))


def scan(lines, chrom):
    """Pass 1: segment lengths and the steps of the reference and sample paths."""
    ref, keep = f"GRCh38#0#{chrom}", tuple(f"{s}#" for s in SAMPLES)
    seglen, refs, haps = array.array("I"), [], []
    for line in lines:
        t = line[:1]
        if t == "S":
            _, sid, seq = line.split("\t", 3)[:3]
            i = int(sid)
            if i >= len(seglen):
                seglen.extend([0] * (i + 1 - len(seglen)))
            seglen[i] = len(seq.rstrip("\n"))
        elif t in "PW":
            name = line[2:line.index("\t", 2)] if t == "P" else "#".join(line.split("\t", 4)[1:4])
            if name == ref or name.startswith(ref + ":"):
                refs.append(parse_path(line))
            elif name.startswith(keep):
                haps.append(parse_path(line))
    return seglen, refs, haps


def plan(seglen, refs, haps, chrom, start, end):
    """The GRCh38 subpath over [start, end) and each haplotype's stretches."""
    for (name, off), g in refs:
        pos, lo, hi = off, None, None
        for i, n in enumerate(g):
            L = seglen[abs(n)]
            if lo is None and pos + L > start:
                lo, roff = i, pos
            pos += L
            if pos >= end:
                hi = i + 1
                break
        if lo is not None and hi is not None and roff <= start:
            break
    else:
        raise SystemExit(f"FATAL: no GRCh38#0#{chrom} path covers {start}-{end}: {[r[0] for r in refs]}")
    sub = g[lo:hi]
    rlen = sum(seglen[abs(n)] for n in sub)
    visits = collections.Counter(abs(n) for n in g)
    rpos, p = {}, roff   # GRCh38 offset of the nodes visited once
    for n in sub:
        if visits[abs(n)] == 1:
            rpos[abs(n)] = p
        p += seglen[abs(n)]
    nodes = {abs(n) for n in sub}
    paths = {f"GRCh38#0#{chrom}:{roff}-{roff + rlen}": sub}
    cands = collections.defaultdict(list)   # SAMPLE#HAP -> [(locus bp, ref lo, ref hi, name, steps)]
    for (name, off), steps in haps:
        runs, cur, last, o = [], None, None, 0
        for i, n in enumerate(steps):
            L = seglen[abs(n)]
            if abs(n) in nodes:
                if cur is None or o - last > GAP:
                    cur = [i, i, 0, o, o]   # first step, last step, locus bp, first bp, end bp
                    runs.append(cur)
                cur[1], last = i, o + L
                cur[2] += L
                cur[4] = o + L
            o += L
        if not runs:
            continue
        a, b, bp, f0, f1 = max(runs, key=lambda r: r[2])
        rp = [rpos[abs(n)] for n in steps[a:b + 1] if abs(n) in rpos]
        if bp >= MIN_BP and rp:
            hap = "#".join(name.split("#")[:2])
            r1 = max(p + seglen[n] for p, n in zip(rp, (abs(n) for n in steps[a:b + 1] if abs(n) in rpos)))
            cands[hap].append((bp, min(rp), r1, f"{name}:{off + f0}-{off + f1}", steps[a:b + 1]))
    stretches = {}
    for hap, cs in sorted(cands.items()):
        kept = []
        for bp, r0, r1, name, st in sorted(cs, key=lambda c: -c[0]):
            ov = sum(max(0, min(r1, k1) - max(r0, k0)) for k0, k1 in kept)
            if ov < 0.5 * (r1 - r0):
                kept.append((r0, r1))
                paths[name] = st
                stretches[name] = {"locus_bp": bp, "grch38_span": [r0, r1], "steps": len(st)}
    return paths, {"region": [chrom, start, end], "grch38_offset": roff, "grch38_bp": rlen, "stretches": stretches,
                   "haplotypes": sorted({"#".join(k.split("#")[:2]) for k in stretches})}


def write(lines, paths, out):
    """Pass 2: the used segments and the links between them, then the paths."""
    used = set()
    for st in paths.values():
        used.update(abs(n) for n in st)
    seqs, nseg, nlink = {}, 0, 0
    with open(out, "w") as fh:
        fh.write("H\tVN:Z:1.0\n")
        for line in lines:
            t = line[:1]
            if t == "S":
                f = line.split("\t", 3)
                if int(f[1]) in used:
                    seq = f[2].rstrip("\n")
                    fh.write(f"S\t{f[1]}\t{seq}\n")
                    seqs[int(f[1])] = seq
                    nseg += 1
            elif t == "L":
                f = line.split("\t", 5)
                if int(f[1]) in used and int(f[3]) in used:
                    fh.write("\t".join(f[:5]) + "\t0M\n")
                    nlink += 1
        for name, st in paths.items():
            fh.write(f"P\t{name}\t{','.join(f'{n}+' if n > 0 else f'{-n}-' for n in st)}\t*\n")
    if nseg != len(used):
        raise SystemExit(f"FATAL: {len(used) - nseg} segments missing from the second pass")
    return seqs, {"segments": nseg, "links": nlink}


def spell(steps, seqs):
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return "".join(seqs[n] if n > 0 else seqs[-n].translate(comp)[::-1] for n in steps)


def check_ref(fasta, chrom, off, seq):
    import pysam
    ref = pysam.FastaFile(fasta).fetch(chrom, off, off + len(seq)).upper()
    s = seq.upper()
    same = sum(a == b or "N" in (a, b) for a, b in zip(ref, s))
    return round(same / max(1, len(s)), 6) if len(ref) == len(s) else 0.0


def extract(open_lines, chrom, start, end, out, fasta=None):
    seglen, refs, haps = scan(open_lines(), chrom)
    paths, info = plan(seglen, refs, haps, chrom, start, end)
    del seglen, refs, haps
    seqs, info["gfa"] = write(open_lines(), paths, out)
    if fasta:
        ref = next(k for k in paths if k.startswith("GRCh38#"))
        info["grch38_identity_to_fasta"] = check_ref(fasta, chrom, info["grch38_offset"], spell(paths[ref], seqs))
        if info["grch38_identity_to_fasta"] < 0.99:
            raise SystemExit(f"FATAL: GRCh38 subpath does not match {fasta} at {info['grch38_offset']}: {info}")
    return info


def stream(source):
    """Lines of SOURCE; a URL is fetched and decompressed each time it is read."""
    if not source.startswith("http"):
        with open(source) as fh:
            yield from fh
        return
    p = subprocess.Popen(["bash", "-o", "pipefail", "-c", f"curl -sS -f '{source}' | zstd -dc"],
                         stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    yield from p.stdout
    if p.wait():
        raise SystemExit(f"FATAL: reading {source} failed ({p.returncode})")


def genes(bed, segdups, work, out):
    import glob
    import gzip
    from e2 import load_bed
    rows = [l.split()[:4] for l in open(bed) if l.strip()]
    res = {}
    for chrom, a, b, name in rows:
        a, b = int(a), int(b)
        sd = load_bed(segdups, chrom)
        res[name] = {"region": [chrom, a, b], "tp_base": 0, "fn": 0,
                     "sd_share": round(sum(max(0, min(e, b) - max(s, a)) for s, e in zip(*sd)) / (b - a), 3)}
    for k in ("tp-base", "fn"):
        for vcf in glob.glob(os.path.join(work, "truvari_all_*", f"{k}.vcf.gz")):
            for line in gzip.open(vcf, "rt"):
                if line.startswith("#"):
                    continue
                c, p = line.split("\t", 2)[:2]
                for name, g in res.items():
                    if g["region"][0] == c and g["region"][1] <= int(p) - 1 < g["region"][2]:
                        g[k.replace("-", "_")] += 1
    json.dump(res, open(out, "w"), indent=1)
    return res


# SMN1/SMN2 c.840C>T, the paralog-distinguishing base in exon 7 (exon 7 +6: C in SMN1, T in SMN2). GRCh38 positions
# (1-based) found by the exon 7 sequence GGTTT[C/T]AGACAAAATCAAAAAGAAGG, each inside its Ensembl 112 gene.
C840 = {"SMN1": ("chr5", 70_951_946, "C"), "SMN2": ("chr5", 70_076_526, "T")}
EXON7 = "GGTTT{}AGACAAAATCAAAAAGAAGG"


def site_allele(vcf, site, sample, hap):
    """What one haplotype carries at a 1-based site in a VCF: ref (no record covers it), a base, deleted, or complex."""
    for line in open(vcf):
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            if sample not in f:
                return None
            idx = f.index(sample); continue
        pos, ref = int(f[1]), f[3]
        if not pos <= site < pos + len(ref):
            continue
        gt = f[idx].split(":")[0].replace("/", "|").split("|")
        a = gt[hap - 1] if len(gt) >= hap else "."
        if a in ("0", "."):
            continue
        alt = f[4].split(",")[int(a) - 1]
        if len(alt) == len(ref):
            return alt[site - pos]
        if len(alt) == 1 and alt[0] == ref[0]:
            if site == pos:
                continue  # the deletion's anchor base is kept
            return f"deleted ({len(ref) - 1} bp)"
        return f"complex (REF {len(ref)} bp, ALT {len(alt)} bp)"
    return "ref"


def c840(gfa, truth, out, vcfs):
    """Per haplotype: exon 7 copies of each type in its locus sequence, and the base each call set gives at both sites."""
    sys.path.insert(0, os.path.join(HERE, "..", "..", ".."))
    from pipeline.merge.gfa import GfaGraph
    from pipeline.merge.merge_graphs import walks_as_paths
    from pathwalk_call import revcomp, spell as pspell
    g = walks_as_paths(GfaGraph.parse_file(gfa))
    seqs = {k: v.sequence.upper() for k, v in g.segments.items()}
    res = {}
    for name in g.paths:
        if name.startswith("GRCh38#"):
            continue
        s, h = name.split("#")[:2]
        H = pspell(g.path_steps(name), seqs)[0]
        r = {"path": name, "assembly_exon7_copies": {t: H.count(EXON7.format(b)) + revcomp(H).count(EXON7.format(b))
                                                     for t, b in (("SMN1_type_C", "C"), ("SMN2_type_T", "T"))}}
        for gene, (chrom, pos, ref) in C840.items():
            site = {"grch38": f"{chrom}:{pos}", "ref": ref}
            tb = f"{truth}_{s}_{h}"
            if os.path.exists(tb + ".vcf"):
                callable_ = any(l.split()[0] == chrom and int(l.split()[1]) < pos <= int(l.split()[2]) for l in open(tb + ".bed"))
                site["truth"] = site_allele(tb + ".vcf", pos, s, 1) if callable_ else "not callable"
            for k, v in vcfs.items():
                site[k] = site_allele(v, pos, s, int(h))
            r[gene] = site
        res[f"{s}#{h}"] = r
    json.dump(res, open(out, "w"), indent=1)
    return res


def summarize(results, e2_json, out):
    """RESULTS_DIR/<locus>/{extract.json,truth_pathwalk*.json} with E2's released p98-k311 numbers alongside."""
    from summarize import truth   # tier4/summarize.py
    e2 = json.load(open(e2_json))["builds"]["p98-k311"]
    run = {"build": "p98-k311", "loci": {}}
    for loc in sorted(os.listdir(results)):
        d = os.path.join(results, loc)
        ex = os.path.join(d, "extract.json")
        run["loci"][loc] = {"region": REGIONS[loc], "extract": json.load(open(ex)) if os.path.exists(ex) else None,
                            **{m: truth(os.path.join(d, f"truth_{m}.json")) for m in ("pathwalk", "pathwalk_refill")},
                            "released_vcf_a10k_rescored": truth(os.path.join(d, "truth_released_a10k.json")),
                            "genes": {m: json.load(open(os.path.join(d, f"genes_{m}.json")))
                                      for m in ("pathwalk", "pathwalk_refill", "released_a10k")
                                      if os.path.exists(os.path.join(d, f"genes_{m}.json"))},
                            "c840": json.load(open(os.path.join(d, "c840.json"))) if os.path.exists(os.path.join(d, "c840.json")) else None,
                            **{f"released_vcf_{m}": e2.get(loc, {}).get(m) for m in ("released", "a10k", "a100k")}}
    json.dump(run, open(out, "w"), indent=1)
    for loc, v in run["loci"].items():
        f = lambda m: v[m] and (v[m]["all"]["total"]["f1"], v[m]["all"]["sd"]["f1"], v[m]["sv"]["total"]["f1"])  # noqa: E731
        print(loc, {m: f(m) for m in ("released_vcf_a10k", "released_vcf_released", "pathwalk", "pathwalk_refill")})


def main():
    a = sys.argv[1:]
    if a[:1] == ["summarize"]:
        return summarize(*a[1:4])
    if a[:1] == ["genes"]:
        return genes(*a[1:5])
    if a[:1] == ["c840"]:
        return c840(*a[1:4], dict(x.split("=", 1) for x in a[4:]))
    if len(a) not in (3, 5):
        sys.exit(__doc__)
    locus, source, out = a[:3]
    fasta = a[a.index("--ref") + 1] if "--ref" in a else None
    info = extract(lambda: stream(source), *REGIONS[locus], out, fasta)
    info.update(locus=locus, source=source)
    json.dump(info, open(os.path.join(os.path.dirname(os.path.abspath(out)), "extract.json"), "w"), indent=1)
    print(json.dumps(info))


if __name__ == "__main__":
    main()
