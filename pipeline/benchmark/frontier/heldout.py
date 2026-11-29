#!/usr/bin/env python3
"""Frontier held-out test (docs/FRONTIER_HELDOUT.md): PanGenie panels from one graph, scored on a sample not in it.

    heldout.py bubbles IN.vcf REF.fa OUT.vcf OUT.alleles.tsv [--gap 31] [--max-missing 0.2]
        Phased per-haplotype calls (vg deconstruct + vcfbub + vcfwave, or pathwalk_call.py; records may overlap)
        -> PanGenie panel: records whose spans overlap or lie closer than --gap bp (PanGenie's k-mer size) are
        merged into one bubble. Each haplotype's allele is GRCh38 over the bubble with its own calls applied;
        the distinct sequences become the ALT alleles, and the TSV keeps which original calls make each allele.
        A haplotype with '.' at any merged record is '.' in the bubble; bubbles with more than --max-missing of
        the haplotypes missing are dropped (as HPRC did before PanGenie). Every bubble starts with one GRCh38
        anchor base, so no allele is empty.
    heldout.py primitives GENOTYPED.vcf ALLELES.tsv OUT.vcf
        PanGenie's bubble genotypes -> one diploid record per original call (0/1 or 1/1; 0/0 and ./. dropped).
    heldout.py score CALLS.vcf ALLELES.tsv OUT.json --sample S --truth PREFIX --truth-sv PREFIX --ref chr22.fa
            --chrom chr22 --segdups segdups.bed --truvari truvari
        The two truth haplotypes (tier4/truth.sh) become one diploid truth inside both haplotypes' callable BEDs;
        truvari bench with tier3/score_vs_truth.py's settings gives precision/recall/F1 (SD vs other, all sizes
        and SV >= 50 bp) and genotype concordance (matched calls with the truth's zygosity, truvari GTMatch).
        The panel ceiling is the share of truth variants whose normalised allele is exactly one of the panel's.
    heldout.py summarize RES_DIR OUT.json [--set KEY VALUE ...]
    heldout.py toy OUTDIR
        A 3 kb reference, a two-bubble panel with and without a '.' allele, and 30x reads, to check the PanGenie
        image before the long jobs start.
"""
import argparse
import collections
import glob
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tier3"))


def read_vcf(path):
    """Yield (chrom, pos0, ref, alts, {sample: [allele or None per haplotype]}) and set read_vcf.samples."""
    op = gzip.open if path.endswith(".gz") else open
    samples = []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            gts = {}
            for s, x in zip(samples, f[9:]):
                al = re.split(r"[|/]", x.split(":")[0])
                gts[s] = [None if a == "." else int(a) for a in al]
            yield f[0], int(f[1]) - 1, f[3].upper(), f[4].upper().split(","), gts


def bubbles(vcf, ref_fa, out_vcf, out_tsv, gap=31, max_missing=0.2, skip=("GRCh38", "CHM13")):
    import pysam
    prims = []   # (start0, end0, ref, alt, carriers, missing): carriers/missing are sets of (sample, hap index)
    chrom, samples = None, None
    for c, p0, ref, alts, gts in read_vcf(vcf):
        chrom = c
        if samples is None:
            samples = [s for s in gts if s not in skip]
        missing = {(s, h) for s in samples for h in range(2) if h >= len(gts[s]) or gts[s][h] is None}
        for k, alt in enumerate(alts, 1):
            if alt == ref or set(alt) - set("ACGTN") or set(ref) - set("ACGTN"):
                continue
            carriers = {(s, h) for s in samples for h in range(min(2, len(gts[s]))) if gts[s][h] == k}
            if carriers:
                prims.append((p0, p0 + len(ref), ref, alt, carriers, missing))
    seq = pysam.FastaFile(ref_fa).fetch(chrom) if chrom else ""
    prims.sort(key=lambda x: (x[0], x[1]))
    clusters, cur, cur_end = [], [], -1
    for x in prims:
        if cur and x[0] < cur_end + max(gap, 1):
            cur.append(x); cur_end = max(cur_end, x[1])
        else:
            if cur:
                clusters.append(cur)
            cur, cur_end = [x], x[1]
    if cur:
        clusters.append(cur)
    haps = [(s, h) for s in samples or [] for h in range(2)]
    stats = collections.Counter(records=len(prims), clusters=len(clusters))
    with open(out_vcf, "w") as fv, open(out_tsv, "w") as ft:
        fv.write("##fileformat=VCFv4.2\n##source=heldout.py bubbles\n")
        fv.write(f"##contig=<ID={chrom},length={len(seq)}>\n")
        fv.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype from the haplotype paths">\n')
        fv.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + (samples or [])) + "\n")
        ft.write("pos\tallele\tcalls\n")
        for cl in clusters:
            s0 = max(0, cl[0][0] - 1)   # anchor base
            e0 = max(x[1] for x in cl)
            missing = set().union(*(x[5] for x in cl))
            if len(missing) > max_missing * len(haps):
                stats["dropped_missing"] += 1
                continue
            alleles, calls_of, gt = [], {}, {}
            for hp in haps:
                if hp in missing:
                    gt[hp] = "."; continue
                parts, used, at = [], [], s0
                for x in cl:
                    if hp in x[4]:
                        if x[0] < at:          # overlaps a call already applied to this haplotype
                            stats["conflicts_skipped"] += 1; continue
                        parts += [seq[at:x[0]], x[3]]; at = x[1]; used.append(x)
                a = "".join(parts) + seq[at:e0]
                if a == seq[s0:e0]:
                    gt[hp] = "0"; continue
                if a not in calls_of:
                    alleles.append(a); calls_of[a] = used
                gt[hp] = str(alleles.index(a) + 1)
            if not alleles:
                stats["no_alt"] += 1
                continue
            stats["bubbles"] += 1; stats["alleles"] += len(alleles)
            fv.write("\t".join([chrom, str(s0 + 1), f"b{s0 + 1}", seq[s0:e0], ",".join(alleles), "60", "PASS", ".", "GT"]
                               + [f"{gt[(s, 0)]}|{gt[(s, 1)]}" for s in samples]) + "\n")
            for a in alleles:
                ft.write(f"{s0 + 1}\t{a}\t" + ";".join(f"{x[0] + 1}:{x[2]}:{x[3]}" for x in calls_of[a]) + "\n")
    stats = dict(stats, haplotypes=len(haps), samples=samples or [])
    return stats


def load_alleles(path):
    out = collections.defaultdict(dict)
    with open(path) as fh:
        next(fh)
        for line in fh:
            pos, a, calls = line.rstrip("\n").split("\t")
            out[int(pos)][a] = [tuple(c.split(":")) for c in calls.split(";")] if calls else []
    return out


def write_diploid(out, chrom, recs, sample="SAMPLE"):
    """recs: {(pos1, ref, alt): GT string}"""
    with open(out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")
        for (p, r, a), g in sorted(recs.items(), key=lambda kv: (int(kv[0][0]), kv[0][1], kv[0][2])):
            fh.write(f"{chrom}\t{p}\t.\t{r}\t{a}\t60\tPASS\t.\tGT\t{g}\n")


def primitives(geno_vcf, alleles_tsv, out_vcf):
    table = load_alleles(alleles_tsv)
    recs, chrom, st = {}, "chr", collections.Counter()
    for c, p0, ref, alts, gts in read_vcf(geno_vcf):
        chrom = c
        (g,) = gts.values()
        st["bubbles"] += 1
        if None in g or len(g) != 2:
            st["no_call"] += 1; continue
        if g == [0, 0]:
            st["hom_ref"] += 1; continue
        n = collections.Counter()
        for k in g:
            if k:
                calls = table.get(p0 + 1, {}).get(alts[k - 1])
                if calls is None:   # PanGenie changed the bubble: counted, so the summary shows it
                    st["unmatched_alleles"] += 1; continue
                for call in calls:
                    n[call] += 1
        for call, m in n.items():
            recs[call] = "1/1" if m == 2 else "0/1"
    write_diploid(out_vcf, chrom, recs)
    st["records"] = len(recs)
    return dict(st)


def intersect_beds(a, b, out):
    def load(p):
        return sorted((l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(p) if l.strip())
    A, B, res = load(a), load(b), []
    for c, s, e in A:
        for c2, s2, e2 in B:
            if c2 == c and s2 < e and s < e2:
                res.append((c, max(s, s2), min(e, e2)))
    with open(out, "w") as fh:
        for c, s, e in sorted(res):
            fh.write(f"{c}\t{s}\t{e}\n")
    return out


def norm_set(vcf_gz):
    out = {}
    for c, p0, ref, alts, gts in read_vcf(vcf_gz):
        (g,) = gts.values()
        for a in alts:
            out[(p0, ref, a)] = g
    return out


def gt_concordance(outdir, SD):
    import score_vs_truth as svt
    c = {z: {"tp_comp": 0, "gt_match": 0} for z in ("sd", "other")}
    p = os.path.join(outdir, "tp-comp.vcf.gz")
    if not os.path.exists(p):
        return None
    for line in gzip.open(p, "rt"):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        z = "sd" if svt.in_bed(int(f[1]) - 1, SD) else "other"
        m = re.search(r"(?:^|;)GTMatch=(-?\d+)", f[7])
        if m is None:
            return None
        c[z]["tp_comp"] += 1; c[z]["gt_match"] += m.group(1) == "0"
    t = {k: c["sd"][k] + c["other"][k] for k in ("tp_comp", "gt_match")}
    res = {z: dict(v, concordance=round(v["gt_match"] / v["tp_comp"], 4) if v["tp_comp"] else None)
           for z, v in dict(c, total=t).items()}
    return res


def ceiling(truth, panel, bed, chrom, SD, sv):
    """Share of truth variants (start inside BED) whose normalised (pos, ref, alt) is in the panel."""
    import score_vs_truth as svt
    B = svt.load_bed(bed, chrom)
    c = {z: [0, 0] for z in ("sd", "other")}
    for (p0, r, a) in truth:
        if sv and abs(len(r) - len(a)) < 50:
            continue
        if not svt.in_bed(p0, B):
            continue
        z = "sd" if svt.in_bed(p0, SD) else "other"
        c[z][0] += 1; c[z][1] += (p0, r, a) in panel
    c["total"] = [c["sd"][0] + c["other"][0], c["sd"][1] + c["other"][1]]
    return {z: {"truth": n, "in_panel": k, "fraction": round(k / n, 4) if n else None} for z, (n, k) in c.items()}


def score(a):
    import score_vs_truth as svt
    SD = svt.load_bed(a.segdups, a.chrom)
    svt.SD = SD
    work = os.path.splitext(a.out_json)[0] + "_work"
    os.makedirs(work, exist_ok=True)
    s = a.sample
    hapsets = []
    for h in (1, 2):
        t = os.path.join(work, f"truth_h{h}.vcf")
        open(t, "w").write(open(f"{a.truth}_{s}_{h}.vcf").read())
        hapsets.append(norm_set(svt.norm(t, a.ref, a.chrom)))
    keys = set(hapsets[0]) | set(hapsets[1])
    truth = {(str(p0 + 1), r, al): "1|1" if k in hapsets[0] and k in hapsets[1] else "1|0" if k in hapsets[0] else "0|1"
             for k in keys for (p0, r, al) in [k]}
    tv = os.path.join(work, "truth_dip.vcf")
    write_diploid(tv, a.chrom, truth, s)
    base = svt.norm(tv, a.ref, a.chrom)
    beds = {"all": intersect_beds(f"{a.truth}_{s}_1.bed", f"{a.truth}_{s}_2.bed", os.path.join(work, "callable.bed")),
            "sv": intersect_beds(f"{a.truth_sv}_{s}_1.bed", f"{a.truth_sv}_{s}_2.bed", os.path.join(work, "callable_sv.bed"))}
    cv = os.path.join(work, "calls.vcf")
    open(cv, "w").write(open(a.calls).read())
    comp = svt.norm(cv, a.ref, a.chrom)
    res = {"sample": s, "calls": a.calls, "callable_bp": {m: sum(int(l.split()[2]) - int(l.split()[1]) for l in open(b))
                                                          for m, b in beds.items()}}
    for m in ("all", "sv"):
        od = os.path.join(work, f"truvari_{m}")
        os.system(f"rm -rf {od}")
        parts = svt.bench(a.truvari, base, comp, beds[m], od, m == "sv")
        res[m] = {z: svt.prf(parts["tp-base"][z], parts["fn"][z], parts["tp-comp"][z], parts["fp"][z]) for z in ("sd", "other")}
        res[m]["total"] = svt.prf(*(parts[k]["sd"] + parts[k]["other"] for k in ("tp-base", "fn", "tp-comp", "fp")))
        try:
            res[m]["genotype"] = gt_concordance(od, SD)
        except Exception as e:   # keep the F1 numbers if the GT annotation is not what we expect
            res[m]["genotype"] = {"error": repr(e)}
        sj = os.path.join(od, "summary.json")
        if os.path.exists(sj):
            res[m]["truvari_gt_concordance"] = json.load(open(sj)).get("gt_concordance")
    # panel ceiling: every allele of the panel, normalised the same way, against the normalised diploid truth
    pv = os.path.join(work, "panel.vcf")
    calls = {c for al in load_alleles(a.alleles).values() for cs in al.values() for c in cs}
    write_diploid(pv, a.chrom, {c: "0/1" for c in calls})
    panel = set(norm_set(svt.norm(pv, a.ref, a.chrom)))
    tset = set(norm_set(base))
    res["panel_ceiling"] = {m: ceiling(tset, panel, beds[m], a.chrom, SD, m == "sv") for m in ("all", "sv")}
    res["panel_alleles_normalised"] = len(panel)
    json.dump(res, open(a.out_json, "w"), indent=1)
    print(a.out_json, json.dumps({m: res[m]["total"]["f1"] for m in ("all", "sv")}))
    return res


def summarize(res_dir, out, extra=()):
    """panel_<P>.json (bubbles stats), reads_<S>.json, prim_<S>_<P>.json, score_<S>_<P>.json, pangenie.json, ..."""
    d = {"panels": {}, "reads": {}, "samples": {}}
    for p in sorted(glob.glob(os.path.join(res_dir, "**", "*.json"), recursive=True)):
        b = os.path.basename(p)[:-5]
        x = json.load(open(p))
        kind, _, rest = b.partition("_")
        if kind == "panel":
            d["panels"][rest] = x
        elif kind == "reads":
            d["reads"][rest] = x
        elif kind in ("prim", "score"):
            s, panel = rest.split("_", 1)
            d["samples"].setdefault(s, {}).setdefault(panel, {})["pangenie_records" if kind == "prim" else "score"] = x
        else:
            d[b] = x
    for k, v in extra:
        d[k] = v
    in_panel = set().union(*(set(v.get("samples", [])) for v in d["panels"].values())) if d["panels"] else set()
    for s, x in d["samples"].items():
        x["role"] = "in_graph_control" if s in in_panel else "held_out"
    json.dump(d, open(out, "w"), indent=1)
    print(out, {s: {p: v.get("score", {}).get("all", {}).get("total", {}).get("f1") for p, v in x.items() if p != "role"}
                for s, x in d["samples"].items()})
    return d


def toy(out):
    import random
    rnd = random.Random(1)
    ref = "".join(rnd.choice("ACGT") for _ in range(3000))
    alt = lambda b: "A" if b != "A" else "C"  # noqa: E731
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, "ref.fa"), "w").write(f">chrT\n{ref}\n")
    hap = ref[:999] + alt(ref[999]) + ref[1000:]    # the sample carries the first SNV on one haplotype
    for name, g in (("panel.vcf", ".|0"), ("panel_nomissing.vcf", "0|0")):
        with open(os.path.join(out, name), "w") as fh:
            fh.write(f"##fileformat=VCFv4.2\n##contig=<ID=chrT,length=3000>\n"
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
                     f"chrT\t1000\t.\t{ref[999]}\t{alt(ref[999])}\t.\tPASS\t.\tGT\t1|0\t{g}\n"
                     f"chrT\t2000\t.\t{ref[1999]}\t{alt(ref[1999])}\t.\tPASS\t.\tGT\t0|1\t0|0\n")
    with open(os.path.join(out, "reads.fq"), "w") as fh:
        for i in range(600):
            h = ref if i % 2 else hap
            p = rnd.randrange(0, len(h) - 150)
            fh.write(f"@r{i}\n{h[p:p + 150]}\n+\n{'I' * 150}\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("bubbles"); b.add_argument("vcf"); b.add_argument("ref"); b.add_argument("out_vcf"); b.add_argument("out_tsv")
    b.add_argument("--gap", type=int, default=31); b.add_argument("--max-missing", type=float, default=0.2)
    b.add_argument("--json")
    p = sub.add_parser("primitives"); p.add_argument("vcf"); p.add_argument("alleles"); p.add_argument("out"); p.add_argument("--json")
    s = sub.add_parser("score"); s.add_argument("calls"); s.add_argument("alleles"); s.add_argument("out_json")
    for k in ("--sample", "--truth", "--truth-sv", "--ref", "--chrom", "--segdups", "--truvari"):
        s.add_argument(k, required=True)
    m = sub.add_parser("summarize"); m.add_argument("res_dir"); m.add_argument("out")
    t = sub.add_parser("toy"); t.add_argument("out")
    m.add_argument("--set", nargs=2, action="append", default=[], metavar=("KEY", "VALUE"), help="extra top-level field")
    a = ap.parse_args(argv)
    if a.cmd == "bubbles":
        st = bubbles(a.vcf, a.ref, a.out_vcf, a.out_tsv, a.gap, a.max_missing)
    elif a.cmd == "primitives":
        st = primitives(a.vcf, a.alleles, a.out)
    elif a.cmd == "score":
        return score(a)
    elif a.cmd == "toy":
        return toy(a.out)
    else:
        return summarize(a.res_dir, a.out, [(k, int(v) if v.isdigit() else v) for k, v in a.set])
    print(json.dumps(st))
    if a.json:
        json.dump(st, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
