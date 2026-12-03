#!/usr/bin/env python3
"""Frontier realistic held-out test (docs/FRONTIER_REALISTIC.md): whole-genome reads, rtg vcfeval scoring and the
pre-registered kill criteria. The panels and PanGenie steps are heldout.py's; this adds what the pre-registration asks for.

    realistic.py samples [--only S1,S2]      JSON list of the held-out people (tier4/haps_realistic.tsv)
    realistic.py reads SAMPLE                "URL SUBSAMPLE" for the person's whole-genome read file
    realistic.py truth-samples               "SAMPLE:S3DIR ..." for tier4/truth.sh (TRUTH_SAMPLES); GIAB rows left out
    realistic.py partners SUPERDUPS.txt.gz CHROM START END OUT.bed
        UCSC genomicSuperDups partner intervals of CHROM:START-END on other chromosomes, merged (index fallback).
    realistic.py shard-regions HEADER.sam N K
        Whole contigs of the read file's @SQ lines (plus '*', the reads with no position) split into N shards of
        similar length, largest first; prints shard K's regions (1-based K), one batch per line: contigs of 10 Mb or
        more (and '*') alone, the small ones together. Every primary read is in one shard.
    realistic.py candidates CHR22.fa OUT.fa PANEL.bubbles.vcf ...
        The sequences whose 31-mers can recruit a read: chr22:18.5-21.6 Mb (the region with 100 kb flanks) and every
        panel allele with 30 bp of reference on each side.
    realistic.py kmer-filter CAND.fa ALL.tsv INSIDE.tsv OUT.fa OUT.json [--max-outside 10]
        ALL.tsv / INSIDE.tsv: jellyfish dump -c -t of the candidates' canonical 31-mers counted in GRCh38 and in the
        region + SD partners. A k-mer seen more than --max-outside times elsewhere (Alu, L1, ...) is dropped; OUT.fa
        holds the remaining runs of k-mers as sequences (the BBDuk reference).
    realistic.py reads-merge SAMPLE OUT.json SHARD.json ...
    realistic.py combine OUT.json RUN.json ... [--previous JSON]
        Per-person results of several frontier_realistic_*.json (later files win), analysed together.
    realistic.py toy OUTDIR                  heldout.py's toy plus ref_multi.fa: an extra chromosome copying the
                                             reference around the second toy bubble (is it flagged as non-unique?)
    realistic.py toy-check SINGLE.vcf MULTI.vcf OUT.json
    realistic.py vcfeval CALLS.vcf OUT.json --sample S --truth PREFIX --segdups BED --chrom chr22 --ref chr22.fa
            --sdf DIR [--rtg rtg]
        Diploid truth from the two haplotype truths, one vcfeval run (genotype-match mode, the default) inside both
        haplotypes' callable BEDs, and TP/FP/FN split SD vs other by position (GIAB v3.3 segdups).
    realistic.py summarize RES_DIR OUT.json [--previous JSON] [--set KEY VALUE ...]
        Per person and panel numbers, paired in-SD F1 gains, median, mean, bootstrap CI over people, HG002 gain,
        the transfer check against --previous (region-only run), and the kill-criteria verdict.
"""
import argparse
import csv
import glob
import gzip
import json
import os
import random
import re
import statistics
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
TABLE = os.path.join(HERE, "..", "tier4", "haps_realistic.tsv")
PANELS = ("deconstruct", "pathwalk")
K = 31                                    # PanGenie's k-mer size
FLANKED = ("chr22", 18_500_000, 21_600_000)   # 22q11.2 (chr22:18.6-21.5 Mb) with 100 kb flanks
UNPLACED_WEIGHT = 0.05                    # '*' (reads with no position) counted as 5% of the genome when sharding
BOOT_N, BOOT_SEED = 10_000, 20261130
# docs/FRONTIER_REALISTIC.md, "Kill criteria"
MEDIAN_MIN, HG002_MIN, TRANSFER_DROP = 0.01, 0.005, 0.05


def load_table(path=TABLE):
    return list(csv.DictReader((l for l in open(path) if not l.startswith("#")), delimiter="\t"))


# ---------------------------------------------------------------- intervals
def read_bed(path, chrom=None):
    out = []
    for line in open(path):
        f = line.split()
        if len(f) >= 3 and (chrom is None or f[0] == chrom):
            out.append((f[0], int(f[1]), int(f[2])))
    return merge(out)


def merge(iv):
    out = []
    for c, s, e in sorted(iv):
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1] = (c, out[-1][1], max(out[-1][2], e))
        elif e > s:
            out.append((c, s, e))
    return out


def intersect(a, b):
    out = []
    a, b = merge(a), merge(b)
    for c, s, e in a:
        for c2, s2, e2 in b:
            if c2 == c and s2 < e and s < e2:
                out.append((c, max(s, s2), min(e, e2)))
    return merge(out)


def subtract(a, b):
    out = []
    for c, s, e in merge(a):
        cur = s
        for c2, s2, e2 in merge(b):
            if c2 != c or e2 <= cur or s2 >= e:
                continue
            if s2 > cur:
                out.append((c, cur, s2))
            cur = max(cur, e2)
        if cur < e:
            out.append((c, cur, e))
    return out


def inside(chrom, pos0, iv):
    return any(c == chrom and s <= pos0 < e for c, s, e in iv)


def write_bed(iv, path):
    with open(path, "w") as fh:
        for c, s, e in iv:
            fh.write(f"{c}\t{s}\t{e}\n")
    return path


def partners(sd_txt, chrom, start, end, out):
    op = gzip.open if sd_txt.endswith(".gz") else open
    iv = []
    with op(sd_txt, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            # bin chrom chromStart chromEnd name score strand otherChrom otherStart otherEnd ...
            if f[1] == chrom and int(f[2]) < end and int(f[3]) > start and f[7] != chrom:
                iv.append((f[7], int(f[8]), int(f[9])))
    iv = merge(iv)
    write_bed(iv, out)
    return iv


# ---------------------------------------------------------------- sharded read recruitment
def shard_regions(header_lines, n):
    """[[region, ...] per shard]: whole contigs by length (LPT), '*' weighted UNPLACED_WEIGHT of the total."""
    sq = []
    for line in header_lines:
        if line.startswith("@SQ"):
            f = dict(x.split(":", 1) for x in line.rstrip("\n").split("\t")[1:] if ":" in x)
            sq.append((f["SN"], int(f["LN"])))
    total = sum(l for _, l in sq)
    items = sorted(sq + [("*", int(total * UNPLACED_WEIGHT))], key=lambda x: (-x[1], x[0]))
    shards, load = [[] for _ in range(n)], [0] * n
    for name, length in items:
        i = load.index(min(load))
        shards[i].append(name); load[i] += length
    return shards


def batches(regions, header_lines, big=10_000_000):
    """One samtools call per big contig (and '*'), one for all small contigs: each batch can be retried alone."""
    ln = {}
    for line in header_lines:
        if line.startswith("@SQ"):
            f = dict(x.split(":", 1) for x in line.rstrip("\n").split("\t")[1:] if ":" in x)
            ln[f["SN"]] = int(f["LN"])
    single = [[r] for r in regions if r == "*" or ln.get(r, 0) >= big]
    small = [r for r in regions if r != "*" and ln.get(r, 0) < big]
    return single + ([small] if small else [])


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def canon(k):
    r = revcomp(k)
    return k if k <= r else r


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip().upper())
    if name is not None:
        yield name, "".join(seq)


def candidates(chr22_fa, out, vcfs):
    chrom = dict(read_fasta(chr22_fa))[FLANKED[0]]
    n = 0
    with open(out, "w") as fh:
        fh.write(f">region\n{chrom[FLANKED[1]:FLANKED[2]]}\n")
        for v in vcfs:
            for line in open(v):
                if line.startswith("#"):
                    continue
                f = line.split("\t")
                s0 = int(f[1]) - 1; e0 = s0 + len(f[3])
                for alt in f[4].split(","):
                    n += 1
                    fh.write(f">a{n}\n{chrom[max(0, s0 - K + 1):s0]}{alt}{chrom[e0:e0 + K - 1]}\n")
    return n


def load_counts(path):
    out = {}
    for line in open(path):
        k, c = line.split()
        out[k] = int(c)
    return out


def kmer_filter(cand_fa, all_tsv, inside_tsv, out_fa, max_outside=10, elsewhere_fa=None):
    """Keep runs of candidate k-mers seen at most max_outside times in GRCh38 outside region + partners.
    elsewhere_fa (post hoc index arm): every candidate k-mer seen at least once outside, one record each."""
    total, inside = load_counts(all_tsv), load_counts(inside_tsv)
    if elsewhere_fa:
        with open(elsewhere_fa, "w") as fh:
            n = 0
            for k, c in total.items():
                if c - inside.get(k, 0) >= 1:
                    n += 1; fh.write(f">e{n}\n{k}\n")
    st = {"candidate_kmers": 0, "dropped_kmers": 0, "kept_segments": 0, "max_outside": max_outside}
    dropped = set()
    with open(out_fa, "w") as fh:
        for name, seq in read_fasta(cand_fa):
            run = None
            for i in range(len(seq) - K + 2):
                k = seq[i:i + K] if i <= len(seq) - K else None
                keep = False
                if k is not None and "N" not in k:
                    c = canon(k)
                    st["candidate_kmers"] += 1
                    keep = total.get(c, 0) - inside.get(c, 0) <= max_outside
                    if not keep:
                        st["dropped_kmers"] += 1; dropped.add(c)
                if keep and run is None:
                    run = i
                elif not keep and run is not None:
                    st["kept_segments"] += 1
                    fh.write(f">{name}_{run}\n{seq[run:i - 1 + K]}\n")
                    run = None
    st["distinct_dropped_kmers"] = len(dropped)
    if elsewhere_fa:
        st["kmers_seen_elsewhere"] = n
    return st


def bbduk_counts(log):
    """(reads in, reads matched) from BBDuk's stderr."""
    reads_in = matched = None
    for line in open(log):
        f = line.split()
        if line.startswith("Input:") and len(f) > 1:
            reads_in = int(f[1])
        elif line.startswith(("Contaminants:", "Total Removed:")) and len(f) > 1 and matched is None:
            matched = int(f[1])
    return reads_in, matched


def reads_merge(sample, out, shard_jsons):
    sh = sorted((json.load(open(p)) for p in shard_jsons), key=lambda x: x["shard"])
    tot = lambda k: sum(x[k] for x in sh) if all(x.get(k) is not None for x in sh) else None  # noqa: E731
    res = {"sample": sample, "mode": "sharded recruitment (BBDuk k=31, repeat-filtered k-mers)", "shards": len(sh),
           "reads_streamed": tot("reads_in"), "reads_recruited": tot("reads_kept"),
           "max_shard_seconds": max((x["seconds"] for x in sh), default=None), "per_shard": sh}
    json.dump(res, open(out, "w"), indent=1)
    return res


# ---------------------------------------------------------------- truth and vcfeval
def read_haploid(path):
    """{(pos1, REF): ALT} of a haploid truth VCF (tier3/truth_calls.py, tier4/giab_truth.py)."""
    out = {}
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        out.setdefault((int(f[1]), f[3].upper()), f[4].upper())
    return out


def diploid_records(h1, h2):
    """Phased diploid records from two haploid {(pos, REF): ALT} maps: 1|1, 1|0, 0|1 or 1|2 (two ALTs, same REF)."""
    recs = []
    for key in sorted(set(h1) | set(h2)):
        a, b = h1.get(key), h2.get(key)
        if a and b and a == b:
            recs.append((key[0], key[1], [a], "1|1"))
        elif a and b:
            recs.append((key[0], key[1], [a, b], "1|2"))
        elif a:
            recs.append((key[0], key[1], [a], "1|0"))
        else:
            recs.append((key[0], key[1], [b], "0|1"))
    return recs


def contig_header(ref_fa, chrom):
    for line in open(ref_fa + ".fai"):
        f = line.split("\t")
        if f[0] == chrom:
            return f"##contig=<ID={chrom},length={f[1]}>\n"
    return ""


def bgzip_vcf(header, body, out):
    """Write header + position-sorted body, then bgzip and tabix with pysam."""
    import pysam
    body = sorted(body, key=lambda l: (l.split("\t")[0], int(l.split("\t")[1])))
    with open(out, "w") as fh:
        fh.write("".join(header) + "".join(body))
    pysam.tabix_index(out, preset="vcf", force=True)
    return out + ".gz"


def truth_vcf(prefix, sample, chrom, ref_fa, out):
    recs = diploid_records(read_haploid(f"{prefix}_{sample}_1.vcf"), read_haploid(f"{prefix}_{sample}_2.vcf"))
    header = ["##fileformat=VCFv4.2\n", contig_header(ref_fa, chrom),
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
              f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"]
    body = [f"{chrom}\t{p}\t.\t{r}\t{','.join(a)}\t60\tPASS\t.\tGT\t{g}\n" for p, r, a, g in recs]
    return bgzip_vcf(header, body, out), len(recs)


def calls_vcf(calls, chrom, ref_fa, out):
    header, body = [], []
    for line in open(calls):
        if line.startswith("##contig"):
            continue
        if line.startswith("##fileformat"):
            header += [line, contig_header(ref_fa, chrom)]
        elif line.startswith("#"):
            header.append(line)
        else:
            body.append(line if line.endswith("\n") else line + "\n")
    return bgzip_vcf(header, body, out)


def prf(tp_base, fn, tp_call, fp):
    p = tp_call / (tp_call + fp) if tp_call + fp else None
    r = tp_base / (tp_base + fn) if tp_base + fn else None
    f = 2 * p * r / (p + r) if p and r else (0.0 if p is not None and r is not None else None)
    rd = lambda x: None if x is None else round(x, 4)  # noqa: E731
    return {"tp_base": tp_base, "fn": fn, "tp_call": tp_call, "fp": fp, "precision": rd(p), "recall": rd(r), "f1": rd(f)}


def parse_summary(text):
    """The 'None' (no score threshold) row of rtg vcfeval's summary.txt, else its last row."""
    rows = [l.split() for l in text.splitlines() if l.strip() and not l.startswith(("Threshold", "-"))]
    if not rows:
        return None
    row = next((r for r in rows if r[0] == "None"), rows[-1])
    num = lambda x: float(x) if re.match(r"^-?[\d.]+$", x) else None  # noqa: E731
    keys = ("tp_base", "tp_call", "fp", "fn", "precision", "recall", "f1")
    return {k: (int(num(v)) if i < 4 and num(v) is not None else num(v)) for i, (k, v) in enumerate(zip(keys, row[1:]))}


def stratify(outdir, chrom, sd):
    """Count vcfeval's split output VCFs SD vs other by record position."""
    n = {z: {"tp_base": 0, "fn": 0, "tp_call": 0, "fp": 0} for z in ("sd", "other")}
    for name, key in (("tp-baseline", "tp_base"), ("fn", "fn"), ("tp", "tp_call"), ("fp", "fp")):
        p = os.path.join(outdir, f"{name}.vcf.gz")
        if not os.path.exists(p):
            continue
        for line in gzip.open(p, "rt"):
            if line.startswith("#"):
                continue
            f = line.split("\t", 2)
            n["sd" if inside(f[0], int(f[1]) - 1, sd) else "other"][key] += 1
    res = {z: prf(v["tp_base"], v["fn"], v["tp_call"], v["fp"]) for z, v in n.items()}
    res["total"] = prf(*(n["sd"][k] + n["other"][k] for k in ("tp_base", "fn", "tp_call", "fp")))
    return res


def vcfeval(a):
    work = os.path.splitext(a.out_json)[0] + "_work"
    os.makedirs(work, exist_ok=True)
    callable_ = intersect(read_bed(f"{a.truth}_{a.sample}_1.bed", a.chrom), read_bed(f"{a.truth}_{a.sample}_2.bed", a.chrom))
    sd_all = read_bed(a.segdups, a.chrom)
    sd = intersect(callable_, sd_all)
    bed = write_bed(callable_, os.path.join(work, "callable.bed"))
    tv, ntruth = truth_vcf(a.truth, a.sample, a.chrom, a.ref, os.path.join(work, "truth.vcf"))
    cv = calls_vcf(a.calls, a.chrom, a.ref, os.path.join(work, "calls.vcf"))
    od = os.path.join(work, "vcfeval")
    subprocess.run(["rm", "-rf", od], check=True)
    cmd = [a.rtg, "vcfeval", "-b", tv, "-c", cv, "-t", a.sdf, "-e", bed, "-o", od, "--vcf-score-field", "QUAL", "-T", "4"]
    p = subprocess.run(cmd, capture_output=True, text=True)
    res = {"sample": a.sample, "calls": a.calls, "mode": "genotype match (rtg vcfeval default, no --squash-ploidy)",
           "command": " ".join(cmd), "truth_records": ntruth,
           "callable_bp": {"all": sum(e - s for _, s, e in callable_), "sd": sum(e - s for _, s, e in sd)}}
    if p.returncode != 0:
        res["error"] = (p.stdout + p.stderr)[-2000:]
    else:
        res["summary_all"] = parse_summary(open(os.path.join(od, "summary.txt")).read())
        res.update(stratify(od, a.chrom, sd))
    json.dump(res, open(a.out_json, "w"), indent=1)
    print(a.out_json, json.dumps({z: res.get(z, {}).get("f1") for z in ("sd", "other", "total")}), res.get("error", ""))
    return res


# ---------------------------------------------------------------- toy: does PanGenie-index see other chromosomes?
def toy(out):
    import heldout
    heldout.toy(out)
    ref = open(os.path.join(out, "ref.fa")).read().split("\n")[1]
    rnd = random.Random(2)
    filler = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    # chrU carries GRCh38-like sequence 1700-2300 of chrT (the reference allele of the bubble at 2000), not the ALT
    open(os.path.join(out, "ref_multi.fa"), "w").write(f">chrT\n{ref}\n>chrU\n{filler(1000)}{ref[1700:2300]}{filler(1000)}\n")


def info_field(info, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", info)
    return m.group(1) if m else None


def toy_check(single, multi, out):
    def load(p):
        return {int(l.split("\t")[1]): l.rstrip("\n").split("\t")[7] for l in open(p) if not l.startswith("#")}
    s, m = load(single), load(multi)
    rows = {pos: {"single_UK": info_field(s.get(pos, ""), "UK"), "multi_UK": info_field(m.get(pos, ""), "UK")}
            for pos in sorted(set(s) | set(m))}
    uk = lambda x: int(x) if x and x.isdigit() else None  # noqa: E731
    copied, control = rows.get(2000, {}), rows.get(1000, {})
    flagged = None
    if uk(copied.get("single_UK")) is not None and uk(copied.get("multi_UK")) is not None:
        flagged = uk(copied["multi_UK"]) < uk(copied["single_UK"])
    res = {"bubbles": rows, "copied_bubble_kmers_flagged_nonunique": flagged,
           "control_bubble_unchanged": control.get("single_UK") == control.get("multi_UK")}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res))
    return res


# ---------------------------------------------------------------- statistics and verdict
def bootstrap_ci(x, n=BOOT_N, seed=BOOT_SEED, level=0.95):
    """Percentile bootstrap CI of the mean, resampling people with replacement."""
    if not x:
        return None
    rnd, k = random.Random(seed), len(x)
    means = sorted(sum(x[rnd.randrange(k)] for _ in range(k)) / k for _ in range(n))
    lo = means[int(n * (1 - level) / 2)]
    hi = means[int(n * (1 + level) / 2) - 1]
    return [round(lo, 5), round(hi, 5)]


def verdict(gains, hg002_gain):
    """The three pre-registered kill criteria; any one met drops the claim."""
    if not gains:
        return {"claim": "not evaluable (no paired people)"}
    med, ci = statistics.median(gains), bootstrap_ci(gains)
    c1 = {"rule": f"median paired in-SD gain < {MEDIAN_MIN}", "value": round(med, 5), "killed": med < MEDIAN_MIN}
    c2 = {"rule": "95% bootstrap CI of the mean gain includes 0", "value": ci, "killed": ci[0] <= 0 <= ci[1]}
    c3 = {"rule": f"HG002 gain vs GIAB Q100 v5.0q <= {HG002_MIN}", "value": hg002_gain,
          "killed": None if hg002_gain is None else hg002_gain <= HG002_MIN}
    crit = {"1_median": c1, "2_bootstrap_ci": c2, "3_hg002": c3}
    if any(c["killed"] for c in crit.values()):
        claim = "dropped"
    elif c3["killed"] is None:
        claim = "not confirmed (HG002 missing)"
    else:
        claim = "survives"
    return dict(crit, claim=claim)


def transfer_check(now, previous):
    """In-SD recall (truvari, the metric of the region-only runs) now vs the region-only run, per person and panel."""
    out = {}
    for s, x in now.items():
        prev = previous.get("samples", {}).get(s)
        if not prev:
            continue
        for p in PANELS:
            r_now = x.get(p, {}).get("score", {}).get("all", {}).get("sd", {}).get("recall")
            r_prev = prev.get(p, {}).get("score", {}).get("all", {}).get("sd", {}).get("recall")
            if r_now is None or r_prev is None:
                continue
            out.setdefault(s, {})[p] = {"region_only": r_prev, "whole_genome": r_now, "drop": round(r_prev - r_now, 4),
                                        "fails": r_prev - r_now > TRANSFER_DROP}
    fails = any(v["fails"] for d in out.values() for v in d.values())
    return {"rule": f"either panel's in-SD recall more than {TRANSFER_DROP} below its region-only value",
            "previous_run": previous.get("run"), "people": out,
            "label_region_only_numbers": fails if out else None}


def load_results(res_dir):
    d = {"panels": {}, "reads": {}, "index": {}, "samples": {}}
    for p in sorted(glob.glob(os.path.join(res_dir, "**", "*.json"), recursive=True)):
        if "_work" in p:
            continue
        b = os.path.basename(p)[:-5]
        x = json.load(open(p))
        kind, _, rest = b.partition("_")
        if kind in ("panel", "reads", "index"):
            d[{"panel": "panels"}.get(kind, kind)][rest] = x
        elif kind in ("prim", "score", "vcfeval"):
            s, panel = rest.split("_", 1)
            key = {"prim": "pangenie_records"}.get(kind, kind)
            d["samples"].setdefault(s, {}).setdefault(panel, {})[key] = x
        else:
            d[b] = x
    return d


POST_HOC = "-posthoc"   # panel suffix of the post hoc index arm (every panel k-mer seen elsewhere in GRCh38 flagged)


def analyse(d, previous=None, suffix=""):
    table = {r["sample"]: r for r in load_table()}
    rows, gains = {}, {}
    for s, x in sorted(d["samples"].items()):
        f = {p: x.get(p + suffix, {}).get("vcfeval", {}).get("sd", {}) for p in PANELS}
        rows[s] = {p: {k: f[p].get(k) for k in ("f1", "recall", "precision", "tp_base", "fn", "tp_call", "fp")} for p in PANELS}
        if all(f[p].get("f1") is not None for p in PANELS):
            gains[s] = round(f["pathwalk"]["f1"] - f["deconstruct"]["f1"], 5)
    people = [s for s in gains if s in table]
    g = [gains[s] for s in people]
    no_hg2 = [gains[s] for s in people if s != "HG002"]
    hg2 = gains.get("HG002")
    out = {"in_sd_vcfeval": rows, "paired_in_sd_f1_gain": gains,
           "people": people, "n": len(g),
           "median_gain": round(statistics.median(g), 5) if g else None,
           "mean_gain": round(statistics.mean(g), 5) if g else None,
           "bootstrap_ci95_mean": bootstrap_ci(g), "bootstrap": {"resamples": BOOT_N, "seed": BOOT_SEED},
           "people_with_gain_above_0": sum(x > 0 for x in g),
           "hg002_gain": hg2,
           "verdict": verdict(g, hg2),
           "sensitivity_without_hg002": {"n": len(no_hg2), "median_gain": round(statistics.median(no_hg2), 5) if no_hg2 else None,
                                         "mean_gain": round(statistics.mean(no_hg2), 5) if no_hg2 else None,
                                         "bootstrap_ci95_mean": bootstrap_ci(no_hg2)},
           "missing": sorted(set(table) - set(gains))}
    if previous and not suffix:
        out["transfer_check"] = transfer_check(d["samples"], previous)
    if not suffix and any(p.endswith(POST_HOC) for x in d["samples"].values() for p in x):
        ph = analyse(d, None, POST_HOC)
        ph["verdict"] = dict(ph["verdict"], claim="post hoc arm: not a verdict; the pre-registered verdict is analysis.verdict")
        out["post_hoc_index_elsewhere"] = dict(ph, label="POST HOC: PanGenie index also flags every panel k-mer seen anywhere "
                                               "else in GRCh38 (extra contig of those k-mers); chosen after the smoke run")
    return out


def combine(out, inputs, previous=None):
    """Merge per-person results of several runs (later runs win for a person) and redo the analysis."""
    d = {"panels": {}, "reads": {}, "index": {}, "samples": {}, "runs": []}
    for p in inputs:
        x = json.load(open(p))
        d["runs"].append({"file": os.path.basename(p), "run": x.get("run"), "people": sorted(x.get("samples", {}))})
        for k in ("panels", "reads", "index", "samples"):
            d[k].update(x.get(k, {}))
        for k in ("kmers", "toy_multichrom", "pggb", "graph", "pangenie_image", "panels_from_run", "read_handling"):
            if k in x:
                d[k] = x[k]
    d["analysis"] = analyse(d, json.load(open(previous)) if previous else None)
    json.dump(d, open(out, "w"), indent=1)
    return d


def summarize(res_dir, out, previous=None, extra=()):
    d = load_results(res_dir)
    for k, v in extra:
        d[k] = v
    d["analysis"] = analyse(d, json.load(open(previous)) if previous else None)
    json.dump(d, open(out, "w"), indent=1)
    a = d["analysis"]
    print(out, json.dumps({k: a[k] for k in ("paired_in_sd_f1_gain", "median_gain", "mean_gain", "bootstrap_ci95_mean", "hg002_gain")}))
    print(json.dumps(a["verdict"], indent=1))
    return d


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("samples"); s.add_argument("--only", default="")
    r = sub.add_parser("reads"); r.add_argument("sample")
    sub.add_parser("truth-samples")
    p = sub.add_parser("partners")
    for k in ("sd_txt", "chrom", "start", "end", "out"):
        p.add_argument(k)
    sr = sub.add_parser("shard-regions"); sr.add_argument("header"); sr.add_argument("n", type=int); sr.add_argument("k", type=int)
    c = sub.add_parser("candidates"); c.add_argument("chr22"); c.add_argument("out"); c.add_argument("vcfs", nargs="+")
    kf = sub.add_parser("kmer-filter")
    for k in ("cand", "all_tsv", "inside_tsv", "out_fa", "out_json"):
        kf.add_argument(k)
    kf.add_argument("--max-outside", type=int, default=10); kf.add_argument("--elsewhere")
    cb = sub.add_parser("combine"); cb.add_argument("out"); cb.add_argument("inputs", nargs="+"); cb.add_argument("--previous")
    rm = sub.add_parser("reads-merge"); rm.add_argument("sample"); rm.add_argument("out"); rm.add_argument("shards", nargs="+")
    bc = sub.add_parser("shard-json")
    for k in ("sample", "shard", "regions", "bbduk_log", "kept_fq", "seconds", "out"):
        bc.add_argument(k)
    t = sub.add_parser("toy"); t.add_argument("out")
    tc = sub.add_parser("toy-check"); tc.add_argument("single"); tc.add_argument("multi"); tc.add_argument("out")
    v = sub.add_parser("vcfeval"); v.add_argument("calls"); v.add_argument("out_json")
    for k in ("--sample", "--truth", "--segdups", "--chrom", "--ref", "--sdf"):
        v.add_argument(k, required=True)
    v.add_argument("--rtg", default="rtg")
    m = sub.add_parser("summarize"); m.add_argument("res_dir"); m.add_argument("out"); m.add_argument("--previous")
    m.add_argument("--set", nargs=2, action="append", default=[], metavar=("KEY", "VALUE"))
    a = ap.parse_args(argv)
    rows = load_table() if a.cmd in ("samples", "reads", "truth-samples") else []
    if a.cmd == "samples":
        only = [x for x in a.only.replace(" ", "").split(",") if x]
        print(json.dumps([r["sample"] for r in rows if not only or r["sample"] in only]))
    elif a.cmd == "reads":
        (row,) = [r for r in rows if r["sample"] == a.sample]
        print(row["reads_url"], row["subsample"] or "-")
    elif a.cmd == "truth-samples":
        print(" ".join(f"{r['sample']}:{r['truth']}" for r in rows if r["truth"] != "GIAB"))
    elif a.cmd == "partners":
        iv = partners(a.sd_txt, a.chrom, int(a.start), int(a.end), a.out)
        print(f"{len(iv)} partner intervals, {sum(e - s for _, s, e in iv)} bp")
    elif a.cmd == "shard-regions":
        hdr = open(a.header).readlines()
        for b in batches(shard_regions(hdr, a.n)[a.k - 1], hdr):
            print(" ".join(b))
    elif a.cmd == "candidates":
        print(f"{candidates(a.chr22, a.out, a.vcfs)} panel alleles")
    elif a.cmd == "kmer-filter":
        st = kmer_filter(a.cand, a.all_tsv, a.inside_tsv, a.out_fa, a.max_outside, a.elsewhere)
        json.dump(st, open(a.out_json, "w"), indent=1); print(json.dumps(st))
    elif a.cmd == "combine":
        a_ = combine(a.out, a.inputs, a.previous)["analysis"]
        print(json.dumps({k: a_.get(k) for k in ("paired_in_sd_f1_gain", "median_gain", "mean_gain", "bootstrap_ci95_mean", "hg002_gain")}))
        print(json.dumps(a_["verdict"], indent=1))
    elif a.cmd == "reads-merge":
        print(json.dumps({k: v for k, v in reads_merge(a.sample, a.out, a.shards).items() if k != "per_shard"}))
    elif a.cmd == "shard-json":
        reads_in, _ = bbduk_counts(a.bbduk_log)
        kept = sum(1 for _ in gzip.open(a.kept_fq, "rt")) // 4
        res = {"sample": a.sample, "shard": int(a.shard), "regions": len(a.regions.split()), "reads_in": reads_in,
               "reads_kept": kept, "seconds": int(a.seconds)}
        json.dump(res, open(a.out, "w"), indent=1); print(json.dumps(res))
    elif a.cmd == "toy":
        toy(a.out)
    elif a.cmd == "toy-check":
        toy_check(a.single, a.multi, a.out)
    elif a.cmd == "vcfeval":
        vcfeval(a)
    else:
        summarize(a.res_dir, a.out, a.previous, [(k, int(v) if v.isdigit() else v) for k, v in a.set])


if __name__ == "__main__":
    main()
