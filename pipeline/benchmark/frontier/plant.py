#!/usr/bin/env python3
"""Frontier validation: plant synthetic variants in known paralog copies, then score callers on them only.

The Tier 4 truth and path-walk both place haplotype sequence on GRCh38 by colinear alignment, so their
agreement may be circular (gate review must-fix 1). Here the truth is set by construction: each variant is
written into one haplotype at a chosen base, and its GRCh38 position is that base's projection BEFORE
planting, through the haplotype's own minimap2 asm5 alignment to the GRCh38 region (the alignment Tier 4
cuts its inputs with).

    plant.py plant IN.fa SEGDUPS.bed OUT.fa TRUTH.tsv [--n 500] [--seed 1]
        IN.fa: a Tier 4 monolithic input (GRCh38#0#CHROM:START-END first, then SAMPLE#HAP#... records)
    plant.py score TRUTH.tsv OUT.json NAME=VCF [NAME=VCF ...]
        VCFs on GRCh38 coordinates, a phased column per sample (vg deconstruct after vcfbub/vcfwave, pathwalk_call.py)

A site is accepted only where the planted base and 200 bp on each side (plus the deleted bases) match GRCh38
exactly through one forward primary alignment (so the projection is unambiguous), inside a GIAB segdup, and
where the same window aligns to at least one other GRCh38 copy (asm20, >= 95% identity): those copies are its
paralogs, and the matching base in each is where a call in the wrong copy would land. Sites whose window is
identical to a paralog (no paralog difference within 200 bp) are drawn first; the rest only if those run out.
Each haplotype's sites are >= 2 kb apart. Score per caller and per variant: right copy (a matching call at the
true position), wrong copy (none there, but one at a paralog's matching base), missed.
"""
import array
import bisect
import collections
import csv
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathwalk_call import COMP, normalise, revcomp  # noqa: E402

FLANK = 200
SPACING = 2000
TRIES = 400_000  # random draws per tier
MIX = (("SNV", 0.80), ("INDEL", 0.16), ("SV", 0.04))  # of --n; indels 1-10 bp, SVs 100-500 bp, half each insertion


def read_fasta(path):
    recs, name = [], None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].strip(); recs.append([name, []])
        else:
            recs[-1][1].append(line.strip().upper())
    return [(n, "".join(s)) for n, s in recs]


def projection(R, H, aligner):
    """hap offset -> GRCh38 offset on '=' bases of forward primary alignments (mapq >= 50), else -1."""
    proj = array.array("i", [-1]) * len(H)
    for h in aligner.map(H):
        if h.strand != 1 or not h.is_primary or h.mapq < 50:
            continue
        r, q = h.r_st, h.q_st
        for n, op in h.cigar:
            if op == 7:
                for i in range(n):
                    if proj[q + i] < 0:
                        proj[q + i] = r + i
            if op in (0, 7, 8, 2):
                r += n
            if op in (0, 7, 8, 1):
                q += n
    return proj


def exact(proj, H, R, a, b):
    """H[a:b] projects base for base onto R, colinear and identical."""
    if a < 0 or b > len(H) or proj[a] < 0:
        return False
    r0 = proj[a]
    return all(proj[a + i] == r0 + i for i in range(0, b - a)) and H[a:b] == R[r0:r0 + b - a]


def site_in_copy(hit, wpos, wlen):
    """GRCh38 offset of window offset wpos in a mappy hit, or None if it falls in a gap.
    On the reverse strand the CIGAR runs along the window's reverse complement."""
    w = wpos if hit.strand == 1 else wlen - 1 - wpos
    r, q = hit.r_st, hit.q_st if hit.strand == 1 else wlen - hit.q_en
    for n, op in hit.cigar:
        if op in (0, 7, 8):
            if q <= w < q + n:
                return r + w - q
            r += n; q += n
        elif op == 2:
            r += n
        elif op == 1:
            if q <= w < q + n:
                return None
            q += n
    return None


def paralogs(R, para, window, wpos, self_r):
    """Other GRCh38 copies of the window: [(offset of the window's site in that copy, strand, NM)]."""
    out = []
    for h in para.map(window):
        if h.r_st <= self_r < h.r_en:
            continue
        if h.blen < 0.9 * len(window) or h.mlen < 0.95 * h.blen:
            continue
        p = site_in_copy(h, wpos, len(window))
        if p is not None:
            out.append((p, h.strand, h.NM))
    return out


def plant(fa, segdups, out_fa, truth_tsv, n=500, seed=1):
    import mappy
    recs = read_fasta(fa)
    rname, R = recs[0]
    if not rname.startswith("GRCh38#"):
        raise SystemExit(f"FATAL: first record {rname} is not the GRCh38 region")
    chrom, rng = rname.split("#")[-1].split(":")
    off = int(rng.split("-")[0])
    sd = sorted((int(l.split()[1]) - off, int(l.split()[2]) - off) for l in open(segdups) if l.split()[0] == chrom)
    sds, sde = [s for s, _ in sd], [e for _, e in sd]
    in_sd = lambda r: (lambda i: i >= 0 and sds[i] <= r < sde[i])(bisect.bisect_right(sds, r) - 1)  # noqa: E731
    asm5 = mappy.Aligner(seq=R, preset="asm5", extra_flags=0x4000000)
    para = mappy.Aligner(seq=R, preset="asm20", best_n=20, extra_flags=0x4000000)
    rnd = random.Random(seed)
    haps = recs[1:]
    projs = [projection(R, H, asm5) for _, H in haps]
    remaining = []
    for kind, share in MIX:
        remaining += [kind] * round(n * share)
    rows, used = [], collections.defaultdict(list)
    for tier in ("diff_free_200bp", "nearest"):
        tries = 0
        while remaining and tries < TRIES:
            tries += 1
            i = rnd.randrange(len(remaining))
            kind = remaining[i]
            k = rnd.randrange(len(haps))
            name, H = haps[k]
            proj = projs[k]
            L = 1 if kind == "SNV" else rnd.randint(1, 10) if kind == "INDEL" else rnd.randint(100, 500)
            ins = kind != "SNV" and rnd.random() < 0.5
            dl = 0 if kind == "SNV" or ins else L
            p = rnd.randrange(FLANK + 1, len(H) - FLANK - L - 1)
            if any(abs(p - u) < SPACING for u in used[name]):
                continue
            a, b = p - FLANK, p + max(dl, 1) + FLANK
            if not exact(proj, H, R, a, b) or not in_sd(proj[p]):
                continue
            pl = paralogs(R, para, H[a:b], p - a, proj[p])
            if not pl or (tier == "diff_free_200bp" and min(x[2] for x in pl) > 0):
                continue
            q = proj[p]
            if kind == "SNV":
                alt = rnd.choice([c for c in "ACGT" if c != H[p]])
                tpos, tref, talt = q, R[q], alt
                newH = H[:p] + alt + H[p + 1:]
            elif ins:
                seq = "".join(rnd.choice("ACGT") for _ in range(L))
                tpos, tref, talt = normalise(R, q, "", seq)
                newH = H[:p] + seq + H[p:]
            else:
                tpos, tref, talt = normalise(R, q, R[q:q + L], "")
                newH = H[:p] + H[p + L:]
            haps[k] = (name, newH)
            d = len(newH) - len(H)  # keep the projection and the used offsets on the planted sequence
            if d:
                projs[k] = proj[:p] + (array.array("i", [-1]) * d if d > 0 else array.array("i")) + proj[p - min(d, 0):]
                used[name] = [u + d if u > p else u for u in used[name]]
            used[name].append(p)
            rows.append({"id": len(rows) + 1, "hap": "#".join(name.split("#")[:2]), "type": kind, "len": L,
                         "chrom": chrom, "pos": off + tpos + 1, "ref": tref, "alt": talt,
                         "tier": tier, "paralog_min_nm": min(x[2] for x in pl),
                         "paralogs": ";".join(f"{off + x[0] + 1}:{'+' if x[1] == 1 else '-'}:{x[2]}" for x in pl)})
            remaining.pop(i)
    with open(out_fa, "w") as fh:
        for nm, s in [recs[0]] + haps:
            fh.write(f">{nm}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
    with open(truth_tsv, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print(f"planted {len(rows)} of {n}: " + json.dumps(collections.Counter((r["type"], r["tier"]) for r in rows).most_common()),
          file=sys.stderr)
    return rows


def load_calls(vcf):
    """{(sample, hap): [(pos, ref, alt)]} of the alleles each haplotype carries."""
    out = collections.defaultdict(list)
    for line in open(vcf):
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            samples = f[9:]; continue
        alts = f[4].split(",")
        for s, g in zip(samples, f[9:]):
            for h, a in enumerate(g.split(":")[0].replace("/", "|").split("|"), 1):
                if a not in (".", "0") and alts[int(a) - 1] != "*":
                    out[(s, str(h))].append((int(f[1]), f[3], alts[int(a) - 1]))
    return out


def matches(calls, pos, ref, alt, strand=1):
    """A call equal to the variant at pos: SNV by base; indel by length change within a few bp; SV by size."""
    d = len(alt) - len(ref)
    if d == 0:
        base = alt[0] if strand == 1 else alt[0].translate(COMP)
        return any(len(r) == len(a) and p <= pos < p + len(r) and a[pos - p] == base for p, r, a in calls)
    if abs(d) < 50:
        tol = 10 + (abs(d) if strand == -1 else 0)  # the reverse copy left-aligns at the other end
        return any(len(a) - len(r) == d and abs(p - pos) <= tol for p, r, a in calls)
    return any((len(a) - len(r)) * d > 0 and min(abs(len(a) - len(r)), abs(d)) >= 0.7 * max(abs(len(a) - len(r)), abs(d))
               and abs(p - pos) <= 500 for p, r, a in calls)


def score(truth_tsv, out, vcfs):
    rows = list(csv.DictReader(open(truth_tsv), delimiter="\t"))
    res = {"planted": len(rows), "by_type": dict(collections.Counter(r["type"] for r in rows)),
           "by_tier": dict(collections.Counter(r["tier"] for r in rows)), "callers": {}}
    for name, vcf in vcfs.items():
        C = load_calls(vcf)
        tally = collections.defaultdict(lambda: {"right_copy": 0, "wrong_copy": 0, "missed": 0, "also_in_paralog": 0})
        for r in rows:
            calls = C.get(tuple(r["hap"].split("#")), [])
            pos = int(r["pos"])
            right = matches(calls, pos, r["ref"], r["alt"])
            wrong = False
            for x in filter(None, r["paralogs"].split(";")):
                pp, st, _ = x.split(":")
                wrong |= matches(calls, int(pp), r["ref"], r["alt"], 1 if st == "+" else -1)
            k = "right_copy" if right else "wrong_copy" if wrong else "missed"
            for key in ("all", r["type"], r["tier"]):
                tally[key][k] += 1
                tally[key]["also_in_paralog"] += right and wrong
        res["callers"][name] = dict(tally)
    json.dump(res, open(out, "w"), indent=1)
    for n, t in res["callers"].items():
        print(n, t["all"], file=sys.stderr)
    return res


def main(argv=None):
    a = sys.argv[1:] if argv is None else argv
    if a[:1] == ["plant"] and len(a) >= 5:
        kw = {"n": int(a[a.index("--n") + 1]) if "--n" in a else 500, "seed": int(a[a.index("--seed") + 1]) if "--seed" in a else 1}
        return plant(*a[1:5], **kw)
    if a[:1] == ["score"] and len(a) >= 4:
        return score(a[1], a[2], dict(x.split("=", 1) for x in a[3:]))
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
