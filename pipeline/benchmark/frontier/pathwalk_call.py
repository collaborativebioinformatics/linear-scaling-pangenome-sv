#!/usr/bin/env python3
"""Frontier E1: call variants by walking each haplotype's own path against GRCh38 (no snarls).

Where PGGB collapses paralogous copies, the GRCh38 path loops back through nodes it already used and
`vg deconstruct` reads a bubble off the reference walk, so a haplotype's variant can land in the wrong
copy. Here each haplotype path H is compared with the reference path R directly:
  1. anchors are the node occurrences H and R share (a node R visits k times gives k candidates);
  2. the heaviest colinear chain of same-orientation anchors in (H offset, R offset) is kept, node
     length as weight and a cost on each change of diagonal, so each traversal of a looped node takes
     the reference copy that fits the order of the haplotype;
  3. between consecutive chained anchors the H and R intervals are compared: equal gives nothing,
     otherwise they are trimmed, aligned (affine Needleman-Wunsch when small, minimap2 through mappy
     when large) and written as left-aligned SNVs, indels and sequence-resolved SVs (no symbolic ALT).
Writes one VCF on GRCh38 coordinates (the offset comes from the R path name, e.g.
GRCh38#0#chr17:45400000-46600000) with a phased genotype per sample from its SAMPLE#HAP#... paths.

    pathwalk_call.py GRAPH.gfa OUT.vcf [--ref-prefix GRCh38] [--refill-ends]

Shortcuts: inversions and other opposite-strand stretches give no anchors; between two anchors an
inversion that mappy aligns on the reverse strand is called as the variants inside it (as the winnowmap
truth does), with no record for the inversion itself, and a smaller one (under NW_CELLS) or one mappy
cannot align comes out as a replacement record; nested variation is flattened to the haplotype's sequence (no LV levels); a whole path stored on
the other strand is flipped first.
"""
import argparse
import bisect
import collections
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
from pipeline.merge.gfa import GfaGraph  # noqa: E402
from pipeline.merge.merge_graphs import walks_as_paths  # noqa: E402

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
NW_CELLS = 40_000  # larger intervals go to mappy
LOOKBACK = 50


def revcomp(s):
    return s.translate(COMP)[::-1]


def spell(steps, seqs):
    """Path sequence and the offset of each step."""
    parts, offs, o = [], [], 0
    for n, d in steps:
        x = seqs[n] if d == "+" else revcomp(seqs[n])
        offs.append(o); parts.append(x); o += len(x)
    return "".join(parts), offs


def gap_cost(d):
    # minimap2's chaining gap cost with node bp as anchor weight
    return 0.0 if d == 0 else 0.01 * d + 0.5 * math.log2(d + 1)


def chain(hsteps, hoffs, rocc, seqlen, rlen):
    """Heaviest colinear chain of anchors (h, r, length): H and R both strictly increasing, no overlap.

    Prefix maximum over R end (Fenwick tree) finds the best predecessor anywhere; the last LOOKBACK
    anchors are also scored with the exact diagonal cost, as minimap2 does.
    """
    size = rlen + 2
    fval, fidx = [-math.inf] * size, [-1] * size
    A, S, P = [], [], []  # anchors, scores, predecessors
    recent = collections.deque(maxlen=LOOKBACK)
    for (n, d), h in zip(hsteps, hoffs):
        new = []
        for r in rocc.get((n, d), ()):
            L = seqlen[n]
            diag = r - h
            best, prev = float(L), -1
            i, k = -1, r + 1  # Fenwick prefix max over R end <= r (1-based index r + 1)
            v = -math.inf
            while k > 0:
                if fval[k] > v:
                    v, i = fval[k], fidx[k]
                k -= k & -k
            cands = ([i] if i >= 0 else []) + [j for j in recent if A[j][1] + A[j][2] <= r]
            for j in cands:
                s = S[j] + L - gap_cost(abs(diag - (A[j][1] - A[j][0])))
                if s > best:
                    best, prev = s, j
            A.append((h, r, L)); S.append(best); P.append(prev); new.append(len(A) - 1)
        for j in new:  # every later step starts at or after this one's end
            k = A[j][1] + A[j][2] + 1
            while k < size:
                if S[j] > fval[k]:
                    fval[k], fidx[k] = S[j], j
                k += k & -k
            recent.append(j)
    if not A:
        return []
    j = max(range(len(A)), key=S.__getitem__)
    out = []
    while j >= 0:
        out.append(A[j]); j = P[j]
    return out[::-1]


def normalise(R, pos, ref, alt):
    """vt-style: trim the right end, extend left with reference bases, then trim the left end."""
    while True:
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
        elif not ref or not alt:
            if pos == 0:
                return None  # shortcut: no left base at the very start of the reference path
            pos -= 1; ref, alt = R[pos] + ref, R[pos] + alt
        else:
            break
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def event(R, r0, rseg, hseg):
    """R[r0:r0 + len(rseg)] replaced by hseg, as (0-based pos, REF, ALT)."""
    if len(rseg) == 1 and len(hseg) == 1:
        return [(r0, rseg, hseg)]
    v = normalise(R, r0, rseg, hseg)
    return [v] if v else []


def nw(a, b, mis=3, go=5, ge=1):
    """Global affine alignment (Gotoh); returns [(op, i, j, n)] runs with op in 'M' 'D' 'I'."""
    INF = math.inf
    n, m = len(a), len(b)
    M = [[INF] * (m + 1) for _ in range(n + 1)]
    D = [[INF] * (m + 1) for _ in range(n + 1)]  # gap in b (deletion from a = reference)
    I = [[INF] * (m + 1) for _ in range(n + 1)]  # gap in a (insertion)
    M[0][0] = 0
    for i in range(1, n + 1):
        D[i][0] = go + ge * i
    for j in range(1, m + 1):
        I[0][j] = go + ge * j
    for i in range(1, n + 1):
        ai, Mi, Mp, Di, Dp, Ii, Ip = a[i - 1], M[i], M[i - 1], D[i], D[i - 1], I[i], I[i - 1]
        for j in range(1, m + 1):
            Mi[j] = min(Mp[j - 1], Dp[j - 1], Ip[j - 1]) + (0 if ai == b[j - 1] else mis)
            Di[j] = min(Mp[j] + go + ge, Dp[j] + ge, Ip[j] + go + ge)
            Ii[j] = min(Mi[j - 1] + go + ge, Ii[j - 1] + ge, Di[j - 1] + go + ge)
    ops, i, j = [], n, m
    state = min((M[n][m], "M"), (D[n][m], "D"), (I[n][m], "I"))[1]
    while i > 0 or j > 0:
        if state == "M":
            sc = M[i][j] - (0 if a[i - 1] == b[j - 1] else mis)
            ops.append("M"); i, j = i - 1, j - 1
            state = "M" if M[i][j] == sc else "D" if D[i][j] == sc else "I"
        elif state == "D":
            sc = D[i][j]
            ops.append("D"); i -= 1
            state = "D" if i > 0 and D[i][j] + ge == sc else "M" if M[i][j] + go + ge == sc else "I"
        else:
            sc = I[i][j]
            ops.append("I"); j -= 1
            state = "I" if j > 0 and I[i][j] + ge == sc else "M" if M[i][j] + go + ge == sc else "D"
    return ops[::-1]


def ops_events(R, r0, rs, hs, ops):
    out, i, j, k = [], 0, 0, 0
    while k < len(ops):
        op = ops[k]
        run = 1
        while k + run < len(ops) and ops[k + run] == op:
            run += 1
        if op == "M":
            out += [(r0 + i + t, rs[i + t], hs[j + t]) for t in range(run) if rs[i + t] != hs[j + t]]
            i += run; j += run
        elif op == "D":
            out += event(R, r0 + i, rs[i:i + run], ""); i += run
        else:
            out += event(R, r0 + i, "", hs[j:j + run]); j += run
        k += run
    return out


def diff(R, r0, rs, hs, depth=0):
    """Variants turning R[r0:r0 + len(rs)] into hs."""
    p = 0
    while p < min(len(rs), len(hs)) and rs[p] == hs[p]:
        p += 1
    rs, hs, r0 = rs[p:], hs[p:], r0 + p
    s = 0
    while s < min(len(rs), len(hs)) and rs[-1 - s] == hs[-1 - s]:
        s += 1
    rs, hs = rs[:len(rs) - s], hs[:len(hs) - s]
    if not rs and not hs:
        return []
    if not rs or not hs:
        return event(R, r0, rs, hs)
    if len(rs) * len(hs) <= NW_CELLS:
        return ops_events(R, r0, rs, hs, nw(rs, hs))
    if depth < 4:
        import mappy
        al = mappy.Aligner(seq=rs, preset="asm20", extra_flags=0x4000000)  # MM_F_EQX
        hits = list(al.map(hs)) if al else []
        if hits:
            h = max(hits, key=lambda x: x.mlen)
            out = diff(R, r0, rs[:h.r_st], hs[:h.q_st], depth + 1)
            ops = []
            for n, op in h.cigar:
                ops += ["M" if op in (0, 7, 8) else "D" if op == 2 else "I"] * n
            # a reverse hit is an inversion in place: its CIGAR aligns R to the reverse complement of H
            q = hs[h.q_st:h.q_en] if h.strand == 1 else revcomp(hs[h.q_st:h.q_en])
            out += ops_events(R, r0 + h.r_st, rs[h.r_st:h.r_en], q, ops)
            return out + diff(R, r0 + h.r_en, rs[h.r_en:], hs[h.q_en:], depth + 1)
    return event(R, r0, rs, hs)  # one sequence-resolved record


def call_path(R, rsteps, roffs, rocc, seqs, seqlen, hsteps, refill=False):
    """Variants of one haplotype path, and how much of it the chain anchored."""
    same = sum(seqlen[n] for n, d in hsteps if (n, d) in rocc)
    flip = sum(seqlen[n] for n, d in hsteps if (n, "-" if d == "+" else "+") in rocc)
    if flip > same:  # the path is stored on the other strand
        hsteps = [(n, "-" if d == "+" else "+") for n, d in reversed(hsteps)]
    H, hoffs = spell(hsteps, seqs)
    ch = chain(hsteps, hoffs, rocc, seqlen, len(R))
    out = []
    # shortcut: sequence before the first and after the last anchor is not called. On 17q21.31 three
    # haplotypes end in ~350 kb that shares no node with GRCh38; aligning those ends anyway cost more
    # false calls than it found (F1 0.828 -> 0.751); revisit with a divergence-aware aligner.
    for a, b in zip(ch, ch[1:]):
        hs, he, rs, re_ = a[0] + a[2], b[0], a[1] + a[2], b[1]
        if H[hs:he] != R[rs:re_]:
            out += diff(R, rs, R[rs:re_], H[hs:he])
    if refill and ch:
        # GRCh38 stretches outside the chain (past its first or last anchor) often re-walk nodes of an
        # earlier paralog copy; read them off the haplotype's own traversal of those nodes, used again.
        hocc = collections.defaultdict(list)
        for (n, d), o in zip(hsteps, hoffs):
            hocc[(n, d)].append(o)
        k0, k1 = bisect.bisect_left(roffs, ch[0][1]), bisect.bisect_left(roffs, ch[-1][1] + ch[-1][2])
        for lo, hi in ((0, k0), (k1, len(rsteps))):
            sub = chain(rsteps[lo:hi], roffs[lo:hi], hocc, seqlen, len(H))  # anchors (r, h, length)
            for a, b in zip(sub, sub[1:]):
                rs, re_, hs, he = a[0] + a[2], b[0], a[1] + a[2], b[1]
                if H[hs:he] != R[rs:re_]:
                    out += diff(R, rs, R[rs:re_], H[hs:he])
    return out, {"anchored_bp": sum(x[2] for x in ch), "path_bp": len(H), "flipped": flip > same}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("gfa"); ap.add_argument("out")
    ap.add_argument("--ref-prefix", default="GRCh38")
    ap.add_argument("--max-ref-visits", type=int, default=32,
                    help="nodes the reference visits more often give no anchors (left to alignment)")
    ap.add_argument("--refill-ends", action="store_true",
                    help="also call GRCh38 outside the chain from the haplotype's traversal of the same nodes")
    a = ap.parse_args(argv)
    g = walks_as_paths(GfaGraph.parse_file(a.gfa))
    seqs = {k: v.sequence.upper() for k, v in g.segments.items()}
    seqlen = {k: len(v) for k, v in seqs.items()}
    refs = [p for p in g.paths if p.startswith(a.ref_prefix + "#")]
    if len(refs) != 1:
        raise SystemExit(f"FATAL: expected one {a.ref_prefix} path, found {refs}")
    rname = refs[0]
    contig = rname.split("#")[-1]
    chrom, _, rng = contig.partition(":")
    offset = int(rng.split("-")[0]) if rng else 0
    rsteps = g.path_steps(rname)
    R, roffs = spell(rsteps, seqs)
    rocc = collections.defaultdict(list)
    for (n, d), o in zip(rsteps, roffs):
        rocc[(n, d)].append(o)
    rocc = {k: v for k, v in rocc.items() if len(v) <= a.max_ref_visits}
    calls = collections.defaultdict(set)  # (sample, hap) -> {(pos0, ref, alt)}
    haps = collections.defaultdict(set)
    for name in g.paths:
        if name == rname:
            continue
        f = name.split("#")
        if len(f) < 3:
            print(f"skip {name}: not SAMPLE#HAP#CONTIG", file=sys.stderr); continue
        haps[f[0]].add(f[1])
        v, st = call_path(R, rsteps, roffs, rocc, seqs, seqlen, g.path_steps(name), a.refill_ends)
        calls[(f[0], f[1])].update(v)
        print(f"{name}: {len(v)} calls, anchored {st['anchored_bp']}/{st['path_bp']} bp"
              f"{', flipped' if st['flipped'] else ''}", file=sys.stderr)
    samples = sorted(haps)
    cols = {s: ["1", "2"] if haps[s] <= {"1", "2"} else sorted(haps[s]) for s in samples}
    recs = sorted(set().union(*calls.values())) if calls else []
    with open(a.out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##source=pathwalk_call.py\n")
        fh.write(f"##contig=<ID={chrom}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype from the haplotype paths">\n')
        fh.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + samples) + "\n")
        for r in recs:
            gts = ["|".join("." if h not in haps[s] else "1" if r in calls[(s, h)] else "0" for h in cols[s])
                   for s in samples]
            fh.write("\t".join([chrom, str(offset + r[0] + 1), ".", r[1], r[2], "60", "PASS", ".", "GT"] + gts) + "\n")
    print(f"{a.out}: {len(recs)} records, {len(samples)} samples", file=sys.stderr)


if __name__ == "__main__":
    main()
