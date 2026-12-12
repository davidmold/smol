#!/usr/bin/env python3
"""B2a Stage 1 census (experiments/b2/B2_PLAN.md, "Census"): per world, every 100k.

    census.py [--every 100000] [--tmax T] [--strict] [--selfcopy BIN] [--out DIR] WORLD_DIR [WORLD_DIR ...]

The worlds given are ONE arm: criterion (4')'s null is pooled over them.

For each step t = every, 2 every, ... with a vesmembers.tsv.gz block (vesicles and their
molecules' species ids), from copies.tsv.gz and species.tsv.gz:

- Parasite measures exactly as D1/D2 (classify.py's rules over the 5k window (t - 5000, t]):
  R made an exact copy (product == itself or its partner), P was copied exactly but made none.
  vfrac: occupied vesicles holding any P molecule; pshare: P share of molecules; rshare.
- F8 candidates, species level, window (t - every, t]: a species that (1) cannot copy itself
  (World::can_self_copy, the PARASITEFREE probe, via smol-selfcopy with the world's run.conf),
  (2) was copied exactly >= 20 times in the window (sum of counts of rows whose product is the
  species and equals the reaction's active or passive species) and made no exact copy itself,
  (3) has >= 20 molecules at t, and (4') (B2_PLAN.md, replacing the old 25% rule) has prevalence
  q (occupied vesicles holding it and a copier, a species that made an exact copy in the
  window, over occupied vesicles) above theta_A(b), the 95th percentile of q among all of the
  arm's (world, window, species) meeting (1)-(3) in the same abundance bin b = floor(log2
  molecules) (bins of < 50 points merged with the next lower). A candidate meets (1)-(3) and
  (4') in >= 3 consecutive windows; its knockout checkpoint is the middle window's step (the
  earlier of the two middle ones for an even run length).
- Family view (secondary): species meeting (1)-(3) clustered by single linkage on normalised
  Levenshtein distance <= 0.25 (families.py's threshold); in a window the family's members
  meeting (1)-(3) are pooled (molecules summed; prevalence = vesicles holding any of them and a
  copier) and tested against the same null; family candidates need >= 3 consecutive windows.

Writes per world (in --out/<world name>/, default the world's directory): census.tsv (one row
per window), qualify.tsv (every species meeting (1)-(3), per window, with q, theta and (4')) and
candidates.tsv (species and family candidates); and --out/null.txt, the arm's null. Prints a
summary line per world and the arm's null.
"""
import argparse, gzip, math, os, subprocess, sys
from collections import defaultdict

P_WIN = 5000
MIN_COPIED, MIN_MOLS, MIN_RUN, NULL_MIN = 20, 20, 3, 50

def species_seqs(w, ids):
    out = {}
    with gzip.open(os.path.join(w, "species.tsv.gz"), "rt") as f:
        for l in f:
            p = l.rstrip("\n").split("\t")
            if len(p) >= 5 and p[0].isdigit() and int(p[0]) in ids:
                out[int(p[0])] = p[4]
    return out

def members(w, every, tmax=None):
    snaps = defaultdict(list)
    with gzip.open(os.path.join(w, "vesmembers.tsv.gz"), "rt") as f:
        for l in f:
            q = l.rstrip("\n").split("\t")
            t = int(q[0])
            if t % every == 0 and (tmax is None or t <= tmax):
                snaps[t].append([int(x) for x in q[4].split(",")])
    return snaps

def copies(w, steps, every):
    """per t in steps: (copiers, exact-copied counts) over (t - every, t], and (copiers, copied)
    over (t - 5000, t]"""
    big = {t: (set(), defaultdict(int)) for t in steps}
    small = {t: (set(), set()) for t in steps}
    with gzip.open(os.path.join(w, "copies.tsv.gz"), "rt") as f:
        for l in f:
            p = l.split("\t")
            if len(p) < 5 or not p[0].isdigit():
                continue
            s, a, pa, c, n = int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])
            if c != a and c != pa:
                continue
            t = ((s - 1) // every + 1) * every       # the window (t - every, t] holding s
            if t in big:
                big[t][0].add(a); big[t][1][c] += n
                if s > t - P_WIN:
                    small[t][0].add(a); small[t][1].add(c)
    return big, small

STRICT = []  # ["--strict"] with --strict: smol-selfcopy's net-gain probe (PFSTRICT)

def selfcopy_probe(binary, conf, seqs, cache):
    todo = [q for q in seqs if q not in cache]
    if todo:
        r = subprocess.run([binary] + STRICT + [conf], input="\n".join(todo) + "\n", capture_output=True, text=True, check=True)
        for l in r.stdout.splitlines():
            b, q = l.split("\t", 1)
            cache[q] = b == "1"
    return {q: cache[q] for q in seqs}

def runs_of(steps, every):
    """maximal runs of consecutive window steps"""
    out, cur = [], []
    for t in sorted(steps):
        if cur and t != cur[-1] + every:
            out.append(cur); cur = []
        cur.append(t)
    if cur:
        out.append(cur)
    return out

def families(seqs):
    from rapidfuzz.distance import Levenshtein
    ids = sorted(seqs)
    parent = {i: i for i in ids}
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            if Levenshtein.normalized_distance(seqs[a], seqs[b]) <= 0.25:
                parent[find(a)] = find(b)
    fam = {}
    for i in ids:
        fam[i] = find(i)
    return fam

def stage1(w, every, binary, cache, tmax=None):
    """per window: parasite measures and the species meeting (1), (2), (3) with their molecules,
    prevalence q and exact-copied count"""
    snaps = members(w, every, tmax)
    steps = sorted(snaps)
    big, small = copies(w, steps, every)
    rows, pre, vesR = [], {}, {}
    for t in steps:
        ves = snaps[t]
        R5, C5 = small[t]
        R, cnt = big[t]
        nmol = sum(len(v) for v in ves)
        isP = lambda s: s not in R5 and s in C5
        vfrac = sum(1 for v in ves if any(isP(s) for s in v)) / len(ves)
        pshare = sum(1 for v in ves for s in v if isP(s)) / nmol
        rshare = sum(1 for v in ves for s in v if s in R5) / nmol
        mols = defaultdict(int); vc = defaultdict(int)
        withR = []
        for v in ves:
            hc = any(s in R for s in v)
            withR.append(hc)
            for s in v:
                mols[s] += 1
            if hc:
                for s in set(v):
                    vc[s] += 1
        pre[t] = {s: (mols[s], vc[s] / len(ves), cnt[s]) for s in mols
                  if s not in R and cnt.get(s, 0) >= MIN_COPIED and mols[s] >= MIN_MOLS}
        vesR[t] = (ves, withR)
        rows.append([t, len(ves), nmol, vfrac, pshare, rshare, len(mols), len(pre[t])])
    ids = {s for t in steps for s in pre[t]}
    seqs = species_seqs(w, ids)
    sc = selfcopy_probe(binary, os.path.join(w, "run.conf"), sorted(set(seqs.values())), cache) if seqs else {}
    q123 = {t: {s: v for s, v in pre[t].items() if s in seqs and not sc[seqs[s]]} for t in steps}
    return dict(w=w, steps=steps, rows=rows, q123=q123, seqs=seqs, vesR=vesR)

def bin_of(m):
    return max(4, int(math.floor(math.log2(m))))

def null_of(worlds):
    """the arm's (4') null: bin -> (reference points, theta = 95th percentile of q), with bins of
    < 50 points merged with the next lower (the lowest with the next higher); and bin -> merged bin"""
    pts = defaultdict(list)
    for W in worlds:
        for t in W["steps"]:
            for s, (m, q, c) in W["q123"][t].items():
                pts[bin_of(m)].append(q)
    groups = [[b] for b in sorted(pts)]
    merged = True
    while merged and len(groups) > 1:
        merged = False
        for i, g in enumerate(groups):
            if sum(len(pts[b]) for b in g) < NULL_MIN:
                j = i - 1 if i > 0 else i + 1
                lo, hi = min(i, j), max(i, j)
                groups[lo:hi + 1] = [groups[lo] + groups[hi]]
                merged = True
                break
    table, where = {}, {}
    for g in groups:
        qs = sorted(q for b in g for q in pts[b])
        k = min(len(qs) - 1, int(math.ceil(0.95 * len(qs))) - 1)
        theta = qs[k] if qs else 1.0
        for b in g:
            where[b] = g[0]
        table[g[0]] = (g, len(qs), theta)
    return table, where

def theta_for(null, m):
    table, where = null
    b = bin_of(m)
    if b not in where:
        # beyond the reference set's bins: the nearest bin
        keys = sorted(where)
        b = min(keys, key=lambda x: abs(x - b)) if keys else None
        if b is None:
            return 1.0
    return table[where[b]][2]

def stage2(W, null, every, out):
    w, steps, seqs = W["w"], W["steps"], W["seqs"]
    qual = {t: {s: v for s, v in W["q123"][t].items() if v[1] > theta_for(null, v[0])} for t in steps}
    d = os.path.join(out, os.path.basename(os.path.normpath(w))) if out else w
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "census.tsv"), "w") as f:
        f.write("step\toccupied\tmolecules\tvfrac\tpshare\trshare\tspecies\tmeet23\tmeet123\tmeet1234\n")
        for r in W["rows"]:
            t = r[0]
            f.write("\t".join([str(t), str(r[1]), str(r[2]), f"{r[3]:.4f}", f"{r[4]:.4f}", f"{r[5]:.4f}", str(r[6]), str(r[7]),
                               str(len(W["q123"][t])), str(len(qual[t]))]) + "\n")
    with open(os.path.join(d, "qualify.tsv"), "w") as f:
        f.write("step\tspecies\tmolecules\tprevalence\ttheta\tpass4\tcopied\tseq\n")
        for t in steps:
            for s, (m, q, c) in sorted(W["q123"][t].items()):
                th = theta_for(null, m)
                f.write(f"{t}\t{s}\t{m}\t{q:.4f}\t{th:.4f}\t{int(q > th)}\t{c}\t{seqs[s]}\n")
    cands = []
    for s in sorted({s for t in steps for s in qual[t]}):
        for run in runs_of([t for t in steps if s in qual[t]], every):
            if len(run) >= MIN_RUN:
                cands.append(("species", s, run))
    # family view: members meeting (1)-(3) pooled; the family's molecules and prevalence (vesicles
    # holding any member and a copier) against the arm's null at the pooled abundance
    allq = {s for t in steps for s in W["q123"][t]}
    fam = families({s: seqs[s] for s in allq}) if allq else {}
    famq = defaultdict(set)
    for f_ in sorted(set(fam.values())):
        mem = {s for s, g in fam.items() if g == f_}
        for t in steps:
            here = mem & set(W["q123"][t])
            if not here:
                continue
            ves, withR = W["vesR"][t]
            m = sum(W["q123"][t][s][0] for s in here)
            q = sum(1 for v, hc in zip(ves, withR) if hc and here & set(v)) / len(ves)
            if q > theta_for(null, m):
                famq[f_].add(t)
        for run in runs_of(sorted(famq[f_]), every):
            if len(run) >= MIN_RUN:
                cands.append(("family", f_, run))
    with open(os.path.join(d, "candidates.tsv"), "w") as f:
        f.write("level\tid\tfirst\tlast\twindows\tknockout_step\tmembers\tseq\n")
        for lvl, i, run in cands:
            mid = run[(len(run) - 1) // 2]
            mem = sorted(s for s, g in fam.items() if g == i) if lvl == "family" else [i]
            f.write(f"{lvl}\t{i}\t{run[0]}\t{run[-1]}\t{len(run)}\t{mid}\t{','.join(map(str, mem))}\t{seqs[i]}\n")
    ns = sum(1 for c in cands if c[0] == "species"); nf = sum(1 for c in cands if c[0] == "family")
    last = W["rows"][-1] if W["rows"] else None
    n123 = sum(len(W["q123"][t]) for t in steps); n4 = sum(len(qual[t]) for t in steps)
    print(f"{w}: windows {len(steps)}" + (f", at {last[0]}: occupied {last[1]}, vfrac {last[3]:.2f}, pshare {last[4]:.3f}" if last else "")
          + f"; window-species meeting (1)-(3) {n123}, also (4') {n4}; candidates: {ns} species, {nf} families")
    return cands, n123, n4

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("worlds", nargs="+", help="the worlds of ONE arm (the (4') null is pooled over them)")
    ap.add_argument("--every", type=int, default=100000)
    ap.add_argument("--tmax", type=int, default=None, help="windows up to this step only (default: all)")
    ap.add_argument("--strict", action="store_true", help="criterion (1) by net gain (smol-selfcopy --strict)")
    ap.add_argument("--selfcopy", default=os.path.expanduser("~/smol-b2ko/target/release/smol-selfcopy"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.strict:
        STRICT.append("--strict")
    cache = {}
    Ws = [stage1(w, a.every, a.selfcopy, cache, a.tmax) for w in a.worlds]
    null = null_of(Ws)
    tot = [0, 0, 0, 0, 0]
    for W in Ws:
        c, n123, n4 = stage2(W, null, a.every, a.out)
        ns = sum(1 for x in c if x[0] == "species")
        tot[0] += n123; tot[1] += n4; tot[2] += ns; tot[3] += sum(1 for x in c if x[0] == "family"); tot[4] += ns > 0
    table = null[0]
    lines = [f"  bins {g[0]}-{g[-1]} (molecules {2 ** g[0]}-{2 ** (g[-1] + 1) - 1}): n {n}, theta {th:.4f}" for g, n, th in (table[k] for k in sorted(table))]
    txt = (f"arm null over {len(Ws)} worlds ((1)-(3) reference points {tot[0]}):\n" + "\n".join(lines)
           + f"\npass (4'): {tot[1]} of {tot[0]} ({tot[1] / max(tot[0], 1):.1%}); candidates: {tot[2]} species, {tot[3]} families;"
           + f" worlds with a species candidate: {tot[4]} of {len(Ws)}")
    print(txt)
    if a.out:
        open(os.path.join(a.out, "null.txt"), "w").write(txt + "\n")

main()
