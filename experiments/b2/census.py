#!/usr/bin/env python3
"""B2a Stage 1 census (experiments/b2/B2_PLAN.md, "Census"): per world, every 100k.

    census.py [--every 100000] [--selfcopy BIN] [--out DIR] WORLD_DIR [WORLD_DIR ...]

For each step t = every, 2 every, ... with a vesmembers.tsv.gz block (vesicles and their
molecules' species ids), from copies.tsv.gz and species.tsv.gz:

- Parasite measures exactly as D1/D2 (classify.py's rules over the 5k window (t - 5000, t]):
  R made an exact copy (product == itself or its partner), P was copied exactly but made none.
  vfrac: occupied vesicles holding any P molecule; pshare: P share of molecules; rshare.
- F8 candidates, species level, window (t - every, t]: a species that (1) cannot copy itself
  (World::can_self_copy, the PARASITEFREE probe, via smol-selfcopy with the world's run.conf),
  (2) was copied exactly >= 20 times in the window (sum of counts of rows whose product is the
  species and equals the reaction's active or passive species) and made no exact copy itself,
  (3) has >= 20 molecules at t, (4) occurs in >= 25% of occupied vesicles counting only vesicles
  that also hold a copier (a species that made an exact copy in the window). A candidate is a
  species meeting (1)-(4) in >= 3 consecutive windows; its knockout checkpoint is the middle
  window's step (the earlier of the two middle ones for an even run length).
- Family view (secondary): species meeting (1)-(4) in any window, clustered by single linkage on
  normalised Levenshtein distance <= 0.25 (families.py's threshold); a family qualifies in a
  window if any member does; family candidates need >= 3 consecutive windows.

Writes per world (in --out/<world name>/, default the world's directory): census.tsv (one row
per window), qualify.tsv (every species meeting (1)-(4), per window) and candidates.tsv
(species and family candidates). Prints a summary line per world.
"""
import argparse, gzip, os, subprocess, sys
from collections import defaultdict

P_WIN = 5000
MIN_COPIED, MIN_MOLS, MIN_VFRAC, MIN_RUN = 20, 20, 0.25, 3

def species_seqs(w, ids):
    out = {}
    with gzip.open(os.path.join(w, "species.tsv.gz"), "rt") as f:
        for l in f:
            p = l.rstrip("\n").split("\t")
            if len(p) >= 5 and p[0].isdigit() and int(p[0]) in ids:
                out[int(p[0])] = p[4]
    return out

def members(w, every):
    snaps = defaultdict(list)
    with gzip.open(os.path.join(w, "vesmembers.tsv.gz"), "rt") as f:
        for l in f:
            q = l.rstrip("\n").split("\t")
            t = int(q[0])
            if t % every == 0:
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

def selfcopy_probe(binary, conf, seqs, cache):
    todo = [q for q in seqs if q not in cache]
    if todo:
        r = subprocess.run([binary, conf], input="\n".join(todo) + "\n", capture_output=True, text=True, check=True)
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

def census(w, every, binary, out, cache):
    snaps = members(w, every)
    steps = sorted(snaps)
    big, small = copies(w, steps, every)
    conf = os.path.join(w, "run.conf")
    rows, qual = [], defaultdict(dict)    # qual[t][species] = (mols, vfrac_copier, copied)
    pre = {}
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
        for v in ves:
            has_copier = any(s in R for s in v)
            for s in v:
                mols[s] += 1
            if has_copier:
                for s in set(v):
                    vc[s] += 1
        # (2), (3), (4); then (1) on the survivors
        pre[t] = [s for s in mols if s not in R and cnt.get(s, 0) >= MIN_COPIED and mols[s] >= MIN_MOLS and vc[s] / len(ves) >= MIN_VFRAC]
        rows.append([t, len(ves), nmol, vfrac, pshare, rshare, len(mols), mols, vc, cnt])
    ids = {s for t in steps for s in pre[t]}
    seqs = species_seqs(w, ids)
    sc = selfcopy_probe(binary, conf, sorted(set(seqs.values())), cache) if seqs else {}
    out_rows = []
    for t, nv, nmol, vfrac, pshare, rshare, nsp, mols, vc, cnt in rows:
        q = [s for s in pre[t] if s in seqs and not sc[seqs[s]]]
        for s in q:
            qual[t][s] = (mols[s], vc[s] / nv, cnt[s])
        out_rows.append((t, nv, nmol, vfrac, pshare, rshare, nsp, len(pre[t]), len(q)))
    d = os.path.join(out, os.path.basename(os.path.normpath(w))) if out else w
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "census.tsv"), "w") as f:
        f.write("step\toccupied\tmolecules\tvfrac\tpshare\trshare\tspecies\tmeet234\tmeet1234\n")
        for r in out_rows:
            f.write("\t".join([str(r[0]), str(r[1]), str(r[2]), f"{r[3]:.4f}", f"{r[4]:.4f}", f"{r[5]:.4f}", str(r[6]), str(r[7]), str(r[8])]) + "\n")
    with open(os.path.join(d, "qualify.tsv"), "w") as f:
        f.write("step\tspecies\tmolecules\tvfrac_with_copier\tcopied\tseq\n")
        for t in steps:
            for s, (m, v, c) in sorted(qual[t].items()):
                f.write(f"{t}\t{s}\t{m}\t{v:.4f}\t{c}\t{seqs[s]}\n")
    # candidates: species in >= 3 consecutive windows
    cands = []
    for s in sorted({s for t in steps for s in qual[t]}):
        for run in runs_of([t for t in steps if s in qual[t]], every):
            if len(run) >= MIN_RUN:
                cands.append(("species", s, run))
    fam = families({s: seqs[s] for s in {s for t in steps for s in qual[t]}}) if qual else {}
    for f_ in sorted(set(fam.values())):
        mem = {s for s, g in fam.items() if g == f_}
        for run in runs_of([t for t in steps if mem & set(qual[t])], every):
            if len(run) >= MIN_RUN:
                cands.append(("family", f_, run))
    with open(os.path.join(d, "candidates.tsv"), "w") as f:
        f.write("level\tid\tfirst\tlast\twindows\tknockout_step\tmembers\tseq\n")
        for lvl, i, run in cands:
            mid = run[(len(run) - 1) // 2]
            mem = sorted(s for s, g in fam.items() if g == i) if lvl == "family" else [i]
            f.write(f"{lvl}\t{i}\t{run[0]}\t{run[-1]}\t{len(run)}\t{mid}\t{','.join(map(str, mem))}\t{seqs[i]}\n")
    ns = sum(1 for c in cands if c[0] == "species"); nf = sum(1 for c in cands if c[0] == "family")
    last = out_rows[-1] if out_rows else None
    print(f"{w}: windows {len(steps)}" + (f", at {last[0]}: occupied {last[1]}, vfrac {last[3]:.2f}, pshare {last[4]:.3f}" if last else "")
          + f"; species meeting (1)-(4) in some window {len({s for t in steps for s in qual[t]})}; candidates: {ns} species, {nf} families")
    return cands

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("worlds", nargs="+")
    ap.add_argument("--every", type=int, default=100000)
    ap.add_argument("--selfcopy", default=os.path.expanduser("~/smol-b2ko/target/release/smol-selfcopy"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    cache = {}
    for w in a.worlds:
        census(w, a.every, a.selfcopy, a.out, cache)

main()
