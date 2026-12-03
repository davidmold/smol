#!/usr/bin/env python3
"""switchpath.py TRACE_FLOW.tsv DOSEVIEW_DIR : how did partner switching arise? (follow-up to
TRACE_PLAN.md; question fixed before looking: does it arise through a cascade of non-self-copying
intermediates, like the first self-scanner (findings §27), or in one step from a working
replicator?)

For each run whose top replicator switches execution to the partner at some traced snapshot
(trace_flow.tsv, switches > 0): take that sequence at its first such snapshot, find its species
(earliest-born species with that sequence), and walk the ancestry back through species.tsv
(parent = whichever recorded reactant is nearer by edit distance) to the nearest ancestor that
copies itself without switching. Each species on the path is probed (smol-react --compat --self
--steptrace, mutation off, seeds 1-3): copies itself exactly in >= 2 of 3 seeds, and switches
sides in any copying trace. Reported per path: length, how many intermediates cannot copy
themselves, edit distance of each step, and the first ancestor that switches.
"""
import sys, os, gzip, subprocess, tempfile, collections
REACT = os.path.expanduser("~/smol-src/target/release/smol-react")
tsv, base = sys.argv[1], sys.argv[2]
def lev(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1): cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
        prev = cur
    return prev[-1]
_c = {}
def probe(seq):
    if seq in _c: return _c[seq]
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f: f.write(f"R a {seq}\n"); fn = f.name
    cop = 0; sw = False
    for s in (1, 2, 3):
        o = subprocess.run([REACT, fn, "5000", "--compat", "--self", "--steptrace", "--seed", str(s)], capture_output=True, text=True).stdout
        prev = None; nsw = 0; copied = False
        for l in o.splitlines():
            if l.startswith("T "):
                side = l.split()[3]
                if prev is not None and side != prev: nsw += 1
                prev = side
            elif l.startswith("PROD") and l.split()[2] == seq: copied = True
        cop += copied; sw = sw or (copied and nsw > 0)
    os.unlink(fn); _c[seq] = (cop >= 2, sw); return _c[seq]
def lines(p):
    for q in (p, p + ".gz"):
        if os.path.exists(q):
            yield from (gzip.open(q, "rt") if q.endswith(".gz") else open(q))
targets = {}
for l in open(tsv):
    p = l.rstrip("\n").split("\t")
    if p[0] == "q" or float(p[4]) <= 0: continue
    k = (p[0], p[1]); 
    if k not in targets or int(p[2]) < targets[k][0]: targets[k] = (int(p[2]), p[-1])
summary = []
for (q, run), (step, tseq) in sorted(targets.items()):
    d = os.path.join(base, q, run)
    seq, par, born = {}, {}, {}
    for l in lines(os.path.join(d, "species.tsv")):
        p = l.rstrip("\n").split("\t")
        if p[0].isdigit() and len(p) >= 5:
            i = int(p[0]); seq[i] = p[-1]; par[i] = (int(p[2]), int(p[3])); born[i] = int(p[1])
    cands = [i for i, s in seq.items() if s == tseq]
    print(f"=== {q} {run}: switching top replicator first seen at {step}: {tseq}")
    if not cands: print("  species not found"); continue
    sp = min(cands, key=lambda i: born[i]); cur = sp; path = []
    while len(path) < 40:
        a, b = par.get(cur, (-1, -1)); cs = [x for x in (a, b) if x in seq]
        if not cs: break
        p = min(cs, key=lambda x: lev(seq[x], seq[cur]))
        sc, sw = probe(seq[p]); path.append((p, sc, sw, lev(seq[p], seq[cur])))
        if sc and not sw: break
        cur = p
    print(f"  species {sp} born {born[sp]}")
    for p, sc, sw, dist in path:
        kind = ("self-copier, switches" if sw else "self-copier, no switch") if sc else "CANNOT copy itself"
        print(f"   <- {p:>7} born {born[p]:>8}  {kind:22} edit {dist:>3}  {seq[p]}")
    n_non = sum(1 for x in path if not x[1]); ended = bool(path) and path[-1][1] and not path[-1][2]
    summary.append((q, run, len(path), n_non, ended, sum(x[3] for x in path)))
    print(f"  steps back to a non-switching self-copier: {len(path) if ended else 'not reached'}; non-self-copying intermediates: {n_non}")
print("\nrun          path  non-self-copiers  reached  total edit")
for q, run, n, nn, e, te in summary: print(f"{q} {run:<6} {n:>5}  {nn:>16}  {str(e):>7}  {te:>10}")
