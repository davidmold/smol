#!/usr/bin/env python3
"""trace_flow.py DOSE_COMPLEXITY.txt OUT.tsv : execution-trace measures of the top replicator's
self-reaction for every run and snapshot in the dose-response runs (TRACE_PLAN.md)."""
import sys, subprocess, tempfile, os, re, statistics as st, collections
from scipy.stats import spearmanr, mannwhitneyu
REACT = os.path.expanduser("~/smol-src/target/release/smol-react")
src, out = sys.argv[1], sys.argv[2]
rows = []
for l in open(src):
    if l.startswith("=="): break
    p = l.split()
    if len(p) > 5 and p[0].startswith("q") and p[1].startswith("s"):
        rows.append((p[0], p[1], int(p[2]), p[-1]))
def trace(seq, seed):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R a {seq}\n"); fn = f.name
    o = subprocess.run([REACT, fn, "5000", "--compat", "--self", "--steptrace", "--seed", str(seed)], capture_output=True, text=True).stdout
    os.unlink(fn)
    sw = bk = chk = 0; loops = set(); cov = set(); prev = None; copied = False; steps = 0
    for l in o.splitlines():
        if l.startswith("T "):
            q = l.split(); op = q[2]; side, pos = int(q[3]), int(q[4])
            cov.add((side, pos))
            if op == "?": chk += 1
            if prev:
                if side != prev[0]: sw += 1
                elif pos < prev[1]: bk += 1; loops.add((side, prev[1], pos))
            prev = (side, pos)
        elif l.startswith("PROD") and l.split()[2] == seq: copied = True
        elif l.startswith("END"): steps = int(re.search(r"steps=(\d+)", l).group(1))
    if not copied: return None
    return dict(switches=sw, loop_passes=bk, distinct_loops=len(loops), coverage=len(cov), checks=chk, steps=steps, steps_per_sym=steps / len(seq))
M = ["switches", "loop_passes", "distinct_loops", "coverage", "checks"]
cache = {}; res = []
with open(out, "w") as f:
    f.write("q\trun\tstep\tlen\t" + "\t".join(M + ["steps", "steps_per_sym"]) + "\tseq\n")
    for q, run, step, seq in rows:
        if seq not in cache:
            ts = [t for t in (trace(seq, s) for s in (1, 2, 3)) if t]
            cache[seq] = {k: st.median([t[k] for t in ts]) for k in ts[0]} if len(ts) >= 2 else None
        m = cache[seq]
        if m is None: continue
        res.append((q, run, step, m))
        f.write(f"{q}\t{run}\t{step}\t{len(seq)}\t" + "\t".join(str(m[k]) for k in M + ["steps", "steps_per_sym"]) + f"\t{seq}\n")
qv = {"q000": 0, "q025": 0.25, "q050": 0.5, "q075": 0.75, "q100": 1.0}
per = collections.defaultdict(list)
for q, run, step, m in res:
    if 1_000_000 <= step <= 2_000_000: per[(q, run)].append(m)
print(f"runs with snapshots in 1.0-2.0M: " + ", ".join(f"{q} {sum(1 for k in per if k[0]==q)}" for q in qv))
print(f"\n{'measure':<15} " + " ".join(f"{q:>7}" for q in qv) + "   rho     p    p_holm   q0 vs q1 (MW p)")
rows2 = []
for k in M + ["steps", "steps_per_sym"]:
    xs, ys, byq = [], [], collections.defaultdict(list)
    for (q, run), ms in per.items():
        v = st.median([m[k] for m in ms]); xs.append(qv[q]); ys.append(v); byq[q].append(v)
    r = spearmanr(xs, ys)
    mw = mannwhitneyu(byq["q000"], byq["q100"], alternative="two-sided").pvalue if byq["q000"] and byq["q100"] else float("nan")
    rows2.append([k, byq, r.correlation, r.pvalue, mw])
ps = sorted([(r[3], i) for i, r in enumerate(rows2[:5])]); holm = {}
for rank, (p, i) in enumerate(ps): holm[i] = min(1.0, max(holm.get(j, 0) for j in [i] + [ps[x][1] for x in range(rank)]) if False else p * (5 - rank))
run = 0
for rank, (p, i) in enumerate(ps): run = max(run, min(1.0, p * (5 - rank))); holm[i] = run
for i, (k, byq, rho, p, mw) in enumerate(rows2):
    med = " ".join(f"{st.median(byq[q]):>7.1f}" if byq[q] else "      -" for q in qv)
    h = f"{holm[i]:.3f}" if i in holm else "  (ref)"
    print(f"{k:<15} {med}  {rho:+.2f}  {p:.3f}  {h:>6}   {mw:.3f}")
