#!/usr/bin/env python3
"""cont_scan.py RUNDIR START -> readouts and criteria of CONT_PLAN.md for one continuation.

Every 200k from START (checkpoints): population, molecule-weighted median length, novel-family
share (normalised Levenshtein distance > 0.3 to every sequence of the species making up 90% of
molecules 1M steps earlier; rapidfuzz), and processive share (transition_scan.py --sample 1000).
For samples with novel share >= 10%: the 5 commonest novel species probed for self-copying
(smol-react --self, exact copy within 5000 steps). Criteria as fixed in the plan. Writes
RUNDIR/cont_scan.json and prints a summary."""
import sys, os, re, glob, gzip, json, subprocess, tempfile, collections, statistics as S
H = os.path.expanduser("~"); B = f"{H}/smol-src/target/release"; T = f"{H}/smol-src/tools"
PY = f"{H}/smenv/bin/python"
if sys.executable != PY and os.path.exists(PY):
    try:
        import rapidfuzz  # noqa
    except ImportError:
        os.execv(PY, [PY] + sys.argv)
from rapidfuzz.distance import Levenshtein
from rapidfuzz import process
import numpy as np
d, start = sys.argv[1], int(sys.argv[2]); EVERY = 200000; LAG = int(os.environ.get("LAG",1000000)); NOVEL = 0.3

def mols(step):
    L = gzip.open(f"{d}/checkpoint_{step}.txt.gz", "rt").read().split("\n")
    n = int(L[4].split()[1]); i = 5 + n; m = int(L[i + 2].split()[1]); c = collections.Counter()
    for l in L[i + 3:i + 3 + m]:
        c[l.split()[4].replace(".", "")] += 1
    return c
def top90(c):
    tot = sum(c.values()); acc = 0; out = []
    for s, n in c.most_common():
        if acc >= 0.9 * tot: break
        out.append(s); acc += n
    return out
def selfcopy(seq):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R x {seq}\n"); fn = f.name
    o = subprocess.run([f"{B}/smol-react", fn, "5000", "--self"], capture_output=True, text=True).stdout
    os.unlink(fn); return bool(re.search(r"-> (?:product|passive made) x\b", o))

steps = sorted(int(re.search(r"checkpoint_(\d+)\.txt\.gz", f).group(1)) for f in glob.glob(f"{d}/checkpoint_*.txt.gz"))
steps = [s for s in steps if s >= start and (s % EVERY == 0 or s == start)]   # checkpoints fall on multiples of EVERY
C = {s: mols(s) for s in steps}
subprocess.run(["python3", f"{T}/transition_scan.py", d, "--every", str(EVERY), "--start", str(start), "--sample", "1000",
                "--json", f"{d}/proc_scan.json", "--react", f"{B}/smol-react"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
proc = {}
if os.path.exists(f"{d}/proc_scan.json"):
    for r in json.load(open(f"{d}/proc_scan.json")).get("rows", []): proc[r["step"]] = r.get("proc_share")
rows = []
for s in steps:
    c = C[s]; tot = sum(c.values())
    lens = sorted((len(q), n) for q, n in c.items()); acc = 0; med = None
    for L_, n in lens:
        acc += n
        if acc >= tot / 2: med = L_; break
    row = {"step": s, "n": tot, "median_len": med, "proc_share": proc.get(s), "novel": None, "new_selfcopiers": None}
    ref_step = s - LAG
    if ref_step in C:
        ref = top90(C[ref_step]); seqs = list(c.keys())
        D = process.cdist(seqs, ref, scorer=Levenshtein.normalized_distance, workers=1)
        nov = {q for q, dmin in zip(seqs, D.min(axis=1)) if dmin > NOVEL}
        row["novel"] = sum(c[q] for q in nov) / tot
        if row["novel"] >= 0.10:
            topn = sorted(nov, key=lambda q: -c[q])[:5]
            row["new_selfcopiers"] = [[q, c[q], selfcopy(q)] for q in topn]
    rows.append(row)
def runs_of(pred):
    best = cur = 0
    for r in rows:
        cur = cur + 1 if pred(r) else 0; best = max(best, cur)
    return best
trans = runs_of(lambda r: r["novel"] is not None and r["novel"] >= 0.10 and any(x[2] for x in (r["new_selfcopiers"] or [])))
lost = runs_of(lambda r: r["proc_share"] is not None and r["proc_share"] < 0.01)
transient = sum(1 for r in rows if r["novel"] is not None and r["novel"] >= 0.01)
res = {"run": d, "start": start, "last": steps[-1] if steps else None, "rows": rows,
       "next_transition": trans >= 3, "longest_novel_selfcopier_streak": trans,
       "processive_lost": lost >= 3, "samples_novel_ge_1pct": transient}
json.dump(res, open(f"{d}/cont_scan.json", "w"))
ps = [r["proc_share"] for r in rows if r["proc_share"] is not None]; nv = [r["novel"] for r in rows if r["novel"] is not None]
print(f"{os.path.basename(d)}: {start} -> {res['last']}; next transition: {res['next_transition']} (streak {trans}); "
      f"processive lost: {res['processive_lost']}; processive share first/last {ps[0] if ps else None}/{ps[-1] if ps else None}; "
      f"max novel share {max(nv) if nv else None}; samples novel >= 1%: {transient}; median length first/last "
      f"{rows[0]['median_len'] if rows else None}/{rows[-1]['median_len'] if rows else None}")
