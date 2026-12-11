#!/usr/bin/env python3
"""b1_qnn.py RUNDIR [RUNDIR ...] -> qnn.tsv in each run: QNN evolutionary activity (Droop &
Hickinbotham 2012; as used in Hickinbotham & Stepney 2015 and Hickinbotham et al. 2016).

  p(i,t) = count of species i / all molecules at sample t
  D(i,t) = (p(i,t) - p(i,t-1))^2 if p rises, else 0        (p(i,t-1) = 0 for a new species)
  A      = sum over species and samples of D(i,t)

Computed from popdy001.dat(.gz) (step,species,count), sampled every SAMPLE steps (default 1000;
the published measure uses every time step, so absolute values are not comparable with theirs,
only between our arms at the same sampling). Written per 100k window (the window's sum), so totals
over any span can be formed. QNN measures selective turnover (sweeps), not the kind of what sweeps.

BOUNDS=b_0,b_1,...,b_n (language search, 11 Dec 2026): sample each window [b_w, b_w+1) 100 times,
every round(window length / 100) to the nearest 100 steps (as tools/lang_readouts.py
sample_steps), and write one row per window (window_end = b_w+1), so generation-matched windows of
different lengths are sampled equally often. Unset: as before (SAMPLE, 100k windows).
"""
import sys, os, subprocess, collections
SAMPLE = int(os.environ.get("SAMPLE", "1000"))
WIN = 100000
BOUNDS = [int(x) for x in os.environ["BOUNDS"].split(",")] if os.environ.get("BOUNDS") else None
if BOUNDS:
    import bisect
    KEEP = set()
    for w in range(len(BOUNDS) - 1):
        st = max(100, int(round((BOUNDS[w + 1] - BOUNDS[w]) / 100 / 100)) * 100)
        KEEP.update(range(BOUNDS[w], BOUNDS[w + 1], st))
    KEEP.add(BOUNDS[-1])

def window_of(step):
    if BOUNDS:
        # a sample belongs to the window it lies in, [b_w, b_w+1); b_n to the last window
        i = min(bisect.bisect_right(BOUNDS, step) - 1, len(BOUNDS) - 2)
        return BOUNDS[i + 1]
    return ((step - 1) // WIN + 1) * WIN

def qnn(run):
    p = os.path.join(run, "popdy001.dat.gz")
    cat = ["zcat", p] if os.path.exists(p) else ["cat", os.path.join(run, "popdy001.dat")]
    filt = "$1 % 100 == 0" if BOUNDS else f"$1 % {SAMPLE} == 0"
    awk = subprocess.Popen(["awk", "-F,", filt], stdin=subprocess.Popen(cat, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout,
                           stdout=subprocess.PIPE, text=True)
    prev = {}; cur = {}; step = None; win = collections.Counter(); mols = {}
    def close(step, cur):
        n = sum(cur.values())
        if n == 0:
            return {}
        p = {s: c / n for s, c in cur.items()}
        d = sum((v - prev.get(s, 0.0)) ** 2 for s, v in p.items() if v > prev.get(s, 0.0))
        win[window_of(step)] += d
        mols[window_of(step)] = n
        return p
    for line in awk.stdout:
        t = line.split(",")
        if len(t) < 3:
            continue
        st = int(t[0])
        if BOUNDS and st not in KEEP:
            continue
        if st != step:
            if step is not None:
                prev = close(step, cur)
            step = st; cur = {}
        cur[int(t[1])] = cur.get(int(t[1]), 0) + int(t[2])
    if step is not None and cur:
        close(step, cur)
    with open(os.path.join(run, "qnn.tsv"), "w") as f:
        how = "100 samples per window (BOUNDS)" if BOUNDS else f"sampled every {SAMPLE} steps"
        f.write(f"window_end\tqnn\tmols_at_end\t# {how}\n")
        for w in sorted(win):
            f.write(f"{w}\t{win[w]:.6f}\t{mols.get(w, 0)}\n")
    return sum(win.values())

if __name__ == "__main__":
    for run in sys.argv[1:]:
        print(run, f"{qnn(run):.4f}", flush=True)
