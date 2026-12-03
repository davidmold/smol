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
"""
import sys, os, subprocess, collections
SAMPLE = int(os.environ.get("SAMPLE", "1000"))
WIN = 100000

def qnn(run):
    p = os.path.join(run, "popdy001.dat.gz")
    cat = ["zcat", p] if os.path.exists(p) else ["cat", os.path.join(run, "popdy001.dat")]
    awk = subprocess.Popen(["awk", "-F,", f"$1 % {SAMPLE} == 0"], stdin=subprocess.Popen(cat, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout,
                           stdout=subprocess.PIPE, text=True)
    prev = {}; cur = {}; step = None; win = collections.Counter(); mols = {}
    def close(step, cur):
        n = sum(cur.values())
        if n == 0:
            return {}
        p = {s: c / n for s, c in cur.items()}
        d = sum((v - prev.get(s, 0.0)) ** 2 for s, v in p.items() if v > prev.get(s, 0.0))
        win[((step - 1) // WIN + 1) * WIN] += d
        mols[((step - 1) // WIN + 1) * WIN] = n
        return p
    for line in awk.stdout:
        t = line.split(",")
        if len(t) < 3:
            continue
        st = int(t[0])
        if st != step:
            if step is not None:
                prev = close(step, cur)
            step = st; cur = {}
        cur[int(t[1])] = cur.get(int(t[1]), 0) + int(t[2])
    if step is not None and cur:
        close(step, cur)
    with open(os.path.join(run, "qnn.tsv"), "w") as f:
        f.write(f"window_end\tqnn\tmols_at_end\t# sampled every {SAMPLE} steps\n")
        for w in sorted(win):
            f.write(f"{w}\t{win[w]:.6f}\t{mols.get(w, 0)}\n")
    return sum(win.values())

if __name__ == "__main__":
    for run in sys.argv[1:]:
        print(run, f"{qnn(run):.4f}", flush=True)
