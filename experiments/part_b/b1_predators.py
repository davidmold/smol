#!/usr/bin/env python3
"""b1_predators.py RUN STEP -> species whose copying in the 100k window ending at STEP was >= 50% funded from lysis (top 12 by molecules), and the commonest species, with sequences."""
import sys, gzip, collections
sys.path.insert(0, "/home/davidmold/smol-src/experiments")
import b1_census as C
run = sys.argv[1]; step = int(sys.argv[2])
cfg, sp, lens, e = C.read_ckpt(f"{run}/checkpoint_{step}.txt.gz")
w = C.energy_windows(run)[step]
pred = {s: v for s, v in w.items() if v[2] > 0 and v[0] + v[1] > 0 and v[0] / (v[0] + v[1]) >= 0.5}
top = sorted(((sp.get(s, 0), s) for s in pred), reverse=True)[:12]
prey = sp.most_common(5)
seqs = C.species_seqs(run, {s for _, s in top} | {s for s, _ in prey})
print("predators (molecules, tank share, lysed/100k, seq):")
for n, s in top:
    v = pred[s]; print(n, round(v[0] / (v[0] + v[1]), 2), v[2], seqs.get(s))
print("commonest species (molecules, tank share, seq):")
for s, n in prey:
    v = w.get(s, [0, 0, 0]); ts = v[0] / (v[0] + v[1]) if v[0] + v[1] else 0
    print(n, round(ts, 2), v[2], seqs.get(s))
