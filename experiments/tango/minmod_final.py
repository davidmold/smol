#!/usr/bin/env python3
"""Finalists of the minimal-modification search (minmod.py, minmod_gen.py): per candidate and its
start option, the viable conditions (T1 rule, seeds 1-20), the exact-copy rate in every viable
condition (seeds 1-NSEED: min and mean), the steps per copy in 1111 (seed 1), P(bind) self.

    minmod_final.py SMOL_REACT NSEED OPT:NAME=SEQ ...      (ends with "done")
"""
import re
import subprocess
import sys

import minmod as mm

exe, ns = sys.argv[1], int(sys.argv[2])
cands = []
for a in sys.argv[3:]:
    o, rest = a.split(":", 1)
    n, s = rest.split("=", 1)
    cands.append((o, n, s))
print("molecule\tstart\tedit\tlen\tpbind\tof16\tof63\tof81\texact_min\texact_mean\tworst_cond\tsteps_1111\tseq")
for o, n, s in cands:
    v = mm.passes(exe, [(n, s)], o, mm.CONDS, range(1, 21))
    viable = [c for c in mm.CONDS if v[(n, c)][0] > 0 and v[(n, c)][1] >= 15]
    pb = v[(n, "2222")][0]
    ex = mm.passes(exe, [(n, s)], o, viable, range(1, ns + 1)) if viable else {}
    rates = {c: ex[(n, c)][1] / ns for c in viable}
    worst = min(rates, key=rates.get) if rates else None
    path = mm.write([(n, s)])
    out = subprocess.run([exe, path, "20000", "--final", "--self", "--seed", "1", "--pointers", "1111"] + mm.FLAGS[o],
                         capture_output=True, text=True).stdout
    st = re.search(r"steps=(\d+)", out)
    print(f"{n}\t{o}\t{mm.lev(mm.ORIG, s)}\t{len(s)}\t{pb:.3f}\t{len(set(viable) & set(mm.SIMON))}\t"
          f"{len(set(viable) & set(mm.N63))}\t{len(viable)}\t"
          f"{min(rates.values()) if rates else 0:.3f}\t{sum(rates.values()) / len(rates) if rates else 0:.3f}\t"
          f"{mm.name(worst) if worst else '-'}\t{st.group(1) if st else '-'}\t{s}", flush=True)
print("done")
