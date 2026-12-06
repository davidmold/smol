#!/usr/bin/env python3
"""b1ens_summary.py DIR -> B1 ensemble scoring step 1 (B1_ENSEMBLE_PLAN.md): criterion 1 per run, survival, end state."""
import sys, glob, os, statistics as st
D = sys.argv[1]; rows = {}
for d in sorted(glob.glob(f"{D}/s*/")):
    L = [l.rstrip("\n").split("\t") for l in open(d + "census.tsv")]
    H = {h: i for i, h in enumerate(L[0])}; R = L[1:]
    last = open(d + "out.txt").read().strip().split("\n")[-1]
    ext = int(last.split()[-1]) if last.startswith("EXTINCT") else None
    best = run = 0; prev = None; maxf4 = maxcl = maxls = 0.0; f3 = 0.0
    for r in R:
        step = int(r[0]); f4 = float(r[H["F4"]])
        maxf4 = max(maxf4, f4); maxcl = max(maxcl, float(r[H["F4cloud"]])); maxls = max(maxls, float(r[H["lysis_share"]])); f3 = max(f3, float(r[H["F3"]]))
        run = run + 1 if f4 >= 0.05 and prev is not None and step - prev == 100000 and run > 0 else (1 if f4 >= 0.05 else 0)
        prev = step; best = max(best, run)
    rows[os.path.basename(d.rstrip("/"))] = dict(ext=ext, crit1=best >= 3, longest=best, maxf4=maxf4, maxcl=maxcl, maxls=maxls, f3=f3, end=R[-1] if R else None, H=H)
n = len(rows); alive2 = sum(1 for r in rows.values() if r["ext"] is None or r["ext"] > 2000000); alive10 = sum(1 for r in rows.values() if r["ext"] is None)
print(f"runs {n}; alive at 2M {alive2}; alive at 10M {alive10}")
c1 = [k for k, r in rows.items() if r["crit1"]]
print(f"criterion 1 (F4 >= 5% for >= 3 consecutive windows): {len(c1)} runs {c1}")
print(f"runs with any F4 window >= 5%: {sum(1 for r in rows.values() if r['maxf4'] >= 0.05)}; any F4cloud >= 5%: {sum(1 for r in rows.values() if r['maxcl'] >= 0.05)}; any F3 (processive) > 0: {sum(1 for r in rows.values() if r['f3'] > 0)}")
al = [r for r in rows.values() if r["ext"] is None and r["end"]]
if al:
    H = al[0]["H"]; m = lambda k: st.median(float(r["end"][H[k]]) for r in al)
    print(f"alive at 10M, medians: occupancy {m('occupancy'):.2f}, length {m('medlen'):.0f}, F0 {m('F0'):.2f}, NS {m('NS'):.2f}, small {m('small'):.2f}, lysis share {m('lysis_share'):.4f}")
print("\nper run with any F4 or F4cloud >= 5% (longest F4 run of windows, max F4, max F4cloud, max lysis share):")
for k, r in rows.items():
    if r["maxf4"] >= 0.05 or r["maxcl"] >= 0.05:
        print(f"  {k}: longest {r['longest']}, max F4 {r['maxf4']:.3f}, max F4cloud {r['maxcl']:.3f}, max lysis share {r['maxls']:.2f}, {'alive at 10M' if r['ext'] is None else 'extinct at ' + str(r['ext'])}")
