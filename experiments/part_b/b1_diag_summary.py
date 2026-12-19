#!/usr/bin/env python3
"""b1_diag_summary.py OUTDIR -> per run: copies of the injected molecule at 10k/50k/100k, symbols
lysed, tank share of its copying, share of molecules at 100k; then the plan's two counts."""
import sys, glob, gzip, os, re, collections
O = sys.argv[1]; rows = []
for d in sorted(glob.glob(f"{O}/*_r[0-9]/")):
    name = os.path.basename(d.rstrip("/"))
    seq, sid = re.search(r"x (\S+) as species (\d+)", open(d.rstrip("/") + ".inject.txt").read()).groups()
    lys = sm = sc = 0.0
    if os.path.exists(f"{d}/energy_sp.tsv"):
        for l in open(f"{d}/energy_sp.tsv"):
            p = l.split("\t")
            if p[1] == sid: sm += float(p[2]); sc += float(p[3]); lys += int(p[4])
    alive = {}; share = 0.0
    for k in (10000, 50000, 100000):
        f = f"{d}/checkpoint_{10000000 + k}.txt.gz"
        if not os.path.exists(f): alive[k] = 0; continue
        L = [l.split() for l in gzip.open(f, "rt")]
        i = next(j for j, l in enumerate(L) if l and l[0] == "MOLS")
        m = [l for l in L[i + 1:i + 1 + int(L[i][1])] if len(l) > 4]
        alive[k] = sum(1 for l in m if l[4] == seq)
        if k == 100000: share = alive[k] / max(len(m), 1)
    ext = "EXTINCT" in open(f"{d}/out.txt").read()
    rows.append((name, alive, lys, sm / max(sm + sc, 1e-9), share, ext))
print(f"{'run':<22}{'@10k':>6}{'@50k':>6}{'@100k':>7}{'lysed':>9}{'tank share':>11}{'share@100k':>11}")
for n, a, ly, ts, sh, ext in rows:
    print(f"{n:<22}{a[10000]:>6}{a[50000]:>6}{a[100000]:>7}{ly:>9.0f}{ts:>11.2f}{sh:>11.3f}" + ("  world extinct" if ext else ""))
pred = [r for r in rows if r[0].startswith("PRED")]; c16 = [r for r in rows if r[0].startswith("C16")]
pv = sum(1 for r in pred if r[1][100000] >= 20); ce = sum(1 for r in c16 if r[4] >= 0.10)
print(f"\nPRED with >= 20 copies at 100k: {pv}/{len(pred)} -> predator {'VIABLE (accessibility)' if pv >= 11 else 'NOT viable (viability)'}")
print(f"C16 at >= 10% of molecules at 100k: {ce}/{len(c16)} -> processive replicator {'ESCAPES' if ce >= 11 else 'resisted'}")
