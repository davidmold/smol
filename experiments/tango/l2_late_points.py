#!/usr/bin/env python3
"""Arguments for net_family.py: L2 network worlds at their own late window (matched generations).
    l2_late_points.py LANG_DIR LISTFILE      (LISTFILE lines: L2_<lang>:network:<world>=<dir>)
Prints LABEL=DIR@b15,mid,b20@win per world (b = the world's window bounds in l2r3/gen windows.tsv;
mid rounded down to 1000; win = 2% of b20 - b15, rounded to 1000)."""
import os, sys
L, lst = sys.argv[1], sys.argv[2]
W = {}
for l in open(lst):
    lab, d = l.strip().split("=", 1)
    lang = lab.split(":")[0][3:]; w = lab.split(":")[2]
    if lang not in W:
        W[lang] = {}
        for r in open(os.path.join(L, "l2r3/gen", lang, "windows.tsv")).readlines()[1:]:
            k, st, b = r.rstrip("\n").split("\t")
            W[lang][k] = [int(x) for x in b.split(",")] if b else []
    b = W[lang][w]; n = len(b) - 1; t0, t1 = b[n - 5], b[n]
    mid = (t0 + t1) // 2 // 1000 * 1000; win = max(1000, round(0.02 * (t1 - t0) / 1000) * 1000)
    print(f"{lab}={d}@{t0},{mid},{t1}@{win}")
