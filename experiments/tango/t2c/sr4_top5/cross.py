#!/usr/bin/env python3
"""Cross-checks on species.tsv (motifs.py): stop-test label vs tail, front length, top long species per world."""
import collections, csv, re, statistics as st
R = [r for r in csv.DictReader(open("species.tsv"), delimiter="\t") if r["long"] == "1"]
CONDS = ["I2R0W2F2", "I2R1W2F2", "I2R2W2F2", "I0R1W2F2"]
print("stop tests vs tail (top long species of each world)")
top = {}
for r in R:
    top.setdefault(r["world"], r)
def lab(r): return "all ?BL" if r["nBLU"] == "0" else "some ?BLU"
def tail(r): return "OYH" if r["OYH"] == "1" else "OY" if r["OY"] == "1" else "other"
for c in CONDS:
    T = [r for r in top.values() if r["cond"] == c]
    print(c, len(T), dict(collections.Counter((lab(r), tail(r)) for r in T)))
print("\ntop long species: = at loop head", {c: dict(collections.Counter(r["neq"] for r in top.values() if r["cond"] == c)) for c in CONDS})
print("by layout", {(c, l): dict(collections.Counter(r["neq"] for r in top.values() if r["cond"] == c and l in r["world"])) for c in CONDS for l in ("WORLD1", "WORLD3")})
print("\ntop long species: n tests", {c: dict(sorted(collections.Counter(int(r["nBLU"]) + int(r["nBL"]) for r in top.values() if r["cond"] == c).items())) for c in CONDS})
for k in ("len", "edit"):
    print("top long species median", k, {c: st.median(int(r[k]) for r in top.values() if r["cond"] == c) for c in CONDS})
print("\nfront opcode run length, median", {c: st.median(len(r["lead"]) for r in R if r["cond"] == c) for c in CONDS}, "sr4", len("$^$?$^$?$$$"))
print("search 1 label (letters before >C)")
for c in CONDS:
    print(c, collections.Counter((re.search(r"([A-Z]*)>C", r["seq"]) or [0, "none"])[1] for r in top.values() if r["cond"] == c).most_common(9))
print("search 2 label (letters before the last = run)")
for c in CONDS:
    print(c, collections.Counter((re.search(r"\$([A-Z]*)=[^$?]*$", r["seq"]) or [0, "none"])[1] for r in top.values() if r["cond"] == c).most_common(9))
print("length >60:", [(r["world"], r["rank"], r["share"], r["seq"]) for r in R if int(r["len"]) > 52])
print("closest to sr4:", [(r["cond"], r["edit"], r["seq"]) for r in sorted(R, key=lambda r: int(r["edit"]))[:4]])
for c in CONDS:
    r = sorted((r for r in top.values() if r["cond"] == c), key=lambda r: -float(r["share"]))[:3]
    print(c, [(x["world"][9:], x["share"], x["edit"], x["seq"]) for x in r])
