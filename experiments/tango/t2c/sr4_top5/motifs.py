#!/usr/bin/env python3
"""Exploratory (21 Dec 2026): sr4's parts in the top-5 late species (extract.py's top5.tsv).
Writes species.tsv (one row per world x species) and prints per-condition tables.

sr4 = $^$?$^$? | $$$BLU | >C | $=  ?BLU> x4 | $$BLU | === | %} | OYH
Species shorter than 25 symbols ("short") have no room for the copy program: counted apart; the motif
tables are over the long ones. 'worlds' = worlds with at least half of their long top-5 species positive.
"""
import collections, csv, re, statistics as st
SR4 = "$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH"
CONDS = ["I2R0W2F2", "I2R1W2F2", "I2R2W2F2", "I0R1W2F2"]
OPS = "$^?>=%}"


def lev(a, b):
    p = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        q = [i]
        for j, y in enumerate(b, 1):
            q.append(min(p[j] + 1, q[-1] + 1, p[j - 1] + (x != y)))
        p = q
    return p[-1]


def feats(s):
    lead = re.match(r"[$^?]*", s).group(0)
    f = {"len": len(s), "edit": lev(s, SR4), "lead": lead,
         "front8": s.startswith("$^$?$^$?"), "front4": s.startswith("$^$?"), "front4in8": "$^$?" in s[:8],
         "frontops": len(lead) >= 3,
         "nBLU": s.count("?BLU"), "nBL": len(re.findall(r"\?BL(?!U)", s)),
         ">C": ">C" in s, ">C$=": bool(re.search(r">C\$=", s))}
    m = re.search(r"(=+)[A-Z]?\?", s)
    f["loop"] = bool(re.search(r"=[A-Z]?\?[A-Z]*>", s))
    f["neq"] = len(m.group(1)) if m else 0
    f["ntests"] = f["nBLU"] + f["nBL"]
    f["ngate"] = len(re.findall(r"\?[A-Z]*>", s))
    f["%}"] = "%}" in s
    f["%"] = "%" in s
    f["tail===%}OYH"] = s.endswith("===%}OYH")
    f["===%"] = "===%" in s
    f["OYH"], f["OY"] = s.endswith("OYH"), s.endswith("OY")
    return f


def opgrams(s, n):
    return {s[i:i + n] for i in range(len(s) - n + 1) if all(c in OPS for c in s[i:i + n])}


def modgrams(s):  # opcode + pointer letter (A = I, B = R, C = W): moves and toggles
    return set(re.findall(r"[>^][ABC]", s))


rows = [r for r in csv.DictReader(open("top5.tsv"), delimiter="\t")]
for r in rows:
    r.update(feats(r["seq"])); r["long"] = r["len"] >= 25
with open("species.tsv", "w") as o:
    ks = ["world", "cond", "rank", "species", "share", "len", "edit", "long", "lead", "front8", "front4", "front4in8", "frontops",
          "nBLU", "nBL", "ngate", ">C", ">C$=", "loop", "neq", "%", "%}", "===%", "tail===%}OYH", "OYH", "OY", "seq"]
    o.write("\t".join(ks) + "\n")
    for r in rows:
        o.write("\t".join(str(int(r[k]) if isinstance(r[k], bool) else r[k]) for k in ks) + "\n")


def med(v):
    q = st.quantiles(v, n=4); return f"{st.median(v):g} [{q[0]:g}-{q[2]:g}] ({min(v)}-{max(v)})"


def tab(name, fn):
    out = []
    for c in CONDS:
        L = [r for r in rows if r["cond"] == c and r["long"]]
        W = collections.defaultdict(list)
        for r in L:
            W[r["world"]].append(bool(fn(r)))
        out.append(f"{100 * sum(bool(fn(r)) for r in L) / len(L):.0f}% ({sum(2 * sum(v) >= len(v) for v in W.values())}/{len(W)})")
    print(name + "\t" + "\t".join(out))


print("measure\t" + "\t".join(CONDS))
for lab, sel in (("entries (long/short)", None),):
    print(lab + "\t" + "\t".join(f"{sum(r['cond'] == c and r['long'] for r in rows)}/{sum(r['cond'] == c and not r['long'] for r in rows)}" for c in CONDS))
print("top-1 short, worlds\t" + "\t".join(str(sum(r["cond"] == c and r["rank"] == "1" and not r["long"] for r in rows)) for c in CONDS))
print("exact sr4\t" + "\t".join(str(sum(r["cond"] == c and r["seq"] == SR4 for r in rows)) for c in CONDS))
print("top-5 share of molecules, median over worlds\t" + "\t".join(f"{st.median(sum(float(r['share']) for r in rows if r['world'] == w) for w in {r['world'] for r in rows if r['cond'] == c}):.2f}" for c in CONDS))
for k in ("len", "edit", "nBLU", "nBL", "ntests", "ngate", "neq"):
    print(k + "\t" + "\t".join(med([r[k] for r in rows if r["cond"] == c and r["long"]]) for c in CONDS))
print("\n% of long species (worlds with at least half)")
for lab, fn in [("$^$?$^$? at start", lambda r: r["front8"]), ("$^$? at start", lambda r: r["front4"]), ("$^$? within first 8", lambda r: r["front4in8"]),
                ("starts with >=3 of $^?", lambda r: r["frontops"]), ("first opcode run has ^", lambda r: "^" in r["lead"]),
                (">C", lambda r: r[">C"]), (">C$=", lambda r: r[">C$="]), ("loop =?..>", lambda r: r["loop"]),
                ("4+ ?BL(U)", lambda r: r["ntests"] >= 4), ("4+ ?BLU", lambda r: r["nBLU"] >= 4), ("no ?BLU", lambda r: r["nBLU"] == 0), ("mostly ?BL", lambda r: r["nBL"] > r["nBLU"]),
                ("%", lambda r: r["%"]), ("%}", lambda r: r["%}"]), ("===%", lambda r: r["===%"]), ("ends ===%}OYH", lambda r: r["tail===%}OYH"]),
                ("ends OYH", lambda r: r["OYH"]), ("ends OY", lambda r: r["OY"]),
                ("1 = at loop head", lambda r: r["neq"] == 1), ("2 =", lambda r: r["neq"] == 2), ("3+ =", lambda r: r["neq"] >= 3)]:
    tab(lab, fn)
print("\nnew contiguous opcode strings (not in sr4), worlds with it in >=1 long top-5 species")
base = {n: opgrams(SR4, n) for n in (2, 3, 4)}
for n in (2, 3, 4):
    C = {c: collections.Counter() for c in CONDS}
    seen = collections.defaultdict(set)
    for r in rows:
        if r["long"]:
            seen[r["cond"], r["world"]] |= opgrams(r["seq"], n) - base[n]
    for (c, w), g in seen.items():
        C[c].update(g)
    allg = sorted(set().union(*C.values()), key=lambda g: -sum(C[c][g] for c in CONDS))
    for g in allg[:14 if n < 4 else 10]:
        print(f"{g}\t" + "\t".join(str(C[c][g]) for c in CONDS))
print("\nopcode + A/B/C, worlds")
C = {c: collections.Counter() for c in CONDS}; seen = collections.defaultdict(set)
for r in rows:
    if r["long"]:
        seen[r["cond"], r["world"]] |= modgrams(r["seq"])
for (c, w), g in seen.items():
    C[c].update(g)
for g in (">A", ">B", ">C", "^A", "^B", "^C"):
    print(f"{g}\t" + "\t".join(str(C[c][g]) for c in CONDS))
print("\nopcode counts per long species, median (sr4 in brackets)")
for o_ in OPS:
    print(f"{o_} ({SR4.count(o_)})\t" + "\t".join(f"{st.mean(r['seq'].count(o_) for r in rows if r['cond'] == c and r['long']):.1f}" for c in CONDS))
print("\ncommonest leads (species)")
for c in CONDS:
    print(c, collections.Counter(r["lead"] for r in rows if r["cond"] == c and r["long"]).most_common(8))
print("\nshort species, by condition")
for c in CONDS:
    print(c, [(r["world"][9:], r["rank"], r["share"], r["seq"]) for r in rows if r["cond"] == c and not r["long"]])
