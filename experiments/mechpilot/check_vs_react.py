#!/usr/bin/env python3
"""Gate: smol-mech's products (kind and length, per seed) equal smol-react's --steptrace products
for the same pairs, seeds and POINTERS, with COMPAT_DELETION 0 (smol-react ties it to --compat).

usage: check_vs_react.py WORLD_DIR PAIRS_TSV SMOL_MECH SMOL_REACT [N]
"""
import gzip, os, re, subprocess, sys, tempfile

world, ptsv, mech, react = sys.argv[1:5]
N = int(sys.argv[5]) if len(sys.argv) > 5 else 200
conf = open(os.path.join(world, "run.conf")).read()
pointers = re.search(r"^POINTERS\s+(\d+)", conf, re.M)
pointers = pointers.group(1) if pointers else "2222"
conf0 = re.sub(r"^COMPAT_DELETION.*$", "COMPAT_DELETION 0", conf, flags=re.M)
pairs = []
with open(ptsv) as f:
    next(f)
    for line in f:
        c = line.split("\t")
        if (c[1], c[2]) not in pairs:
            pairs.append((c[1], c[2]))
        if len(pairs) >= N:
            break
need = {x for p in pairs for x in p}
seqs = {}
with gzip.open(os.path.join(world, "species.tsv.gz"), "rt") as f:
    for line in f:
        c = line.rstrip("\n").split("\t")
        if c[0] in need:
            seqs[c[0]] = c[4]
with tempfile.NamedTemporaryFile("w", suffix=".conf", delete=False) as t:
    t.write(conf0)
    cpath = t.name
inp = "".join(f"{a}_{b} {seqs[a]} {seqs[b]}\n" for a, b in pairs)
out = subprocess.run([mech, cpath, "--seeds", "3"], input=inp, capture_output=True, text=True, timeout=600).stdout
mrows = {}
for line in out.splitlines():
    c = line.split("\t")
    a, b = c[0].split("_")
    mrows[(a, b, int(c[1]))] = c[5] if c[2] == "ok" else None
ok = bad = skipped = 0
for a, b in pairs:
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as t:
        t.write(f"R {a} {seqs[a]}\n")
        if b != a:
            t.write(f"R {b} {seqs[b]}\n")
        name = t.name
    for s in (1, 2, 3):
        r = subprocess.run([react, name, "20000", "--steptrace", "--pointers", pointers, "--seed", str(s)],
                           capture_output=True, text=True, timeout=120).stdout
        mine = mrows[(a, b, s)]
        if mine is None:
            skipped += 1
            continue
        # the block with the logged roles: header names {a, b}, act=a
        blocks = r.split("PAIR ")[1:]
        prods = None
        for bl in blocks:
            h = bl.split("\n", 1)[0].split()
            if h[-1] == f"act={a}" and {h[0], h[1]} == {a, b} and (a == b) == (h[0] == h[1]):
                prods = [ln.split()[1] for ln in bl.splitlines() if ln.startswith("PROD ")]
                break
        if prods is None:
            skipped += 1
            continue
        conv = []
        for p in prods:
            conv.append("A" if p == a else "P" if p == b else ("n" + p[4:-1] if p.startswith("new(") else "?" + p))
        theirs = ",".join(conv) or "-"
        if theirs == mine:
            ok += 1
        else:
            bad += 1
            if bad <= 5:
                print(f"MISMATCH {a} {b} seed {s}: mech {mine} react {theirs}")
    os.unlink(name)
os.unlink(cpath)
print(f"pairs {len(pairs)} reactions: equal {ok}, different {bad}, skipped {skipped}")
