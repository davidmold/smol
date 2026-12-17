#!/usr/bin/env python3
"""Exploratory (17 Dec 2026): class each (cond, active, passive, product) of c3cut.py pairs as a real
copy or a cut release, in vitro, as the rmix probe defines them.

smol-react --steptrace with the condition's POINTERS (I R W F digits of the condition name), mutation
off, seeds 1-3; the reaction used is the one whose active is the arena's active (both orders are
run; a self pair uses --self). In each, every product equal to the arena product is checked: each of
its symbols must have been written by a counted '=' in this reaction (writes mapped through W's
positions and the '%' cut at F, as trace.py). Per seed: copy (fully written), cut (some or all not
written) or none (the product was not made, or the arena's active was never active). Over seeds:
cut if every seed that made it says cut, copy if every one says copy, mixed if both, none if no
seed made it. Only 'cut' is dropped by c3cut.py shares.

    c3classify.py SMOL_REACT pairs.tsv > classes.tsv     (cond act pas prod copies class seeds)
"""
import os, subprocess, sys, tempfile
from multiprocessing import Pool

REACT = sys.argv[1]


def reactions(lines):
    """split smol-react output into (pair line, T rows, products)"""
    out = []; cur = None
    for l in lines:
        p = l.split()
        if not p:
            continue
        if p[0] == "PAIR":
            cur = [l, [], []]; out.append(cur)
        elif cur is None:
            continue
        elif p[0] == "T":
            cur[1].append(dict(op=p[2], R=(p[5], int(p[6])), W=(p[7], int(p[8])), F=(p[9], int(p[10])),
                               len={"1": int(p[11]), "0": int(p[12])}))
        elif p[0] == "PROD":
            cur[2].append((len(cur[1]), p[2] if len(p) > 2 else ""))
    return out


def written(T, prods, X):
    """per product equal to X: True if every symbol was written in this reaction"""
    res = []; last = 0; write = set()
    for at, prod in prods:
        seg = T[last:at]; last = at
        for t in seg:
            if t["op"] == "=" and t["R"][1] < t["len"][t["R"][0]]:
                write.add(t["W"])
        cuts = [t for t in seg if t["op"] == "%"]
        if not cuts:
            continue
        cs, cf = cuts[-1]["F"]
        if prod == X:
            res.append(all((cs, cf + j) in write for j in range(len(prod))))
        write = {w for w in write if not (w[0] == cs and w[1] >= cf)}
    return res


def one(row):
    cond, A, P, X = row[:4]
    ptr = cond[1] + cond[3] + cond[5] + cond[7]
    per = []
    for seed in (1, 2, 3):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
            f.write(f"R A {A}\n" + ("" if A == P else f"R P {P}\n")); path = f.name
        try:
            out = subprocess.run([REACT, path, "2000", "--steptrace", "--seed", str(seed), "--pointers", ptr]
                                 + (["--self"] if A == P else []),
                                 capture_output=True, text=True, timeout=120, check=True).stdout.splitlines()
        finally:
            os.unlink(path)
        w = []
        for pair, T, prods in reactions(out):
            names = pair.split()[1:3]
            if sorted(names) != sorted(["A", "A" if A == P else "P"]) or "act=A" not in pair:
                continue
            w += written(T, prods, X)
        per.append("copy" if w and all(w) else ("cut" if w and not any(w) else ("mixed" if w else "none")))
    made = [c for c in per if c != "none"]
    cls = "none" if not made else (made[0] if len(set(made)) == 1 else "mixed")
    return row + [cls, "/".join(per)]


if __name__ == "__main__":
    rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[2])][1:]
    print("cond\tact\tpas\tprod\tcopies\tclass\tseeds")
    with Pool(10) as pool:
        for i, r in enumerate(pool.imap(one, rows, chunksize=4), 1):
            print("\t".join(r), flush=True)
            if i % 500 == 0:
                print(f"{i}/{len(rows)}", file=sys.stderr, flush=True)
    print("done", file=sys.stderr)
