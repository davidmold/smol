#!/usr/bin/env python3
"""Parasitism property card (17 Dec 2026): in-vitro reactions in the notation of Stepney &
Hickinbotham (2021). For an unordered pair {a, b} under the world's POINTERS: which ordered
reactions occur (a > b means a is string1: in smol the binding alignment decides, the initiator only
on a tie), and for each its repl1 / repl2 flags, counted over the outputs [A', B'] + L with every
product in L (2021 eqns 29-30; oe_scan.py counts the first product only).

In vitro as in 2021: mutation off, products always kept. One reaction per initiation order, at most
1001 steps (oe_scan's limit), smol-react --compat (MT19937 reseeded before each reaction, so each
reaction is independent and the run is deterministic). 2021 sets the binding probability to 1;
here a pair reacts if its binding probability is > 0.

    invitro.py SMOL_REACT PAIRS.tsv OUT.tsv      PAIRS: ptr TAB a TAB b (a, b sequences)
OUT: ptr a b ab ab_r1 ab_r2 ba ba_r1 ba_r2   (ab = 1 if a > b occurs; ab_r1 = repl1(a > b), i.e.
     more copies of a after it; ab_r2 = repl2(a > b), more copies of b; ba likewise for b > a)
"""
import os, subprocess, sys, tempfile
from multiprocessing import Pool


def one(arg):
    react, ptr, a, b = arg
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R A {a}\nR B {b}\n"); path = f.name
    try:
        out = subprocess.run([react, path, "1001", "--compat", "--steptrace", "--pointers", ptr],
                             capture_output=True, text=True, timeout=300, check=True).stdout
    finally:
        os.unlink(path)
    seq = {"A": a, "B": b}
    flags = {"AB": [0, 0, 0], "BA": [0, 0, 0]}
    cur = None
    for l in out.splitlines():
        if l.startswith("PAIR "):
            q = l.split(); x, y = q[1], q[2]
            cur = None
            if x != y and float(q[3][2:]) > 0:
                act = q[4][4:]
                cur = dict(act=act, pas=y if act == x else x, prods=[])
        elif l.startswith("PROD ") and cur is not None:
            q = l.split(" ", 2); cur["prods"].append(q[2] if len(q) > 2 else "")
        elif l.startswith("END ") and cur is not None:
            q = l.split()
            fa = next(t[4:] for t in q if t.startswith("act=")); fp = next(t[4:] for t in q if t.startswith("pas="))
            outs = [fa, fp] + cur["prods"]
            s1, s2 = seq[cur["act"]], seq[cur["pas"]]
            r1 = sum(o == s1 for o in outs) > (2 if s1 == s2 else 1)
            r2 = sum(o == s2 for o in outs) > (2 if s1 == s2 else 1)
            k = cur["act"] + cur["pas"]
            fl = flags[k]; fl[0] = 1; fl[1] |= r1; fl[2] |= r2
            cur = None
    return (ptr, a, b, *flags["AB"], *flags["BA"])


if __name__ == "__main__":
    react, pin, pout = sys.argv[1:4]
    P = [l.rstrip("\n").split("\t") for l in open(pin) if l.strip()]
    with open(pout, "w") as fo, Pool(int(os.environ.get("JOBS", "11"))) as pool:
        for i, r in enumerate(pool.imap_unordered(one, [(react, *p) for p in P], chunksize=32), 1):
            fo.write("\t".join(map(str, r)) + "\n")
            if i % 20000 == 0:
                print(f"pairs {i}/{len(P)}", flush=True)
    print("done", flush=True)
