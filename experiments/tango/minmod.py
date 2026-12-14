#!/usr/bin/env python3
"""Two to Tango: minimal modifications of the original seed replicator that self-copy in many
POINTERS conditions (CPU, smol-react only; no arena runs). David, 14 Dec 2026.

For each candidate (a sequence and a start option), against a copy of itself (smol-react --self
--final, mutation off), in each of the 81 conditions: passes per seed 1-20 under the T1 rule
(screen.py: P(bind) > 0, the reaction ends, an exact copy among the products, more than 2 exact
molecules among the products and the two final molecules); viable = >= 15 of 20.

Start options (applied in every condition; WEND / FEND act only where W / F is fixed):
  plain, wend, fend, wend+fend: as in the T1 screen (existing switches);
  zero, zero+wend, ...: SCRATCH PROTOTYPE `--zero` (every pointer starts at position 0 of its
  strand), only in the smol-react of the pzero-scratch worktree; not in main.

Reported per candidate: edit distance from the original seed (Levenshtein), length, P(bind)
self (2222), viable conditions of Simon's 16 (digits 1/2), of the 63 (81 minus the 18 with I and F
fixed on opposite strands), of 81; and on request the exact-copy rate over 200 seeds in 1111 and
2222.

    minmod.py SMOL_REACT screen OUT.tsv OPT NAME=SEQ...     (one row per candidate x condition)
    minmod.py SMOL_REACT exact OPT COND NSEEDS NAME=SEQ...
"""
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

ORIG = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB"
CONDS = [f"{i}{r}{w}{f}" for i in "012" for r in "012" for w in "012" for f in "012"]
SIMON = [c for c in CONDS if set(c) <= {"1", "2"}]
OPP = {c for c in CONDS if {c[0], c[3]} == {"0", "1"}}
N63 = [c for c in CONDS if c not in OPP]
HEAD = re.compile(r"^(\S+)\s+initiates with (\S+)\s+P\(bind\)=([0-9.]+)\s+copier=\S+\s+copied=\S+\s+steps=(\d+)\s+(.*)$")
FLAGS = {"plain": [], "wend": ["--wend"], "fend": ["--fend"], "wend+fend": ["--wend", "--fend"],
         "zero": ["--zero"], "zero+wend": ["--zero", "--wend"], "zero+fend": ["--zero", "--fend"],
         "zero+wend+fend": ["--zero", "--wend", "--fend"]}


def name(c):
    return f"I{c[0]}R{c[1]}W{c[2]}F{c[3]}"


def lev(a, b):
    d = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        p, d[0] = d[0], i
        for j, y in enumerate(b, 1):
            p, d[j] = d[j], min(d[j] + 1, d[j - 1] + 1, p + (x != y))
    return d[-1]


def parse(text):
    out, cur = [], None
    for l in text.splitlines():
        m = HEAD.match(l)
        if m:
            cur = [m.group(1), float(m.group(3)), int(m.group(4)), m.group(5).strip(), [], "", ""]
            out.append(cur)
            continue
        s = l.strip()
        if cur and s.startswith("-> product"):
            cur[4].append(s.split()[-1])
        elif cur and s.startswith("final act="):
            f = re.match(r"final act=(\S+) pas=(\S+)", s)
            cur[5], cur[6] = f.group(1), f.group(2)
    return out


def passed(r, x):
    _, pb, _, end, prods, fa, fp = r
    exact = sum(1 for p in prods if p == x)
    return pb > 0 and not end.startswith("ran out") and exact > 0 and exact + (fa == x) + (fp == x) > 2


def react(exe, path, cond, opt, seed):
    a = [exe, path, "20000", "--final", "--self", "--seed", str(seed), "--pointers", cond] + FLAGS[opt]
    return parse(subprocess.run(a, capture_output=True, text=True, check=True).stdout)


def write(mols):
    fd, p = tempfile.mkstemp(suffix=".txt")
    with os.fdopen(fd, "w") as f:
        for n, s in mols:
            f.write(f"R {n} {s}\n")
    return p


def passes(exe, mols, opt, conds, seeds):
    """{(name, cond): (pbind, passes)}"""
    path = write(mols)
    jobs = [(c, s) for c in conds for s in seeds]
    with ThreadPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
        res = list(ex.map(lambda j: (j[0], react(exe, path, j[0], opt, j[1])), jobs))
    os.unlink(path)
    seq = dict(mols)
    out = {}
    for c, rs in res:
        for r in rs:
            pb, n = out.get((r[0], c), (r[1], 0))
            out[(r[0], c)] = (pb, n + passed(r, seq[r[0]]))
    return out


def screen(exe, outp, opt, mols):
    res = passes(exe, mols, opt, CONDS, range(1, 21))
    with open(outp, "w") as f:
        f.write("molecule\tstart\tcondition\tpbind\tpasses\tviable\n")
        for n, _ in mols:
            for c in CONDS:
                pb, k = res[(n, c)]
                f.write(f"{n}\t{opt}\t{name(c)}\t{pb:.3f}\t{k}\t{int(pb > 0 and k >= 15)}\n")
    print("molecule\tstart\tedit\tlen\tpbind_2222\tof16\tof63\tof81\tmissing_of_63")
    for n, s in mols:
        v = {c for c in CONDS if res[(n, c)][0] > 0 and res[(n, c)][1] >= 15}
        miss = " ".join(name(c) for c in N63 if c not in v)
        print(f"{n}\t{opt}\t{lev(ORIG, s)}\t{len(s)}\t{res[(n, '2222')][0]:.3f}\t{len(v & set(SIMON))}\t"
              f"{len(v & set(N63))}\t{len(v)}\t{miss}", flush=True)


def exact(exe, opt, cond, nseeds, mols):
    res = passes(exe, mols, opt, [cond], range(1, nseeds + 1))
    for n, _ in mols:
        print(f"{n}\t{opt}\t{name(cond)}\texact {res[(n, cond)][1]}/{nseeds}")


if __name__ == "__main__":
    exe, mode = sys.argv[1:3]
    if mode == "screen":
        outp, opt = sys.argv[3:5]
        screen(exe, outp, opt, [tuple(a.split("=", 1)) for a in sys.argv[5:]])
    elif mode == "exact":
        opt, cond, ns = sys.argv[3], sys.argv[4], int(sys.argv[5])
        exact(exe, opt, cond, ns, [tuple(a.split("=", 1)) for a in sys.argv[6:]])
    print("done")
