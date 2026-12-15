#!/usr/bin/env python3
"""I-R relation per seed molecule and POINTERS condition, measured in vitro (David, 15 Dec 2026):
which strand R reads at the copy instructions (=), and which molecule's code I is executing.

    irmap.py SMOL_REACT OUTDIR NAME=SEQ ...      (ends with "done")

For each molecule and each of the 81 conditions: the molecule reacted with a copy of itself
(smol-react --self --steptrace --pointers COND, MAXSTEPS 1001, mutation off), RNG seeds 1-5. At
every executed = the trace gives I's side and R's side (1 = the active molecule's own strand, 0 =
the partner's). Over all = of the 5 seeds, the majority (I side, R side):
  same/act   R on the strand I executes, I on the active  (copies its own strand)
  same/pas   both on the partner                          (the passive's code copies the passive)
  other/act  I on the active, R on the partner            (copies the partner)
  other/pas  I on the partner, R on the active            (the passive's code copies the active)
  none       no = executed in any seed (the molecule never copies in this condition)
Toggleable pointers are classified by what happens, not by their starting side: e.g. a seed that
runs ^B early (the original, P16) reads the partner in its R2 conditions; one without ^B (sr4, S16)
reads its own strand.
Writes OUTDIR/irmap_<NAME>.tsv: condition, digits, level, n copy instructions, share of the
majority (I, R) pair, seeds with any =, and counts of each (I, R) pair.
"""
import collections
import itertools
import os
import subprocess
import sys
import tempfile

SEEDS = range(1, 6)
LEVEL = {("1", "1"): "same/act", ("0", "0"): "same/pas", ("1", "0"): "other/act", ("0", "1"): "other/pas"}


def trace(exe, name, seq, cond, seed):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R {name} {seq}\n"); fn = f.name
    try:
        out = subprocess.run([exe, fn, "1001", "--self", "--steptrace", "--seed", str(seed), "--pointers", cond],
                             capture_output=True, text=True, timeout=120).stdout
    finally:
        os.unlink(fn)
    c = collections.Counter()
    for l in out.splitlines():
        f = l.split(" ")
        if len(f) >= 6 and f[0] == "T" and f[2] == "=":
            c[(f[3], f[5])] += 1          # (I side, R side)
    return c


def main():
    exe, outd = sys.argv[1], sys.argv[2]
    os.makedirs(outd, exist_ok=True)
    conds = ["".join(d) for d in itertools.product("012", repeat=4)]
    for a in sys.argv[3:]:
        name, seq = a.split("=", 1)
        with open(os.path.join(outd, f"irmap_{name}.tsv"), "w") as g:
            g.write("condition\tdigits\tlevel\tn_copy\tmajority_share\tseeds_copying\tcounts_IR\n")
            for c in conds:
                tot = collections.Counter(); seeds = 0
                for s in SEEDS:
                    t = trace(exe, name, seq, c, s)
                    tot.update(t); seeds += bool(t)
                n = sum(tot.values())
                if n:
                    (ir, k), = tot.most_common(1)
                    lev, share = LEVEL[ir], k / n
                else:
                    lev, share = "none", 0.0
                nm = f"I{c[0]}R{c[1]}W{c[2]}F{c[3]}"
                g.write(f"{nm}\t{c}\t{lev}\t{n}\t{share:.3f}\t{seeds}\t"
                        + ",".join(f"I{i}R{r}:{v}" for (i, r), v in sorted(tot.items())) + "\n")
        print(f"{name}: done", flush=True)
    print("done")


if __name__ == "__main__":
    main()
