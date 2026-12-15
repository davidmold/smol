#!/usr/bin/env python3
"""Padded sr4 (David, 15 Dec 2026): sr4 plus a run of inert junk letters just before its end tag
(between `%}` and `OYH`, inside the copied part), sized so its copy time matches the original seed
replicator's (231 steps per copy; sr4 173). Junk letters: random (fixed seeds), excluding
B L U O Y H (the tag letters and their complements), so the junk cannot trigger the ?BLU stop test
or pair with the tag.

    padsr4.py SMOL_REACT              draws 1-5: steps per copy (1111, seeds 1-20) for junk lengths
                                      10-30; prints the length per draw closest to 231 (225-237)
    padsr4.py regions                 viable single mutants (robust.py tables, 1111) by region:
                                      core (sr4's first 48 symbols), junk (subs/dels in it, insertions
                                      from its first letter up to the tag), tag (OYH); sr4 and d1-d5
Draw k: random.Random(15122026 + k), 40 letters, the first n used.
"""
import random
import re
import subprocess
import sys

SR4 = "$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH"
ALLOWED = [c for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZ" if c not in "BLUOYH"]


def junk(k, n):
    r = random.Random(15122026 + k)
    return "".join(r.choice(ALLOWED) for _ in range(40))[:n]


def padded(k, n):
    return SR4[:-3] + junk(k, n) + SR4[-3:]


def steps(exe, mols):
    out = subprocess.run(["python3", "selfrep.py", exe, "--seeds", "20", "--conds", "1111"] +
                         [f"{n}={s}" for n, s in mols], capture_output=True, text=True, check=True).stdout
    res, cur = {}, None
    for l in out.splitlines():
        m = re.match(r"^(\S+) len \d+:", l)
        if m:
            cur = m.group(1)
        m = re.search(r"pass (\d+)/20; steps/copy ([0-9.]+)", l)
        if m and cur:
            res[cur] = (int(m.group(1)), float(m.group(2)))
    return res


def regions():
    import csv, gzip
    def reg(kind, pos, j):
        if pos < 48:
            return "core"
        if j and (pos < 48 + j or (kind == "ins" and pos == 48 + j)):
            return "junk"
        return "tag"
    print("mol\tcore\tjunk\ttag\tall")
    for n, p, j in [("sr4", "selfrep/mutants.sr4.1111.tsv.gz", 0)] + \
            [(f"d{k}", f"padsr4/d{k}.1111.tsv.gz", 19) for k in range(1, 6)]:
        d = {}
        with gzip.open(p, "rt") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                d.setdefault(reg(r["kind"], int(r["pos"]), j), []).append(
                    int(r["viable"]) and int(r["intended"]))
        allv = [x for v in d.values() for x in v]
        fmt = lambda v: f"{sum(v) / len(v):.3f} ({len(v)})" if v else "-"
        print(n, *(fmt(d.get(g, [])) for g in ("core", "junk", "tag")), fmt(allv), sep="\t")


if __name__ == "__main__":
    if sys.argv[1] == "regions":
        regions()
        sys.exit()
    exe = sys.argv[1]
    mols = [(f"d{k}n{n}", padded(k, n)) for k in range(1, 6) for n in range(10, 31)]
    res = steps(exe, mols)
    for k in range(1, 6):
        row = [(n, res.get(f"d{k}n{n}", (0, 0))) for n in range(10, 31)]
        ok = [(abs(s - 231), n, p, s) for n, (p, s) in row if 225 <= s <= 237]
        print(f"draw {k} junk {junk(k, 40)}: " + " ".join(f"{n}:{s:.0f}" for n, (p, s) in row))
        if ok:
            d, n, p, s = min(ok)
            print(f"  -> n={n} steps/copy {s:.1f} pass {p}/20: {padded(k, n)}")
        else:
            print("  -> no length in 225-237")
    print("done")
