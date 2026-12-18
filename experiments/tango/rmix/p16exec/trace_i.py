#!/usr/bin/env python3
"""P16 I2R0W2F2 (18 Dec 2026, exploratory): in-vitro check of where I was during copying, for the
arena pairs listed by p16exec.py (active carries ^A, or the arena copies had I off the active).

smol-react --steptrace --pointers 2022 (I R W F of I2R0W2F2), mutation off, seeds 1-3; the reaction
used is the one whose active is the arena's active. Per seed: I moves between strands (each counted by
the op that ran just before: '^' = a toggle, which is ^A for I; '>' = a move of I to F), and the strand
I was on at each counted '=' (one that reads a symbol: R before the end of its strand).
Trace columns: T step op Iside Ipos Rside Rpos Wside Wpos Fside Fpos len1 len0; side 1 = the active's
own strand, 0 = the partner's.

    trace_i.py SMOL_REACT acarry_pairs.tsv > trace_i.tsv
"""
import collections, os, subprocess, sys, tempfile
from multiprocessing import Pool

REACT = sys.argv[1]


def one(row):
    w, carry, A, P = row[:4]
    tog = collections.Counter(); eq = collections.Counter(); seeds_bound = 0
    for seed in (1, 2, 3):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
            f.write(f"R A {A}\n" + ("" if A == P else f"R P {P}\n")); path = f.name
        try:
            out = subprocess.run([REACT, path, "2000", "--steptrace", "--seed", str(seed), "--pointers", "2022"]
                                 + (["--self"] if A == P else []),
                                 capture_output=True, text=True, timeout=120, check=True).stdout.splitlines()
        finally:
            os.unlink(path)
        cur = False; prev = None
        for l in out:
            p = l.split()
            if not p:
                continue
            if p[0] == "PAIR":
                cur = "act=A" in l and sorted(p[1:3]) == sorted(["A", "A" if A == P else "P"])
                seeds_bound += cur; prev = None
                continue
            if not cur or p[0] != "T":
                continue
            t = dict(op=p[2], I=p[3], R=(p[5], int(p[6])), len={"1": int(p[11]), "0": int(p[12])})
            if prev is not None and t["I"] != prev["I"]:
                tog[{"^": "toggle", ">": "move"}.get(prev["op"], "other:" + prev["op"]) + ("->partner" if t["I"] == "0" else "->own")] += 1
            if t["op"] == "=" and t["R"][1] < t["len"][t["R"][0]]:
                eq["own" if t["I"] == "1" else "partner"] += 1
            prev = t
    return row + [str(seeds_bound), ";".join(f"{k}:{v}" for k, v in sorted(tog.items())) or "none",
                  ";".join(f"{k}:{v}" for k, v in sorted(eq.items())) or "none"]


if __name__ == "__main__":
    rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[2])][1:]
    print("world\tact_carries_A\tact_seq\tpas_seq\texact_I_a\texact_I_p\texact_I_m\texact_I_-\tseeds_active\tI_strand_changes\tcopy_ops_by_I_strand")
    with Pool(10) as pool:
        for r in pool.imap(one, rows, chunksize=2):
            print("\t".join(r), flush=True)
    print("done", file=sys.stderr)
