#!/usr/bin/env python3
"""In vitro: for each sequence (world, length, seq), react it with itself under POINTERS 2222
(smol-react --self --steptrace, mutation off, seeds 1-3) and count the counted '=' ops (R before
the end of its strand) by R's strand (own = the active, partner = the passive). Also the founder.

    trace_r.py SMOL_REACT seqs.tsv > trace_r.tsv
"""
import collections, os, subprocess, sys, tempfile
from multiprocessing import Pool
REACT = sys.argv[1]


def one(row):
    w, n, s = row
    c = collections.Counter()
    for seed in (1, 2, 3):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
            f.write(f"R A {s}\n"); path = f.name
        try:
            out = subprocess.run([REACT, path, "2000", "--self", "--steptrace", "--seed", str(seed), "--pointers", "2222"],
                                 capture_output=True, text=True, timeout=120, check=True).stdout.splitlines()
        finally:
            os.unlink(path)
        for l in out:
            p = l.split()
            if len(p) >= 13 and p[0] == "T" and p[2] == "=" and int(p[6]) < int(p[11] if p[5] == "1" else p[12]):
                c["R_own" if p[5] == "1" else "R_partner"] += 1
    return [w, n, str(c["R_own"]), str(c["R_partner"])]


if __name__ == "__main__":
    rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[2]) if l.strip()]
    print("world\tlen\tcopy_ops_R_own\tcopy_ops_R_partner")
    with Pool(10) as pool:
        for r in pool.imap(one, rows):
            print("\t".join(r), flush=True)
