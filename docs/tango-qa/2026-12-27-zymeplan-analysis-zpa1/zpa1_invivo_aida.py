#!/usr/bin/env python3
"""ZPA Step 1 (Susan Stepney, 27 Dec 2026; exploratory). Runs on aida (plain python3), read-only on the run data.
For each chosen ordered pair (world, side-1 species, side-0 species) in PAIRS.tsv: every product the pair made in
vivo after step FROM (copies.tsv.gz of orig POINTERS 2222, t2b1), summed over steps, with its sequence
(species.tsv.gz).  Usage: zpa1_invivo_aida.py PAIRS.tsv OUT.tsv [FROM=1500000]   (ends with "done")
"""
import gzip, os, sys
from collections import defaultdict
ROOT = os.path.expanduser("~/gpuruns/tango/t2b1")
FROM = int(sys.argv[3]) if len(sys.argv) > 3 else 1500000
pairs = defaultdict(set)
for ln in open(sys.argv[1]):
    w, a, b = ln.split()
    pairs[w].add((a, b))
out = open(sys.argv[2], "w")
out.write("world\tside1\tside0\tproduct\tn\tplaced\tseq\n")
for w, ps in sorted(pairs.items()):
    lay, s = w.split("_")
    d = f"{ROOT}/I2R2W2F2_WORLD{lay[1]}_RND{s}"
    agg = defaultdict(lambda: [0, 0])
    with gzip.open(f"{d}/copies.tsv.gz", "rt") as f:
        for ln in f:
            q = ln.split("\t")
            if int(q[0]) > FROM and (q[1], q[2]) in ps:
                a = agg[(q[1], q[2], q[3])]; a[0] += int(q[4]); a[1] += int(q[6])
    need = {k[2] for k in agg}
    seq = {}
    with gzip.open(f"{d}/species.tsv.gz", "rt") as f:
        for ln in f:
            q = ln.rstrip("\n").split("\t")
            if q[0] in need:
                seq[q[0]] = q[4]
    for (a, b, c), (n, k) in sorted(agg.items()):
        out.write(f"{w}\t{a}\t{b}\t{c}\t{n}\t{k}\t{seq.get(c, '?')}\n")
    print(w, len(agg), flush=True)
out.close()
print("done")
