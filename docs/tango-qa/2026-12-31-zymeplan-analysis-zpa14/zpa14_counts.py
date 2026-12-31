#!/usr/bin/env python3
"""ZPA Step 14 (Susan Stepney, 31 Dec 2026; exploratory): product counts per orig 2222 run and 50k bin for the joint
class (property signature, full signature, where Î goes) of every triple with an in vivo product, so that any
pooling of signatures can be built by summing columns. Classification as zpa13_warning.py (ZPA 9's in vitro re-runs,
both initiations, joined over the initiations that make the product). Writes data/zpa14_joint.pkl:
  runs, keys [(prop, full, imark) with raw JSON paths, "|"-joined], M (runs x 40 bins x keys), unsigned, total.
Usage: zpa14_counts.py  (ends with "done")"""
import csv, json, os, pickle, sys
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from zpa13_warning import imark_of  # noqa: E402

D = os.path.join(HERE, "data", "zpa5")
NB = 40

if __name__ == "__main__":
    seq = {(r["run"], r["id"]): r["seq"] for r in csv.DictReader(open(os.path.join(D, "orig_species.tsv")),
                                                                     delimiter="\t")}
    res = pickle.load(open(os.path.join(HERE, "data", "zpa9_invitro.pkl"), "rb"))
    print(f"{len(res)} pairs loaded", flush=True)
    keys, acc, unsigned, total = {}, defaultdict(Counter), defaultdict(Counter), Counter()
    for n, t in enumerate(csv.DictReader(open(os.path.join(D, "orig_triples.tsv")), delimiter="\t")):
        run = t["run"]
        bins = [tuple(map(int, x.split(":"))) for x in t["bins"].split(",") if x]
        A, B, P = seq[(run, t["side1"])], seq[(run, t["side0"])], seq[(run, t["product"])]
        out = res.get((A, B), {})
        hit = [v for ini, v in sorted(out.items()) if ini in ("A", "B") and P in v["prods"] and v["full"]]
        for b, c in bins:
            total[(run, b)] += c
        if not hit:
            for b, c in bins:
                unsigned[run][b] += c
            continue
        k = (" | ".join(sorted({v["prop"] for v in hit})), " | ".join(sorted({v["full"] for v in hit})),
             " | ".join(sorted({imark_of(v) for v in hit})))
        i = keys.setdefault(k, len(keys))
        for b, c in bins:
            acc[(run, b)][i] += c
        if n % 200000 == 0:
            print(f"  triple {n}", flush=True)
    del res
    runs = sorted({r for r, _ in total})
    M = np.zeros((len(runs), NB, len(keys)))
    for (r, b), c in acc.items():
        for k, v in c.items():
            M[runs.index(r), b, k] = v
    kl = [None] * len(keys)
    for k, i in keys.items():
        kl[i] = k
    pickle.dump(dict(runs=runs, keys=kl, M=M,
                     unsigned=np.array([[unsigned[r][b] for b in range(NB)] for r in runs]),
                     total=np.array([[total[(r, b)] for b in range(NB)] for r in runs])),
                open(os.path.join(HERE, "data", "zpa14_joint.pkl"), "wb"))
    print(f"{len(kl)} joint classes; done")
