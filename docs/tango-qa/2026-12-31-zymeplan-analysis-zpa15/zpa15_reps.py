#!/usr/bin/env python3
"""ZPA Step 15 (Susan Stepney, 31 Dec 2026; exploratory): representative reacting pairs for every joint class of
ZPA 14 (data/zpa14_joint.pkl keys), so that each M3 class can be shown by a real reaction and its traced ZymePlan.
Same pass as zpa14_counts.py over the orig 2222 triples; for each key keeps the 5 (strand 1, strand 2) pairs with the
most in vivo products, with the initiations that make the product.
Writes data/zpa15_reps.pkl {key index: [(count, A, B, inis, run)]}.  Usage: zpa15_reps.py  (ends with "done")"""
import csv, os, pickle, sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from zpa13_warning import imark_of  # noqa: E402

D = os.path.join(HERE, "data", "zpa5")

if __name__ == "__main__":
    C = pickle.load(open(os.path.join(HERE, "data", "zpa14_joint.pkl"), "rb"))
    kix = {k: i for i, k in enumerate(C["keys"])}
    del C
    seq = {(r["run"], r["id"]): r["seq"] for r in csv.DictReader(open(os.path.join(D, "orig_species.tsv")),
                                                                     delimiter="\t")}
    res = pickle.load(open(os.path.join(HERE, "data", "zpa9_invitro.pkl"), "rb"))
    print(f"{len(res)} pairs loaded", flush=True)
    cnt = defaultdict(Counter)
    meta = {}
    for n, t in enumerate(csv.DictReader(open(os.path.join(D, "orig_triples.tsv")), delimiter="\t")):
        A, B, P = seq[(t["run"], t["side1"])], seq[(t["run"], t["side0"])], seq[(t["run"], t["product"])]
        out = res.get((A, B), {})
        hit = [(ini, v) for ini, v in sorted(out.items()) if ini in ("A", "B") and P in v["prods"] and v["full"]]
        if not hit:
            continue
        k = (" | ".join(sorted({v["prop"] for _, v in hit})), " | ".join(sorted({v["full"] for _, v in hit})),
             " | ".join(sorted({imark_of(v) for _, v in hit})))
        i = kix[k]
        c = sum(int(x.split(":")[1]) for x in t["bins"].split(",") if x)
        cnt[i][(A, B)] += c
        meta.setdefault((i, A, B), ("".join(ini for ini, _ in hit), t["run"]))
        if n % 200000 == 0:
            print(f"  triple {n}", flush=True)
    out = {i: [(c, A, B) + meta[(i, A, B)] for (A, B), c in cn.most_common(5)] for i, cn in cnt.items()}
    pickle.dump(out, open(os.path.join(HERE, "data", "zpa15_reps.pkl"), "wb"))
    print(f"{len(out)} keys; done")
