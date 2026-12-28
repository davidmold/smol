#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). For each target (founder, signature), the in vivo run pair
with most products of that signature (data/zpa5/FD_triplesig.tsv), re-run in vitro (zpa1_explore.run, seed 1), with
its actions. Writes data/zpa5_examples.json.   Usage: zpa5_examples.py   (ends with "done")"""
import csv, json, os, sys
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa1_explore as E, srl, srl2_decompile as SDc, zpa5_signature as G  # noqa: E401,E402
D = os.path.join(HERE, "data", "zpa5")
TARGETS = [
    ("orig", "cut A@start"), ("orig", "cut B@start"), ("orig", "cut A@mid"),
    ("orig", "wr B[start..mid 1]->A.last ; wr A[start..end]->B.end ; cut B@oldend"),
    ("orig", "wr B[start..mid 1]->A.last ; wr A[start..end]->B.last ; cut B@incopy"),
    ("orig", "wr A[start..end]->B.end ; cut B@oldend"),
    ("orig", "cut A@mid ; wr B[start..end]->A.end"),
    ("sr4", "wr A[start..end]->A.end ; cut A@oldend"),
    ("sr4", "wr A[start..end+]->A.end ; cut A@oldend"),
    ("sr4", "wr A[start..end]->A.last ; cut A@incopy"),
    ("sr4", "wr A[bind..end]->A.end ; cut A@oldend"),
    ("pi1", "wr A[start..end]->A.mid ; cut A@incopy"),
    ("pi1", "wr A[start..end]->A.end ; cut A@mid"),
    ("sr4", "cut A@mid ; wr A[start..end]->A.end"),
    ("pi1", "wr A[start..end]->A.end ; cut A@oldend"),
    ("P16", "wr A[start..end]->A.end ; cut A@oldend"),
    ("S16", "wr A[start..end]->A.end ; cut A@oldend"),
    ("padsr4", "wr A[start..end]->A.end ; cut A@oldend"),
]
out = []
cache = {}
for fd, sig in TARGETS:
    if fd not in cache:
        seq = {(r["run"], r["id"]): r["seq"] for r in csv.DictReader(open(os.path.join(D, f"{fd}_species.tsv")),
                                                                       delimiter="\t")}
        n = defaultdict(int)
        for r in csv.DictReader(open(os.path.join(D, f"{fd}_triplesig.tsv")), delimiter="\t"):
            n[(r["signature"], r["run"], r["side1"], r["side0"])] += int(r["n"])
        cache[fd] = seq, n
    seq, n = cache[fd]
    cand = sorted(((v, k) for k, v in n.items() if k[0] == sig), reverse=True)
    if not cand:
        print("none", fd, sig); continue
    v, (_, run, a, b) = cand[0]
    A, B = seq[(run, a)], seq[(run, b)]
    res = E.run(A, B, 1)
    for ini, (blk, al) in res.items():
        bind, bindend = SDc.site(*al)
        acts, _ = srl.trace_actions(A, B, blk["rows"], bind[1], bind[0])
        sg = G.signature(A, B, acts, bind)
        if sg != sig:
            continue
        S = {1: A, 0: B}
        if ini == "B":
            pass
        rec = dict(founder=fd, signature=sig, run=run, side1=a, side0=b, n=v, initiator=ini, A=A, B=B,
                   bind=bind, bindend=bindend, outcome=list(E.outcome(blk)), p=blk["p"], prods=[x for x in blk["prods"]],
                   acts=[dict({k: x for k, x in q.items() if k not in ("w", "start")}, n=len(q.get("w", "")) if q["kind"] == "wr" else None) for q in acts], steps=len(blk["rows"]))
        out.append(rec)
        print(f"{fd:6s} {run} {a}/{b} n={v} ini {ini} |A|={len(A)} |B|={len(B)} bind={bind} end={bindend} "
              f"p={blk['p']:.3f} steps={len(blk['rows'])}\n   {sig}\n   acts {rec['acts']}\n   prods {[len(x) for x in blk['prods']]}")
        break
    else:
        print("no initiation reproduces", fd, sig, run, a, b)
json.dump(out, open(os.path.join(HERE, "data", "zpa5_examples.json"), "w"), indent=1)
print("done")
