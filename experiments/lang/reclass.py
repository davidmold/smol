#!/usr/bin/env python3
"""L2 regimes under T2's rule (David, 14 Dec 2026: both experiments use the same rules).

    reclass.py [MODE ...]      (MODE gen (default) and/or steps; writes ~/gpuruns/lang/regime2/<mode>/<code>.tsv,
                                prints a summary; ends with "done")

Rule (as t2_analysis.py, changed there 14 Dec 2026 after Gemini's review):
  replicator  >= 50% of the late A_w molecules belong to viable species (ab.tsv viable_share:
              lang_readouts' abundance-weighted share over the late windows, smol-screen --viability
              in the world's language) -- was: the single most abundant late species is viable;
  network     not replicator, exact-copy share of births >= 0.5, and >= 50% of the copies of
              abundant species made by an abundant species of another family (classify.py's
              cross share, regime/<code>.tsv; unchanged);
  collapsed   every other surviving world.
classify.py's copy shares exist for the gen pass only, so for MODE steps worlds are split into
replicator / no-replicator only (all that holm.py's main comparison uses).
"""
import collections
import csv
import os
import sys

L = os.path.expanduser("~/gpuruns/lang")
CODES = ["1010", "1111", "2010", "1021", "1120", "2000", "2100", "2001"]
T = 0.5


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t")) if os.path.exists(p) else []


def main():
    modes = sys.argv[1:] or ["gen"]
    for mode in modes:
        os.makedirs(f"{L}/regime2/{mode}", exist_ok=True)
        tab = collections.OrderedDict(); moved = []
        for c in CODES:
            cls = {r["world"]: r for r in rd(f"{L}/regime/{c}.tsv")}
            rows = []
            for r in rd(f"{L}/l2r3/{mode}/{c}/ab/ab.tsv"):
                if r["status"] != "ok":
                    continue
                k = r["world"]; vs = float(r["viable_share"]); ex = float(r["exact_share"])
                # copy shares exist for the gen pass only (classify.py); steps: replicator or not
                cr = cls.get(k) if mode == "gen" else None
                cross = float(cr["cross"]) if cr else None
                old = cr["regime"] if cr else ("replicator" if r["regime"] == "replicator" else "no-replicator")
                if vs >= T:
                    new = "replicator"
                elif cross is None:
                    new = "no-replicator"
                elif ex >= 0.5 and cross >= 0.5:
                    new = "network"
                else:
                    new = "collapsed"
                rows.append(dict(lang=c, world=k, top_rule=old, regime=new, viable_share=f"{vs:.3f}",
                                 exact_share=f"{ex:.3f}", cross="" if cross is None else f"{cross:.3f}"))
                if old != new:
                    moved.append((c, k, old, new, vs))
            with open(f"{L}/regime2/{mode}/{c}.tsv", "w") as f:
                if rows:
                    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
            tab[c] = (collections.Counter(r["top_rule"] for r in rows), collections.Counter(r["regime"] for r in rows))
        print(f"== {mode}: surviving worlds per language, regime by the top-species rule -> by the viable-share rule (>= {T})")
        ks = ("replicator", "network", "collapsed") if mode == "gen" else ("replicator", "no-replicator")
        print(f"{'lang':6} " + " ".join(f"{k:>16}" for k in ks))
        for c, (o, n) in tab.items():
            print(f"{c:6} " + " ".join(f"{o[k]:>7} -> {n[k]:<6}" for k in ks))
        tot_o = sum((o for o, _ in tab.values()), collections.Counter()); tot_n = sum((n for _, n in tab.values()), collections.Counter())
        print(f"{'all':6} " + " ".join(f"{tot_o[k]:>7} -> {tot_n[k]:<6}" for k in ks))
        print(f"worlds that change regime: {len(moved)}")
        for c, k, o, n, vs in moved:
            print(f"  {c} {k}: {o} -> {n} (viable share {vs:.3f})")
    print("done")


if __name__ == "__main__":
    main()
