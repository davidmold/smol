#!/usr/bin/env python3
"""ZPA Step 14, third method revised (Susan Stepney, 31 Dec 2026, 18:44 UTC: "partitions shouldn't be arbitrary, but
based on the structure of the signature, so that they make sense"). The Jaccard-cluster method (M3 in zpa14_pool.py)
is withdrawn: its cluster boundaries have no meaning. Replacement, "M3 copy and scan":
  binds > copy or release > + what is copied or released (product kinds: copy/original, A/B/chimera, whole/part)
  > + how A is changed: not at all, scanned in place (all of A / its front / its back / a middle stretch, read from
    which of A's subunits carry identity copies), or cut, grown, rearranged, destroyed
  > + fate of B > + number of products > property signature > full signature
Note: the scan-extent split was suggested by ZPA 14's own finding (two copy-offs differing only in scan extent), so
this method is post hoc. Scores as zpa14_pool.score; merges into data/zpa14_pool.json (key "M3 copy and scan").
Usage: zpa14_m3.py  (ends with "done")"""
import json, os, pickle, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa14_pool as Z  # noqa: E402


def scan_of(pjson):
    p = json.loads(pjson)
    A0, Af = p[0][0], p[-1][0]
    f = Z.fate(A0, Af, 1)
    if f != "scanned":
        return "A " + f
    S = [i for i, a in enumerate(Af) if a[2]]
    n = len(A0)
    if len(S) == n:
        return "A scanned: all"
    contig = S == list(range(S[0], S[-1] + 1))
    if contig and S[0] == 0:
        return "A scanned: front"
    if contig and S[-1] == n - 1:
        return "A scanned: back"
    return "A scanned: middle" if contig else "A scanned: several parts"


def M3(pjson, lvl):
    s = Z.struct(pjson)
    if lvl == 1:
        return "binds"
    parts = [s["out"]]
    if lvl >= 3:
        parts.append("{" + ", ".join(map(Z.ktxt, s["kinds"])) + "}")
    if lvl >= 4:
        parts.append(scan_of(pjson))
    if lvl >= 5:
        parts.append(f"B {s['fB']}")
    if lvl >= 6:
        parts.append(f"{s['nprod']} product{'s' if s['nprod'] != 1 else ''}")
    return "; ".join(parts)


def joined(pj, lvl):
    return " | ".join(sorted({M3(p, lvl) for p in pj.split(" | ")}))


if __name__ == "__main__":
    C = pickle.load(open(os.path.join(HERE, "data", "zpa14_joint.pkl"), "rb"))
    runs, keys, J = C["runs"], C["keys"], C["M"]
    ru = pd.read_csv(os.path.join(HERE, "data", "zpa5", "orig_runs.tsv"), sep="\t")
    ext = {r.run: (None if pd.isna(r.extinct) or int(r.extinct) >= 2000000 else int(r.extinct)) for r in ru.itertuples()}
    rng = np.random.default_rng(143)
    levels = [("L1 binds", lambda k: "binds")] + [
        (f"L{n} " + nm, (lambda n: lambda k: joined(k[0], n))(n))
        for n, nm in [(2, "copy or release"), (3, "+ what is copied"), (4, "+ how A is changed (scan extent)"),
                      (5, "+ fate of B"), (6, "+ number of products")]] + [
        ("property signature", lambda k: k[0]), ("full signature", lambda k: k[1])]
    R = json.load(open(os.path.join(HERE, "data", "zpa14_pool.json")))
    R["withdrawn"] = {"M3 structural clusters": R["methods"].pop("M3 structural clusters")}
    recs = []
    for lname, f in levels:
        for withI in (False, True):
            lab = [f(k) + (f" || Î {k[2]}" if withI else "") for k in keys]
            Mk, cl = Z.aggregate(J, lab)
            sc = Z.score(Mk, runs, ext, rng)
            share = Mk.sum(axis=(0, 1))
            top = sorted(zip(cl, share / share.sum()), key=lambda t: -t[1])[:12]
            recs.append(dict(level=lname, with_I=withI, classes=len(cl), score=sc, top=[[c, float(s)] for c, s in top]))
            print(f"M3 {lname:36s} {'+Î' if withI else '  '} {len(cl):4d} classes | " +
                  " ".join(f"{t['T'] // 1000}k F{t['F']:.2f} p{t['p']:.3f} m{t['markers']}/{t['null']:.1f}" for t in sc["T"])
                  + f" | late t {sc['late']['t']:.2f} p {sc['late']['p']:.2g}", flush=True)
    R["methods"]["M3 copy and scan"] = recs
    json.dump(R, open(os.path.join(HERE, "data", "zpa14_pool.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
