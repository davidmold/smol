#!/usr/bin/env python3
"""ZPA Step 14 (Susan Stepney, 31 Dec 2026; exploratory): hierarchical pooling of reaction signatures by their
structure, tested on the orig 2222 runs (same data as ZPA 13: every triple with an in vivo product).

Structure read from a property signature (first schema A , B; last schema A′ , B′ , products):
  product kind   copied material or original material only; source A, B or both (chimera); whole strand or part
  fate of A, B   unchanged; scanned (same subunits, some identity-copied); cut (subunits lost); grown (gained
                 subunits); rearranged (both); destroyed (⊥)
A "|"-joined class (the two initiations make the product differently) gets the joined keys of its members.
Three pooling methods, each a hierarchy whose level 1 is "binds" (every reaction here made a product, so the "does not
bind" branch is empty in these data), whose level n-1 is the property signature and level n the full signature:
  M1 "what is made":   binds > copy or release > + product sources > + product kinds > + kind counts > + fates of
                       A and B > property signature > full signature
  M2 "what happens to the reactants": binds > fate of A > + fate of B > + copy or release > + product sources >
                       + kind counts > property signature > full signature
  M3 "structural clusters": the property signatures' structural features (all of the above as tokens, plus the
                       number of products and the deepest copy generation) clustered by Jaccard distance, average
                       linkage; cuts at 2, 4, 8, ..., 256 clusters (nested), then property and full signature
Each level is also tried split by where Î goes (stays on strand 1 / ends on strand 2 / out and back): "+ Î".
Each partition is scored by how well its product mix separates the runs that will die from those that survive:
  PERMANOVA: Hellinger-transformed class shares in the 50k bin ending at T, for runs alive at T; pseudo-F and a
             permutation p (999 shuffles of the survived/doomed labels); T = 50k, 100k, 200k, 300k, 500k
  markers:   as ZPA 13, classes whose share differs (Mann-Whitney p < 0.05), against 200 label shuffles
  late:      each extinct run's last 50k bin against the survivors in the same bin: distance to the survivors'
             centroid minus the survivors' mean distance (t over the 28 runs)
Writes data/zpa14_pool.json.  Usage: zpa14_pool.py  (ends with "done")"""
import json, os, pickle, sys
from collections import Counter

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist
from scipy.stats import mannwhitneyu, ttest_1samp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa9_text as TX  # noqa: E402

BIN, NB = 50000, 40
TS = [50000, 100000, 200000, 300000, 500000]
NPERM, NPERM_MW = 999, 200
SIDE = {1: "A", 0: "B"}


# ---------------------------------------------------------------- structure of one property signature
def fate(S0, Sf, side):
    if not Sf:
        return "destroyed"
    i0 = [(a[0], a[1]) for a in S0]
    i1 = [(a[0], a[1]) for a in Sf]
    if i1 == i0:
        return "scanned" if any(a[2] for a in Sf) else "unchanged"
    lost = bool(set(i0) - set(i1))
    gained = any(x not in i0 for x in i1) or len(i1) > len(set(i1))
    return "rearranged" if lost and gained else "cut" if lost else "grown" if gained else "rearranged"


def kind(P, A0, B0):
    sides = {a[0] for a in P}
    copied = any(a[2] for a in P)
    ids = [(a[0], a[1]) for a in P]
    if sides == {1} or sides == {0}:
        s = sides.pop()
        whole = ids == [(a[0], a[1]) for a in (A0 if s == 1 else B0)]
        src, ext = SIDE[s], "whole" if whole else "part"
    else:
        src, ext = "AB", "chimera"
    return ("copy" if copied else "orig", src, ext)


def struct(pjson):
    p = json.loads(pjson)
    (A0, B0), rf = p[0][:2], p[-1]
    prods = rf[2:]
    ks = [kind(P, A0, B0) for P in prods]
    return dict(out="copy" if any(k[0] == "copy" for k in ks) else "release" if ks else "none",
                src=tuple(sorted({k[1] for k in ks})), kinds=tuple(sorted(set(ks))), kcount=tuple(sorted(ks)),
                fA=fate(A0, rf[0], 1), fB=fate(B0, rf[1], 0), nprod=len(ks),
                gen=max([len(a[2]) for t in rf for a in t] + [0]))


def ktxt(k):
    return f"{k[0]} {k[1]} {k[2]}"


def M1(s, lvl):
    if lvl == 1:
        return "binds"
    parts = [s["out"]]
    if lvl >= 3:
        parts.append("from " + "+".join(s["src"]))
    if lvl >= 4:
        parts.append("kinds {" + ", ".join(map(ktxt, s["kinds"])) + "}")
    if lvl >= 5:
        parts.append("products [" + ", ".join(map(ktxt, s["kcount"])) + "]")
    if lvl >= 6:
        parts.append(f"A {s['fA']}, B {s['fB']}")
    return "; ".join(parts)


def M2(s, lvl):
    if lvl == 1:
        return "binds"
    parts = [f"A {s['fA']}"]
    if lvl >= 3:
        parts.append(f"B {s['fB']}")
    if lvl >= 4:
        parts.append(s["out"])
    if lvl >= 5:
        parts.append("from " + "+".join(s["src"]))
    if lvl >= 6:
        parts.append("products [" + ", ".join(map(ktxt, s["kcount"])) + "]")
    return "; ".join(parts)


def tokens(s):
    t = {f"out:{s['out']}", f"fA:{s['fA']}", f"fB:{s['fB']}", f"n:{min(s['nprod'], 3)}", f"gen:{min(s['gen'], 3)}"}
    t |= {f"src:{x}" for x in s["src"]} | {"kind:" + ktxt(k) for k in s["kinds"]}
    return t


def joined(pjoin, f):
    return " | ".join(sorted({f(struct(p)) for p in pjoin.split(" | ")}))


# ---------------------------------------------------------------- scoring a partition
def permanova(H, y, rng):
    def F(yy):
        a, b = H[~yy], H[yy]
        ma, mb = a.mean(0), b.mean(0)
        ssb = len(a) * len(b) / len(H) * ((ma - mb) ** 2).sum()
        ssw = ((a - ma) ** 2).sum() + ((b - mb) ** 2).sum()
        return ssb / (ssw / (len(H) - 2)) if ssw > 0 else 0.0
    f0 = F(y)
    null = np.array([F(rng.permutation(y)) for _ in range(NPERM)])
    return float(f0), float((1 + (null >= f0).sum()) / (NPERM + 1))


def markers(X, y, rng):
    keep = (X > 0).sum(0) >= 3
    X = X[:, keep]
    if X.shape[1] == 0:
        return 0, 0.0, 1.0, 0
    obs = int((mannwhitneyu(X[~y], X[y], axis=0, method="asymptotic").pvalue < 0.05).sum())
    null = []
    for _ in range(NPERM_MW):
        yp = rng.permutation(y)
        null.append(int((mannwhitneyu(X[~yp], X[yp], axis=0, method="asymptotic").pvalue < 0.05).sum()))
    return obs, float(np.mean(null)), float(np.mean([n >= obs for n in null])), int(X.shape[1])


def score(Mk, runs, ext, rng):
    tot = Mk.sum(axis=2)
    out = dict(classes=int((Mk.sum(axis=(0, 1)) > 0).sum()), T=[])
    for T in TS:
        b = T // BIN - 1
        alive = [i for i, r in enumerate(runs) if ext[r] is None or ext[r] > T]
        y = np.array([ext[runs[i]] is not None for i in alive])
        X = Mk[alive, b, :] / tot[alive, b, None].clip(min=1)
        f, p = permanova(np.sqrt(X), y, rng)
        mo, mn, mp, nf = markers(X, y, rng)
        out["T"].append(dict(T=T, F=f, p=p, markers=mo, null=mn, p_markers=mp, features=nf))
    d = []
    for r, e in ext.items():
        if e is None or e // BIN - 1 < 0:
            continue
        b, i = e // BIN - 1, runs.index(r)
        S = [j for j, rr in enumerate(runs) if ext[rr] is None]
        Hs = np.sqrt(Mk[S, b, :] / tot[S, b, None].clip(min=1))
        c = Hs.mean(0)
        hi = np.sqrt(Mk[i, b, :] / max(tot[i, b], 1))
        d.append(np.linalg.norm(hi - c) - np.linalg.norm(Hs - c, axis=1).mean())
    t = ttest_1samp(d, 0)
    out["late"] = dict(mean=float(np.mean(d)), t=float(t.statistic), p=float(t.pvalue))
    return out


def aggregate(J, lab):
    """J: runs x bins x joint keys; lab: one label per joint key -> (runs x bins x classes, class labels)."""
    cl = sorted(set(lab))
    ix = {c: i for i, c in enumerate(cl)}
    P = np.zeros((len(lab), len(cl)))
    for j, c in enumerate(lab):
        P[j, ix[c]] = 1
    return J @ P, cl


if __name__ == "__main__":
    C = pickle.load(open(os.path.join(HERE, "data", "zpa14_joint.pkl"), "rb"))
    runs, keys, J = C["runs"], C["keys"], C["M"]
    ru = pd.read_csv(os.path.join(HERE, "data", "zpa5", "orig_runs.tsv"), sep="\t")
    ext = {r.run: (None if pd.isna(r.extinct) or int(r.extinct) >= 2000000 else int(r.extinct)) for r in ru.itertuples()}
    rng = np.random.default_rng(14)
    w = J.sum(axis=(0, 1))
    props = sorted({k[0] for k in keys})
    print(f"{len(keys)} joint classes, {len(props)} property classes", flush=True)
    # M3: cluster the property classes by structural tokens
    tok = {p: set().union(*[tokens(struct(q)) for q in p.split(" | ")]) for p in props}
    vocab = sorted(set().union(*tok.values()))
    B = np.array([[t in tok[p] for t in vocab] for p in props], dtype=bool)
    Z = linkage(pdist(B, "jaccard"), "average")
    cuts = {k: dict(zip(props, fcluster(Z, k, "maxclust"))) for k in (2, 4, 8, 16, 32, 64, 128, 256)}
    # each method: list of (level name, label function on a joint key)
    METHODS = {
        "M1 what is made": [("L1 binds", lambda k: "binds")] +
        [(f"L{n} " + nm, (lambda n: lambda k: joined(k[0], lambda s: M1(s, n)))(n))
         for n, nm in [(2, "copy or release"), (3, "+ sources"), (4, "+ product kinds"), (5, "+ kind counts"),
                       (6, "+ fates of A, B")]],
        "M2 what happens to the reactants": [("L1 binds", lambda k: "binds")] +
        [(f"L{n} " + nm, (lambda n: lambda k: joined(k[0], lambda s: M2(s, n)))(n))
         for n, nm in [(2, "fate of A"), (3, "+ fate of B"), (4, "+ copy or release"), (5, "+ sources"),
                       (6, "+ kind counts")]],
        "M3 structural clusters": [("L1 binds", lambda k: "binds")] +
        [(f"{c} clusters", (lambda c: lambda k: f"cluster {cuts[c][k[0]]}")(c)) for c in cuts],
    }
    tail = [("property signature", lambda k: k[0]), ("full signature", lambda k: k[1])]
    res = dict(n_joint=len(keys), n_prop=len(props), methods={}, vocab=vocab)
    for mname, levels in METHODS.items():
        res["methods"][mname] = []
        for lname, f in levels + tail:
            for withI in (False, True):
                lab = [f(k) + (f" || Î {k[2]}" if withI else "") for k in keys]
                Mk, cl = aggregate(J, lab)
                sc = score(Mk, runs, ext, rng)
                share = Mk.sum(axis=(0, 1))
                top = sorted(zip(cl, share / share.sum()), key=lambda t: -t[1])[:12]
                rec = dict(level=lname, with_I=withI, classes=len(cl), score=sc, top=[[c, float(s)] for c, s in top])
                res["methods"][mname].append(rec)
                print(f"{mname[:3]} {lname:22s} {'+Î' if withI else '  '} {len(cl):4d} classes | " +
                      " ".join(f"{t['T'] // 1000}k F{t['F']:.2f} p{t['p']:.3f} m{t['markers']}/{t['null']:.1f}"
                               for t in sc["T"]) + f" | late t {sc['late']['t']:.2f} p {sc['late']['p']:.2g}",
                      flush=True)
    json.dump(res, open(os.path.join(HERE, "data", "zpa14_pool.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
