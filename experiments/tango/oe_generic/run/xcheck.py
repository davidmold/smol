"""Exploratory (17 Dec 2026): engine cross-check on the orig I2R2W2F2 checkpoints: react_id vs
smol-react --pointers 2222 (engine.py caches), raw records and oe_scan classes.
    python3 xcheck.py OE_GENERIC_DIR   (run in the directory with the caches and pairs_origstd.tsv.gz)
"""
import collections, gzip, sys
sys.path.insert(0, sys.argv[1])
import classes as K
def load(p):
    R = {}; incons = 0
    for l in open(p):
        r = l.rstrip("\n").split("\t")
        k = (r[1], r[2])
        if k in R and R[k][3:7] != r[3:7]: incons += 1
        R.setdefault(k, r)
    return R, incons
S, i1 = load("cache_smol_orig.tsv"); D, i2 = load("cache_rid_orig.tsv")
print("smol self-inconsistent duplicates:", i1)
keys = set(D)
same = sum(1 for k in keys if S[k][3:7] == D[k][3:7]); st = sum(1 for k in keys if S[k][8] == D[k][8])
okd = sum(1 for k in keys if S[k][3] != D[k][3])
print(f"directed reactions: {len(keys)}; identical (bind, outputs, first product): {same} ({same/len(keys):.4%}); same steps: {st/len(keys):.4%}; bind disagreement: {okd}")
# observed pairs: class tuple per unique pair per checkpoint
up = 0; usame = 0; wsame = 0; wtot = 0; tot = {"smol": collections.Counter(), "rid": collections.Counter()}
def cls(a, b, R):
    t = K.classify(collections.Counter({(a, b): 1}), R)
    return tuple(t[k] for k in ("repl", "parasitic", "mutual", "hypercycle", "conversion"))
Sx = {k: K.compact(v) for k, v in S.items()}; Dx = {k: K.compact(v[:7] + ["0", v[8]]) for k, v in D.items()}
seen = {}
for w, f, c, s, P in K.read_pairs("pairs_origstd.tsv.gz", None, None):
    for (a, b), n in P.items():
        if (a, b) not in seen:
            seen[(a, b)] = (cls(a, b, Sx), cls(a, b, Dx))
        x, y = seen[(a, b)]
        up += 1; usame += x == y; wtot += n; wsame += n * (x == y)
        for nm, t in (("smol", x), ("rid", y)):
            for k, v in zip(("repl", "parasitic", "mutual", "hypercycle", "conversion"), t): tot[nm][k] += n * v
        tot["smol"]["nobs"] += n; tot["rid"]["nobs"] += n
print(f"observed (checkpoint, pair) entries: {up}; same class: {usame/up:.4%}; distinct pairs: {len(seen)}, same class: {sum(x==y for x,y in seen.values())/len(seen):.4%}; nobs-weighted same class: {wsame/wtot:.4%}")
for nm in ("smol", "rid"):
    t = tot[nm]; print(nm, {k: f"{t[k]/t['nobs']:.4f}" for k in ("repl", "parasitic", "mutual", "hypercycle", "conversion")}, "nobs", t["nobs"])
