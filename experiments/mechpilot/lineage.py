#!/usr/bin/env python3
"""How a mechanism arises: trace the main species that carry it back to the founder (exploratory; README.md here).

usage: lineage.py V2_DIR T2C_DIR SMOL_MECH OUT PATH|MODES WORLD [WORLD ...]     e.g. "Iapa|pa+aa" orig__I2R2W2F2_WORLD1_RND22

Carrier = the species that is side 1 in most of the mechanism's products, in the first 100k window with >= 1% of them and in the
window with the largest share. species.tsv gives the reaction a species was first made by (side 1, side 0); the template is the
one nearer in edit distance. Each species on the way is replayed against itself (5 seeds). Writes OUT/WORLD.json, prints a summary."""
import collections, difflib, gzip, json, os, subprocess, sys
from multiprocessing import Pool
V2, T2C, EXE, OUT, WANT = (sys.argv + [""] * 6)[1:6]
ctr = collections.Counter


def lev(a, b):
    p = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        q = [i]
        for j, y in enumerate(b, 1):
            q.append(min(p[j] + 1, q[-1] + 1, p[j - 1] + (x != y)))
        p = q
    return p[-1]


def diff(a, b):
    """Changes from a to b, positions in a (1-based)."""
    out = []
    for op, i, j, k, m in difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
        if op != "equal":
            out.append(f"{i + 1}:{a[i:j] or '-'}>{b[k:m] or '-'}")
    return " ".join(out)


def replay(world, pairs):
    """{tag: Counter of 'path|modes|symbols per pass|toggles|products|end'} over 5 seeds."""
    r = subprocess.run([EXE, os.path.join(world, "run.conf"), "--seeds", "5"], input="".join(f"{t} {a} {b}\n" for t, a, b in pairs), capture_output=True, text=True, check=True, timeout=600)
    res = collections.defaultdict(ctr)
    for ln in r.stdout.splitlines():
        c = ln.split("\t")
        if c[2] != "ok":
            res[c[0]]["rolefail"] += 1
            continue
        n, p = int(c[9]), int(c[10])
        x = n / max(p, 1)
        pp = "0" if not n else "1" if x < 1.5 else "2" if x < 2.5 else "3+"
        modes = "+".join(m.split(":")[0] for m in c[8].split(",")) if c[8] != "-" else "nocopy"
        res[c[0]][f"I{c[7][:3]}|{modes}|pp{pp}|tog{c[11]}|{c[5]}|{c[4]}"] += 1
    return res


def one(w):
    fo, run = w.split("__")
    wd, pre = os.path.join(T2C, fo, run), os.path.join(V2, w)
    has = {}
    with gzip.open(pre + ".mech.tsv.gz", "rt") as f:
        next(f)
        for ln in f:
            a, b, _, _, _, _, _, kd, _ = ln.split("\t", 8)
            x = 0
            for q in kd.split(";"):
                k, n = q.rsplit("=", 1)
                p = k.split("|")
                x += int(n) / 5 * (len(p) == 6 and p[0][:4] + "|" + p[1] == WANT)
            if x:
                has[a + " " + b] = x
    tot, by, hetero = ctr(), collections.defaultdict(ctr), ctr()
    with gzip.open(pre + ".counts.tsv.gz", "rt") as f:
        next(f)
        for ln in f:
            v, a, b, k, _ = ln.split("\t", 4)
            v, k = int(v), int(k)
            tot[v] += k
            x = has.get(a + " " + b)
            if x:
                by[v][a] += k * x
                hetero[v] += k * x * (a != b)
    sh = [sum(by[v].values()) / tot[v] for v in range(max(tot) + 1)]
    v0 = next(v for v, x in enumerate(sh) if x >= .01)
    vm = max(range(len(sh)), key=lambda v: sh[v])
    S = {}
    with gzip.open(os.path.join(wd, "species.tsv.gz"), "rt") as f:
        for ln in f:
            i, born, a, p, s = ln.rstrip("\n").split("\t")
            S[int(i)] = (int(born), int(a), int(p), s)
    res = dict(world=w, shares=sh, takeoff=v0, peak=vm, other_partner=[hetero[v] / sum(by[v].values()) if by[v] else None for v in range(len(sh))], chains={})
    for nm, v in (("takeoff", v0), ("peak", vm)):
        c, cs = max(by[v].items(), key=lambda x: x[1])
        ch, i = [], int(c)
        while True:
            born, a, p, s = S[i]
            if a < 0:
                ch.append(dict(id=i, born=born, seq=s))
                break
            da, dp = lev(S[a][3], s), lev(S[p][3], s)
            t, o = (a, p) if da < dp or da == dp and S[a][0] <= S[p][0] else (p, a)
            ch.append(dict(id=i, born=born, seq=s, side1=a, side0=p, template=t, dist=min(da, dp), dist_other=max(da, dp), other=S[o][3], change=diff(S[t][3], s)))
            i = t
            assert S[i][0] < born
        ch.reverse()
        r = replay(wd, [(str(x["id"]), x["seq"], x["seq"]) for x in ch])
        for x in ch:
            x["self"] = dict(r[str(x["id"])].most_common())
        res["chains"][nm] = dict(window=v, share_of_mechanism=cs / sum(by[v].values()), chain=ch)
    json.dump(res, open(f"{OUT}/{w}.json", "w"))
    return res


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    with Pool(4, maxtasksperchild=1) as pool:
        for r in pool.imap_unordered(one, sys.argv[6:], chunksize=1):
            print(r["world"], {k: (c["window"], round(c["share_of_mechanism"], 2), len(c["chain"]), c["chain"][-1]["id"], c["chain"][-1]["seq"]) for k, c in r["chains"].items()}, flush=True)
    print("done")
