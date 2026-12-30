#!/usr/bin/env python3
"""Follow-up to lineage.py (README.md here). usage: lineage_check.py T2C_DIR SMOL_MECH LINEAGE_DIR WANT > table

For each world: the step of the carrier's lineage where its self-reaction first has the wanted path|modes (new) and its template
(old). Was new made by joining side 1 to side 0 (up to 3 edits)? Then the replayed products of old and new in both orders (20
seeds), and the products logged in the world from old + new pairs and self-pairs in the 100k steps after new was made."""
import collections, glob, gzip, json, os, subprocess, sys
from multiprocessing import Pool
from lineage import lev
ctr = collections.Counter


def one(arg):
    T2C, EXE, f, WANT = arg
    r = json.load(open(f))
    fo, run = r["world"].split("__")
    wd = os.path.join(T2C, fo, run)
    ch = r["chains"]["takeoff"]["chain"]
    S = {x["id"]: x for x in ch}
    top = lambda x: next(iter(x["self"]))
    # the start of the run of wanted self-reactions that leads to the carrier; none if the carrier only does it with others
    k = len(ch)
    while k and top(ch[k - 1]).startswith(WANT + "|"):
        k -= 1
    out = dict(world=r["world"], takeoff=r["takeoff"], carrier=ch[-1]["seq"], steps=len(ch))
    two = next((x for x in ch if "|pa+aa|" in top(x)), None)
    out["two_loops"] = (two["born"], len(two["seq"])) if two else None
    out["broken_B"] = next((x["born"] for x in ch if "|ap|" in top(x)), None)
    if k == len(ch):
        out["note"] = "carrier's self-reaction: " + top(ch[-1])
        k = len(ch) - 1
    n = ch[k]
    o = S[n["template"]]
    a, b = (o["seq"], n["other"]) if n["template"] == n["side1"] else (n["other"], o["seq"])
    out.update(new=n["seq"], old=o["seq"], born=n["born"], side1=a, side0=b, joined=lev(a + b, n["seq"]), old_self=top(o), new_self=top(n))
    pr = [("old+new", o["seq"], n["seq"]), ("new+old", n["seq"], o["seq"]), ("old+old", o["seq"], o["seq"]), ("new+new", n["seq"], n["seq"])]
    q = subprocess.run([EXE, os.path.join(wd, "run.conf"), "--seeds", "20"], input="".join(f"{t} {x} {y}\n" for t, x, y in pr), capture_output=True, text=True, check=True, timeout=300)
    rep = collections.defaultdict(ctr)
    for ln in q.stdout.splitlines():
        c = ln.split("\t")
        t = c[0]
        rep[t][{"A": t.split("+")[0], "P": t.split("+")[1]}.get(c[5], c[5]) if c[2] == "ok" else "roles never so"] += 1
    out["replay"] = {t: dict(c) for t, c in rep.items()}
    w = collections.defaultdict(ctr)
    nm = {str(o["id"]): "old", str(n["id"]): "new"}
    pop = collections.defaultdict(dict)
    with gzip.open(os.path.join(wd, "copies.tsv.gz"), "rt") as g:
        for ln in g:
            c = ln.split("\t", 5)
            t = int(c[0])
            if t <= n["born"]:
                continue
            if t > n["born"] + 100000:
                break
            if c[1] in nm and c[2] in nm:
                w[nm[c[1]] + "+" + nm[c[2]]][nm.get(c[3], "other")] += int(c[4])
    out["logged"] = {t: dict(c) for t, c in w.items()}
    return out


if __name__ == "__main__":
    T2C, EXE, L, WANT = sys.argv[1:5]
    with Pool(4) as p:
        R = p.map(one, [(T2C, EXE, f, WANT) for f in sorted(glob.glob(L + "/*.json"))], chunksize=1)
    json.dump(R, open(L + ".check.json", "w"), indent=1)
    for r in R:
        print(json.dumps(r))
