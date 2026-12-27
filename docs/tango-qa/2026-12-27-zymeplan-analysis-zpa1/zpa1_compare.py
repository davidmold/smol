#!/usr/bin/env python3
"""ZPA Step 1 (Susan Stepney, 27 Dec 2026; exploratory). In vivo against in vitro, for the reactions chosen in
zpa1_explore.py.

For each pair (side-1 species A, side-0 species B):
  in vivo   every product the ordered pair made after step 1.5M (zpa1_invivo_aida.py on aida -> data/zpa1_invivo.tsv)
  vitro0    the in vitro outcome with mutation off (zpa1_explore.py; the same in all 20 seeds for every pair)
  vitroM    NMU in vitro runs with mutation on at the Tango rate (--mutate 0.0002 --compat, large seeds, as
            invivo_test.py), the block where A is string 1 and B string 2
Each product is classed against vitro0's outputs [A', B'] + L, over the pair's initiations (who initiates
the encounter can change the binding alignment, and so the reaction):
  same       equal to a product in L
  reactant   equal to A' or B' (smol counts a changed reactant as a product too)  [only if not in L]
  near       within edit distance 3 of an output (a copy with a mutation or two)
  other      anything else
For vitroM also: how many reactions (both initiations, when A executes in both) ended exactly as vitro0.
Writes data/zpa1_compare.json.   Usage: zpa1_compare.py   (ends with "done")
"""
import collections, csv, json, os, subprocess, sys, tempfile
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kappa_replay as K  # noqa: E402
import srl2_decompile as SDc  # noqa: E402

REACT = SDc.REACT
MU, NMU, SEED0 = 0.0002, int(os.environ.get("NMU", 1000)), 100000


def edit(a, b, cap=4):
    if abs(len(a) - len(b)) > cap:
        return cap + 1
    prev = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, y in enumerate(b, 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (x != y))
        prev = cur
    return prev[-1]


def classify(p, modes):
    """modes: the vitro0 outcomes of the pair's initiations."""
    if any(p in L for A1, B1, L in modes):
        return "same"
    if any(p in (A1, B1) for A1, B1, L in modes):
        return "reactant"
    if min(edit(p, q) for A1, B1, L in modes for q in [A1, B1] + list(L) if q) <= 3:
        return "near"
    return "other"


def mu_job(arg):
    A, B, seed = arg
    same = A == B
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "m.txt")
        open(p, "w").write(f"R A {A}\n" + ("" if same else f"R B {B}\n"))
        cmd = [REACT, p, "20000", "--steptrace", "--pointers", "2222", "--compat", "--seed", str(seed), "--mutate", str(MU)]
        txt = subprocess.run(cmd + (["--self"] if same else []), capture_output=True, text=True, timeout=300).stdout
    out = []                                    # every initiation in which A executes on B
    for b in K.blocks(txt.splitlines()):
        if b["p"] > 0 and (b["s1"], b["s2"]) == ("A", "A" if same else "B"):
            out.append((b["final"].get(1, ""), b["final"].get(0, ""), tuple(x for x in b["prods"] if x)))
    return out


if __name__ == "__main__":
    R = json.load(open(os.path.join(HERE, "data", "zpa1_explore.json")))
    viv = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(HERE, "data", "zpa1_invivo.tsv")), delimiter="\t"):
        viv[(r["world"], r["side1"], r["side0"])].append((r["seq"], int(r["n"])))
    out, done = [], {}
    with Pool(8) as pool:
        for i, r in enumerate(R):
            e = r["ex"]
            key = (e["world"], e["side1"], e["side0"])
            modes = [(q["mode"][0], q["mode"][1], tuple(q["mode"][2])) for q in r["by_initiator"].values()]
            if key not in done:
                res = [o for x in pool.map(mu_job, [(e["seq1"], e["seq0"], SEED0 + k) for k in range(NMU)])
                       for o in x]
                done[key] = res
            res = done[key]
            cv = collections.Counter()
            for s, n in viv[key]:
                cv[classify(s, modes)] += n
            cm = collections.Counter()
            unchanged = sum(o in modes for o in res)
            for o in res:
                for s in o[2]:
                    cm[classify(s, modes)] += 1
            tv, tm = sum(cv.values()), sum(cm.values())
            row = dict(world=e["world"], rel=e["rel"], side1=e["side1"], side0=e["side0"], n_example=e["n"],
                       invivo=dict(cv), invivo_total=tv, vitroM=dict(cm), vitroM_total=tm, vitroM_runs=len(res),
                       vitroM_unchanged=unchanged,
                       invivo_top=sorted(viv[key], key=lambda t: -t[1])[:5])
            out.append(row)
            f = lambda c, t: ", ".join(f"{k} {100 * c[k] / t:.1f}%" for k in ("same", "reactant", "near", "other")
                                       if c[k]) if t else "-"
            print(f"[{i + 1}/{len(R)}] {e['world']} {e['rel']:8s} in vivo ({tv} products): {f(cv, tv)} | "
                  f"in vitro with mutation ({len(res)} runs, {unchanged} unchanged; {tm} products): {f(cm, tm)}",
                  flush=True)
    json.dump(out, open(os.path.join(HERE, "data", "zpa1_compare.json"), "w"), indent=1)
    print("done")
