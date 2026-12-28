#!/usr/bin/env python3
"""ZP Step 21 test (Susan Stepney, 28 Dec 2026; exploratory): compile the final stage of every plan in the worked
examples and the 30 ZPA designs (and the parasite table) to ZymeCode with zymecode_zp21.py, run the strands in the
real smol-react (classic chemistry, mutation off, --exact-p1 --final), and compare what smol does with
(a) the plan's final SStr line, with each atom replaced by its text, and (b) zymecode_zp21.py's own Python port of
smol's reaction (which the web editor runs).

A self-copy stops at a tag, and smol's ? test is probabilistic, so those plans are also run over many seeds
(without --exact-p1, as on the grid) and the fraction that copy exactly is compared with the compiler's predicted
chance; the same plans compiled with a single stop test (reps = 1) check the prediction where it is far from 1.
Writes data/zp21/results.json.  Usage: zp21_test.py [NSEEDS]   (ends with "done")
"""
import json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymecode_zp21 as C  # noqa: E402
import zymeplan_zp15 as Z  # noqa: E402

REACT = "/home/davidmold/projects/smol/target/release/smol-react"
OUT = os.path.join(HERE, "data", "zp21")
NSEEDS = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
FILES = [("worked examples", "zymeplan_examples_zp15.txt"), ("ZPA designs", "zp15_designs.txt"),
         ("ZP24 founder", "zp24_founder.txt")]


def react(mols, extra=()):
    """Run smol-react on the molecules; -> {(x, y): dict(copier, steps, end, products, act, pas)}."""
    path = os.path.join(OUT, "pairs.txt")
    with open(path, "w") as f:
        f.write(C.smol_pairs(mols))
    out = subprocess.run([REACT, path, "20000", "--final", *extra], capture_output=True, text=True,
                         timeout=120).stdout
    res, cur = {}, None
    for ln in out.split("\n"):
        m = re.match(r"(\S+)\s+initiates with (\S+)\s+P\(bind\)=(\S+)\s+copier=(\S+)\s+copied=(\S+)\s+steps=(\d+)\s+(.*)", ln)
        if m:
            cur = dict(bind=float(m[3]), copier=m[4], steps=int(m[6]), end=m[7].strip(), products=[])
            res[(m[1], m[2])] = cur
            continue
        m = re.match(r"\s+-> product (\S+)\s+(\S+)", ln)
        if m and cur is not None:
            cur["products"].append(m[2])
        m = re.match(r"\s+final act=(\S*) pas=(\S*)", ln)
        if m and cur is not None:
            cur["act"], cur["pas"] = m[1], m[2]
    return res


def judge(r, x, want, same=False):
    return ((r["copier"] == x or same) and [r["act"], r["pas"]] == want["final"] and r["products"] == want["products"])


def side_effects(mols, res, planned):
    """The other ordered pairs (the plan says nothing about them): do they change anything?"""
    out = []
    for (x, y), r in res.items():
        if (x, y) in planned:
            continue
        changed = r["products"] or r["act"] != mols[r["copier"]] or \
            r["pas"] != mols[y if r["copier"] == x else x]
        out.append(dict(pair=f"{x} with {y}", bind=r["bind"], changed=bool(changed), steps=r["steps"],
                        products=r["products"]))
    return out


def run_one(group, text, name):
    rec = dict(group=group, name=name)
    try:
        r = C.compile_def(text, name)
    except C.CompileError as e:
        rec.update(ok=False, error=str(e))
        return rec
    mols = r["molecules"]
    if len(set(mols.values())) < len(mols):
        rec["note"] = "two molecules are the same string"
    res = react(mols, ["--exact-p1"])
    if r["kind"] == "definition":
        x, y = r["strands"]
        checks = {f"{x} ⋗ {y}": (x, y, r["check"])}
    else:
        checks = {k: (k.split(" ⋗ ")[0], k.split(" ⋗ ")[1], v) for k, v in r["checks"].items()}
    rec.update(kind=r["kind"], molecules=mols, code=r["code"], tags=r["tags"], notes=r["notes"],
               reps=r.get("reps", 0), entries=[])
    for k, (x, y, py) in checks.items():
        sm = res[(x, y)]
        ent = dict(entry=k, smol_ok=judge(sm, x, py["want"], same=x == y), python_ok=py["ok"],
                   same=[sm["act"], sm["pas"]] == py["final"] and sm["products"] == py["products"],
                   steps_smol=sm["steps"], steps_python=py["steps"], prob=py["prob"], bind=sm["bind"],
                   smol=dict(final=[sm["act"], sm["pas"]], products=sm["products"], end=sm["end"]),
                   want=py["want"])
        rec["entries"].append(ent)
    rec["others"] = side_effects(mols, res, {(c[0], c[1]) for c in checks.values()})
    rec["ok"] = all(e["smol_ok"] and e["python_ok"] and e["same"] for e in rec["entries"])
    if rec["reps"]:
        rec["seeds"] = seeds(r, NSEEDS)
        # the same plan with a single stop test, to check the predicted chance where it is far from 1
        st = C.Stage(*stage_args(text, name))
        lay = C.Layout(st, reps=1)
        m1 = {st.strands[k]: lay.strand(lay.atoms[k]) for k in (0, 1)}
        chk = C.check_run(m1[st.strands[0]], m1[st.strands[1]], lay.expected())
        r1 = dict(kind="definition", strands=st.strands, molecules=m1, check=chk)
        rec["seeds_reps1"] = seeds(r1, NSEEDS)
    return rec


def stage_args(text, name):
    defs = {d["name"]: d for d in Z.parse(text)}
    sg, strands = C._stage_of(name, defs)
    return sg, strands, name


def seeds(r, n):
    x, y = r["strands"]
    want = r["check"]["want"]
    hit = 0
    for s in range(1, n + 1):
        res = react(r["molecules"], ["--seed", str(s)])
        hit += judge(res[(x, y)], x, want)
    return dict(n=n, exact=hit, predicted=r["check"]["prob"])


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    recs = []
    for group, f in FILES:
        text = open(os.path.join(HERE, f), encoding="utf-8").read()
        for d in Z.parse(text):
            rec = run_one(group, text, d["name"])
            recs.append(rec)
            s = rec.get("seeds")
            print(f"{group[:8]:8s} {d['name']:18s} {'OK' if rec.get('ok') else 'FAIL'}"
                  + (f"  seeds {s['exact']}/{s['n']} exact (predicted {s['predicted']:.4f});"
                     f" one test: {rec['seeds_reps1']['exact']}/{s['n']} (predicted "
                     f"{rec['seeds_reps1']['predicted']:.4f})" if s else ""), flush=True)
    json.dump(dict(smol_react=REACT, nseeds=NSEEDS, results=recs), open(os.path.join(OUT, "results.json"), "w"),
              ensure_ascii=False, indent=1)
    print(f"{sum(1 for r in recs if r.get('ok'))}/{len(recs)} compiled plans behave in smol as their final SStr "
          "line says")
    print("done")
