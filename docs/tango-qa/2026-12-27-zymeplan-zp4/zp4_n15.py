#!/usr/bin/env python3
"""ZP Step 4 (Susan Stepney, 27 Dec 2026; exploratory). Reaction N15 as a reaction plan, with execution on both
strands. smol (smol-react, 2222, mutation off, seeds 1-3, with --steptrace for where I is) against the ZymePlan
plans n15-chain and n15-without-return (zymeplan_programs.txt), for B and for B′ = B with its ^A replaced by XX.
Writes data/zp4_n15.json.
"""
import json, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan as Z  # noqa: E402
import srl2_decompile as SDc  # noqa: E402

A = "$=?>$UCDO^AQ=?RCUA^B>C$=?>$CCLU%H"
BS = {"B": "$=?$VVPE^AC", "B′": "$=?$VVPEXXC"}
DEFS, TXT = Z.load(open(os.path.join(HERE, "zymeplan_programs.txt"), encoding="utf-8").read())
PLANS = {"B": TXT["n15-chain"][1], "B′": TXT["n15-without-return"][1]}


def smol(B, seed):
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "p.txt")
        open(p, "w").write(f"R a {A}\nR b {B}\n")
        out = subprocess.run([SDc.REACT, p, "20000", "--final", "--seed", str(seed), "--pointers", "2222",
                              "--steptrace"], capture_output=True, text=True, timeout=120).stdout.splitlines()
    on, prods, path, fin = False, [], [], None
    for ln in out:
        t = ln.split()
        if ln.startswith("PAIR"):
            on = t[1:3] == ["a", "b"]
        elif on and ln.startswith("T "):
            side = "A" if t[3] == "1" else "B"
            if not path or path[-1][0] != side:
                path.append([side, int(t[1]), int(t[1])])
            path[-1][2] = int(t[1])
        elif on and ln.startswith("PROD"):
            prods.append(t[-1])
        elif on and ln.startswith("END"):
            fin = (ln.split("act=", 1)[1].split(" pas=")[0], ln.split(" pas=", 1)[1].strip(), tuple(prods))
            on = False
    return fin, path


if __name__ == "__main__":
    res = {}
    for k, B in BS.items():
        runs = [smol(B, s) for s in (1, 2, 3)]
        bind, bindend = SDc.align(A, B)
        lv = []
        for i, plan in enumerate(PLANS[k]):
            st, n_abs = Z.run(Z.parse(plan, DEFS)[0], A, B, bind, bindend, "2222")
            lv.append(dict(level=i + 1, end=[st.S[1], st.S[0], list(st.L)], abstract_moves=n_abs,
                           same_as_smol=all((st.S[1], st.S[0], tuple(st.L)) == r[0] for r in runs)))
        res[k] = dict(B=B, smol_end=runs[0][0], same_all_seeds=len({r[0] for r in runs}) == 1,
                      I_path=runs[0][1], plans=lv)
        print(f"A ⋗ {k} ({B}): smol end {runs[0][0]} (same in 3 seeds: {res[k]['same_all_seeds']})")
        print("   where I executes (strand, first step, last step):", runs[0][1])
        for row in lv:
            print(f"   ZymePlan level {row['level']}: abstract moves {row['abstract_moves']}, same as smol: "
                  f"{row['same_as_smol']}")
    json.dump(res, open(os.path.join(HERE, "data", "zp4_n15.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
