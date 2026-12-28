#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Checks the ZymePlan designs of zpa5_designs.txt (with the
ZPA2 designs of zpa2_designs.txt it reuses; frozen syntax, zymeplan_zp10.py) against one in vivo example of each new
reaction class (data/zpa5_examples.json, zpa5_examples.py: the run pair with most products of that signature, re-run
in vitro, seed 1). Parts are given as slices of the starting strings (strand, start, end) or as literal strings.
A case passes when the design gives smol's outcome [A', B'] + L exactly.
Writes data/zpa5_designs.json.   Usage: zpa5_designs.py   (ends with "done")
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp10 as Z  # noqa: E402

TEXT5 = open(os.path.join(HERE, "zpa5_designs.txt"), encoding="utf-8").read()
TEXT2 = open(os.path.join(HERE, "zpa2_designs.txt"), encoding="utf-8").read()
TEXT = TEXT2 + "\n" + TEXT5
DEFS, TXT = Z.load(TEXT)
E1 = {"E": ("B", 0, 1)}

# (example, design use, parts)
CASES = [
    (1, "releaseall(A, B)", {}),
    (2, "releaseall(B, A)", {}),
    (3, "release(A, B)", {"H": ("A", 0, 10)}),
    (4, "regrow-over-onto(A, B)", dict(E1, Z="", V=("A", 0, 35))),
    (5, "regrow-over(A, B)", dict(E1, Q=("B", 0, 35), Z="", V=("A", 0, 35))),
    (6, "copyoff(B, A)", {}),
    (7, "retail(B, A)", {"K": ("A", 0, 27)}),
    (8, "autocopyoff(A, B)", {}),
    (9, "autocopyoff-run(A, B)", {"E": ("A", 0, 1)}),
    (10, "autocopyoff-over(A, B)", {"V": ("A", 0, 44), "E": ("A", 0, 1)}),
    (11, "autocopyoffpart(A, B)", {"J": ("A", 0, 2), "S": ("A", 2, None), "K": ""}),
    (12, "autocopyoff-over(A, B)", {"V": ("A", 0, 61), "E": ("A", 0, 2)}),
    (13, "autocopyoff-shed(A, B)", {"H": ("A", 0, 93)}),
    (14, "shed-regrow(A, B)", {"H": ("A", 0, 42)}),
    (15, "autocopyoff(A, B)", {}),
    (16, "autocopyoff(A, B)", {}),
    (17, "autocopyoff(A, B)", {}),
    (18, "autocopyoff(A, B)", {}),
]

if __name__ == "__main__":
    print("static check:", Z.check(TEXT))
    R = json.load(open(os.path.join(HERE, "data", "zpa5_examples.json")))
    out = []
    for k, use, parts in CASES:
        e = R[k - 1]
        A, B = e["A"], e["B"]
        s = {"A": A, "B": B}
        name = use.split("(")[0]
        val = {p: (v if isinstance(v, str) else s[v[0]][v[1]:v[2]]) for p, v in parts.items()}
        given = {f"{p}~{name}": v for p, v in val.items()}
        bind = {int(a): b for a, b in e["bind"].items()}
        bindend = {int(a): b for a, b in e["bindend"].items()}
        want = [e["outcome"][0], e["outcome"][1], list(e["outcome"][2])]
        try:
            st = Z.run(Z.parse(use, DEFS)[0], A, B, bind, bindend, "2222", given)
            got = [st.S[1], st.S[0], list(st.L)]
            ok, err = got == want, ("" if got == want else f"got {[len(got[0]), len(got[1]), [len(x) for x in got[2]]]}")
        except Z.ZPError as ex:
            ok, err = False, str(ex)
        out.append(dict(example=k, founder=e["founder"], run=e["run"], side1=e["side1"], side0=e["side0"],
                        initiator=e["initiator"], signature=e["signature"], n_products=e["n"], design=use,
                        parts=val, ok=ok, err=err))
        print(f"#{k:2d} {e['founder']:6s} {e['run']} ini {e['initiator']}: {use:26s} {ok} {err}")
    print(f"{sum(o['ok'] for o in out)}/{len(out)} pass")
    json.dump(out, open(os.path.join(HERE, "data", "zpa5_designs.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
