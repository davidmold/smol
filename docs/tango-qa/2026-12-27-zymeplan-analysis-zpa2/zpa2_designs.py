#!/usr/bin/env python3
"""ZPA Step 2 (Susan Stepney, 27 Dec 2026; exploratory). Checks the ZymePlan designs of zpa2_designs.txt (frozen
syntax, zymeplan_zp10.py) against the rare and strange reactions of data/zpa2_explore.json (smol in vitro, mutation
off, 20 seeds, both initiations).

Each case is one reaction (a pick of zpa2_select.py, numbered from 1, in one initiation, and one of its in vitro
outcomes: 0 = the modal one) and the design that describes it, with its parts given either as slices of the starting
strings (strand, start, end; end None = to the end) or as literal strings (parts named after a copy). A case passes
when the design gives smol's outcome [A', B'] + L exactly.
Writes data/zpa2_designs.json.   Usage: zpa2_designs.py   (ends with "done")
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp10 as Z  # noqa: E402

TEXT = open(os.path.join(HERE, "zpa2_designs.txt"), encoding="utf-8").read()
DEFS, TXT = Z.load(TEXT)
E1 = {"E": ("B", 0, 1)}

# (pick, initiator, outcome index, design use, parts)
CASES = [
    (1, "A", 0, "regrow-all(A, B)", dict(E1, V=("A", 0, 35))),
    (2, "A", 0, "graft(A, B)", {"J": ("B", 0, 45)}),
    (3, "A", 0, "shedall(A, B)", {}),
    (4, "A", 0, "shedall(A, B)", {}),
    (5, "A", 0, "shedall(A, B)", {}),
    (6, "A", 0, "shed(A, B)", {"H": ("A", 0, 32)}),
    (6, "B", 0, "shed(A, B)", {"H": ("A", 0, 32)}),
    (7, "A", 0, "shed(A, B)", {"H": ("A", 0, 31)}),
    (7, "B", 0, "shed(A, B)", {"H": ("A", 0, 31)}),
    (8, "A", 0, "pinch(A, B)", dict(E1, H=("A", 0, 20), M=("B", 1, 3))),
    (9, "A", 0, "spit2(A, B)", dict(E1, P=("A", 0, 14), G=("A", 14, 15))),
    (10, "A", 0, "copyoffpart(A, B)", {"J": "", "S": ("B", 0, 2)}),
    (10, "B", 0, "copyoffpart(A, B)", {"J": "", "S": ("B", 0, 2)}),
    (11, "A", 0, "copyoffpart(A, B)", {"J": "", "S": ("B", 0, 2)}),
    (11, "B", 0, "copyoffpart(A, B)", {"J": "", "S": ("B", 0, 2)}),
    (12, "A", 0, "copyoff(A, B)", {}),
    (12, "A", 1, "shed(A, B)", {"H": ("A", 0, 20)}),
    (13, "B", 0, "retailpart(A, B)", {"K": ("B", 0, 23), "S": ("A", 23, None)}),
    (14, "A", 0, "donateshed(A, B)", {"H": ("A", 0, 4)}),
    (15, "A", 0, "shedover(A, B)", {"M": ("A", 0, 5), "H": ("A", 0, 5)}),
    (15, "A", 1, "shedover(A, B)", {"M": ("A", 0, 5), "H": ("A", 0, 25)}),
    (15, "B", 0, "shedover(A, B)", {"M": ("A", 0, 5), "H": ("A", 0, 5)}),
    (15, "B", 1, "shedover(A, B)", {"M": ("A", 0, 5), "H": ("A", 0, 25)}),
    (16, "A", 0, "regrow-over(A, B)", dict(E1, Q=("B", 0, 55), Z=("A", 0, 14), V=("A", 0, 55))),
    (17, "A", 0, "pinch(A, B)", dict(E1, H=("A", 0, 20), M=("B", 1, 2))),
    (18, "A", 0, "regrow(A, B)", dict(E1, Q=("B", 0, 41))),
    (19, "A", 0, "copyoffpart(A, B)", {"J": "", "S": ("B", 0, 1)}),
    (20, "A", 0, "copyoffpart(A, B)", {"J": "", "S": ("B", 0, 1)}),
    (20, "B", 0, "copyoffpart(A, B)", {"J": "", "S": ("B", 0, 1)}),
    (21, "A", 0, "copyoffpart(A, B)", {"J": ("B", 0, 9), "S": ("B", 9, None), "K": ""}),
    (22, "A", 0, "regrow(A, B)", dict(E1, Q=("B", 0, 55))),
    (23, "B", 0, "regrow-over-onto(A, B)", dict(E1, Z=("A", 0, 14), V=("A", 0, 55))),
    (24, "A", 0, "copyoffpart(A, B)", {"J": "", "S": ("B", 0, 1)}),
    (25, "A", 0, "copyoffpart(A, B)", {"J": "", "S": ("B", 0, 1)}),
    (26, "A", 0, "regrow-onto(A, B)", dict(E1)),
    (27, "A", 0, "regrow(A, B)", dict(E1, Q=("B", 0, 35))),
]

if __name__ == "__main__":
    print("static check:", Z.check(TEXT))
    R = json.load(open(os.path.join(HERE, "data", "zpa2_explore.json")))
    out = []
    for k, ini, oi, use, parts in CASES:
        r = R[k - 1]
        e, q = r["ex"], r["by_initiator"][ini]
        A, B = e["seq1"], e["seq0"]
        s = {"A": A, "B": B}
        name = use.split("(")[0]
        val = {p: (v if isinstance(v, str) else s[v[0]][v[1]:v[2]]) for p, v in parts.items()}
        given = {f"{p}~{name}": v for p, v in val.items()}
        bind, bindend = {1: q["bind"][0], 0: q["bind"][1]}, {1: q["bindend"][0], 0: q["bindend"][1]}
        want, nseed = q["outcomes"][oi]
        want = [want[0], want[1], list(want[2])]
        try:
            st = Z.run(Z.parse(use, DEFS)[0], A, B, bind, bindend, "2222", given)
            got = [st.S[1], st.S[0], list(st.L)]
            ok, err = got == want, ""
        except Z.ZPError as ex:
            ok, err = False, str(ex)
        out.append(dict(pick=k, run=e["world"], rel=e["rel"], initiator=ini, outcome=oi, seeds=nseed, design=use,
                        parts=val, ok=ok, err=err))
        print(f"#{k:2d} {e['world']} {e['rel']:8s} ini {ini} outcome {oi} ({nseed}/20): {use:24s} {ok} {err}")
    covered = {(i + 1, ini, j) for i, r in enumerate(R) for ini, q in r["by_initiator"].items()
               for j in range(len(q["outcomes"]))}
    missing = covered - {(k, ini, oi) for k, ini, oi, _, _ in CASES}
    print(f"{sum(o['ok'] for o in out)}/{len(out)} pass; outcomes without a design: {sorted(missing) or 'none'}")
    json.dump(out, open(os.path.join(HERE, "data", "zpa2_designs.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
