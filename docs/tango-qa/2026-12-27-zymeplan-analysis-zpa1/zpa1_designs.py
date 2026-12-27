#!/usr/bin/env python3
"""ZPA Step 1 (Susan Stepney, 27 Dec 2026; exploratory). Checks the abstracted ZymePlan designs (zpa1_designs.txt,
frozen syntax, zymeplan_zp10.py) against the observed reactions (data/zpa1_explore.json: smol in vitro, mutation
off, the same outcome in all 20 seeds for every reaction).

Each case is one reaction (an example of zpa1_explore.py, numbered from 1, in one initiation) and the design that
describes it, with its parts given as slices of the starting strings: the implementation's choice, read off the
observed molecules. A case passes when the design gives smol's outcome [A', B'] + L exactly. The decompiled stage
of every reaction (zpa1_explore.py) is the most concrete stage under its design; it was checked there.
Writes data/zpa1_designs.json.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp10 as Z  # noqa: E402

TEXT = open(os.path.join(HERE, "zpa1_designs.txt"), encoding="utf-8").read()
DEFS, TXT = Z.load(TEXT)

# (example number, initiator, design use, {part: (strand, start, end)} on the starting strings; end None = to the end)
CASES = [
    (1, "A", "regrow(A, B)", {"E": ("B", 0, 1), "Q": ("B", 0, 35)}),
    (11, "A", "regrow-onto(A, B)", {"E": ("B", 0, 1), "Q": ("B", 0, None)}),
    (6, "B", "regrow-from(A, B)", {"E": ("B", 0, 1), "Q": ("B", 0, 55), "Z": ("A", 0, 14)}),
    (9, "A", "regrow-over(A, B)", {"E": ("B", 0, 1), "Q": ("B", 0, 55), "Z": ("A", 0, 14), "V": ("A", 0, 55)}),
    (2, "A", "copyoff(A, B)", {}),
    (15, "A", "copyoff(A, B)", {}),
    (3, "A", "shed(A, B)", {"H": ("A", 0, 10)}),
    (3, "B", "shed(A, B)", {"H": ("A", 0, 10)}),
    (7, "A", "shed(A, B)", {"H": ("A", 0, 8)}),
    (7, "B", "shed(A, B)", {"H": ("A", 0, 8)}),
    (13, "B", "shed(A, B)", {"H": ("A", 0, 10)}),
    (13, "A", "shedpart(A, B)", {"H": ("A", 0, 10), "S": ("B", 7, None)}),
    (8, "A", "shedall(A, B)", {}),
    (12, "A", "retail(A, B)", {"K": ("B", 0, 4)}),
    (10, "A", "retail(A, B)", {"K": ("B", 0, 16)}),
    (5, "A", "retailpart(A, B)", {"K": ("B", 0, 19), "S": ("A", 19, None)}),
    (14, "B", "retailpart(A, B)", {"K": ("B", 0, 34), "S": ("A", 32, None)}),
    (4, "A", "retail2(A, B)", {"K": ("B", 0, 3)}),
    (14, "A", "retailpart2(A, B)", {"K": ("B", 0, 34), "J": ("B", 34, 35), "S": ("A", 13, None)}),
    (12, "B", "inert", {}),
]

if __name__ == "__main__":
    print("static check:", Z.check(TEXT))
    R = json.load(open(os.path.join(HERE, "data", "zpa1_explore.json")))
    covered = {(i + 1, ini) for i, r in enumerate(R) for ini in r["by_initiator"]}
    out = []
    for k, ini, use, parts in CASES:
        r = R[k - 1]
        e, q = r["ex"], r["by_initiator"][ini]
        A, B = e["seq1"], e["seq0"]
        s = {"A": A, "B": B}
        name = use.split("(")[0]
        given = {f"{p}~{name}": s[st][a:b] for p, (st, a, b) in parts.items()}
        bind, bindend = {1: q["bind"][0], 0: q["bind"][1]}, {1: q["bindend"][0], 0: q["bindend"][1]}
        try:
            st = Z.run(Z.parse(use, DEFS)[0], A, B, bind, bindend, "2222", given)
            got = [st.S[1], st.S[0], list(st.L)]
            ok, err = got == q["mode"], ""
        except Z.ZPError as ex:
            ok, err = False, str(ex)
        out.append(dict(example=k, world=e["world"], rel=e["rel"], initiator=ini, design=use,
                        parts={p: s[st_][a:b] for p, (st_, a, b) in parts.items()}, ok=ok, err=err))
        print(f"#{k:2d} {e['world']} {e['rel']:8s} initiator {ini}: {use:22s} gives smol's outcome: {ok} {err}")
    missing = covered - {(k, ini) for k, ini, _, _ in CASES}
    print(f"{sum(o['ok'] for o in out)}/{len(out)} pass; reactions without a design: {sorted(missing) or 'none'}")
    json.dump(out, open(os.path.join(HERE, "data", "zpa1_designs.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
