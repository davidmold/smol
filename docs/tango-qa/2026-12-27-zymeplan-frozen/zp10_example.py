#!/usr/bin/env python3
"""ZymePlan as frozen, ZP Step 10 (Susan Stepney, 27 Dec 2026; exploratory). The ZP Step 5 parasite example in the frozen syntax
(zymeplan_example_zp10.txt, run by zymeplan_zp10.py, a copy of zymeplan.py as frozen). Every level of each plan is run on the P16 / Par strings with smol's
binding sites and compared with smol's modal outcome (zp3_parasite.smol, 100 seeds). The parts a plan leaves to the
implementation (its tags) are given here, from P16's and Par's actual code; ZymeSpec on the table is in three-valued
logic as in ZP Step 5 (zp5_example.props3). Also checks that placing F only before a copy is an error at the cleave, and that
toggle returns a pointer to where it last was on the other strand.
Writes data/zp10_example.json.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp10 as Z  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zp3_parasite as P3  # noqa: E402
import zp5_example as P5  # noqa: E402

TEXT = open(os.path.join(HERE, "zymeplan_example_zp10.txt"), encoding="utf-8").read()
DEFS, TXT = Z.load(TEXT)
TABLE = Z.load_tables(TEXT)["parasite"]
SEQ = {"P16": P3.SEQ["P16"], "PAR": P3.SEQ["Par"]}
HEAD = SEQ["P16"][:SEQ["P16"].index("WWRE") + 4]        # P16's head, up to the site where Par cuts
# the implementation's choices, per plan level
GIVEN = {"replicase": [{}, {"T": "OYHOB"}, {"T": "OYHOB"}],  # Par ends in the tag OYHOB, which P16 copies up to
         "virulent": [{"K": HEAD}, {"T": "WWRE"}]}       # Par cuts P16 just past WWRE

if __name__ == "__main__":
    smol = P3.smol()
    nm = {"P16": "P16", "PAR": "Par"}
    out, rows = {}, []
    for x, op, y, body in TABLE:
        A, B = SEQ[x], SEQ[y]
        bind, bindend = SDc.align(A, B)
        key = f"{nm[x]} ⋗ {nm[y]}"
        mode = smol[key].most_common(1)[0][0]
        for i, lv in enumerate(TXT[body][1]):
            st = Z.run(Z.parse(lv, DEFS)[0], A, B, bind, bindend, "2222", GIVEN[body][i])
            r = (st.S[1], st.S[0], tuple(st.L))
            rows.append(dict(reaction=f"{x} ⋗ {y}", plan=body, level=i + 1, given=GIVEN[body][i], same=r == mode))
            print(f"{x} ⋗ {y} ≜ {body}, level {i + 1}, given {GIVEN[body][i] or '-'}: same as smol's modal outcome "
                  f"({smol[key][mode]}/100 seeds): {r == mode}")
        out[(x, y)] = r
    P5.SEQ = SEQ
    P = P5.props3(out)
    print("ZymeSpec on the table (unspecified pairs may do anything):")
    for k, v in P.items():
        print(f"  {k:24s} {v}")
    # item 3: F must be placed again after a copy
    bad = "W -> A.end ; F -> A.end ; R -> B.start ; copy to B.end ; cleave"
    A, B = SEQ["P16"], SEQ["PAR"]
    try:
        Z.run(Z.parse(bad, DEFS)[0], A, B, *SDc.align(A, B))
        item3 = "no error (unexpected)"
    except Z.ZPError as e:
        item3 = f"error: {e}"
    print(f"F placed before the copy only: {item3}")
    # a split the implementation has not fixed is ambiguous
    try:
        Z.run(Z.parse("{B = H + T + U} ; F -> T.end ; cleave", DEFS)[0], B, A, *SDc.align(B, A))
        amb = "no error (unexpected)"
    except Z.ZPError as e:
        amb = f"error: {e}"
    print(f"virulent level 2 with no parts given: {amb}")
    # item 7: toggle returns a pointer to where it last was on the other strand
    A, B = SEQ["P16"], SEQ["PAR"]
    try:
        Z.run(Z.parse("{A = P} ; F -> B.end ; F -> A.start ; toggle F ; {F @ B.end} ; toggle F ; {F @ P.start}",
                      DEFS)[0], A, B, *SDc.align(A, B))
        tog = "holds"
    except Z.ZPError as e:
        tog = f"fails: {e}"
    print(f"F -> B.end ; F -> A.start ; toggle F ; {{F @ B.end}} ; toggle F ; {{F @ A.start}}: {tog}")
    json.dump(dict(rows=rows, props=P, item3=item3, unfixed_split=amb, toggle=tog),
              open(os.path.join(HERE, "data", "zp10_example.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
