#!/usr/bin/env python3
"""ZP Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Checks the example zymeplan_example_zp5.txt: every level of each
plan, run on the P16 / Par strings with smol's binding sites, against smol's modal outcome (zp3_parasite.smol, 100
seeds); and the ZymeSpec network properties on the table, in three-valued (Kleene) logic, since a pair the table
leaves out may do anything: a property is undetermined when it depends on an unspecified reaction.
Writes data/zp5_example.json.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp5 as Z  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zp3_parasite as P3  # noqa: E402

TEXT = open(os.path.join(HERE, "zymeplan_example_zp5.txt"), encoding="utf-8").read()
DEFS, TXT = Z.load(TEXT)
TABLE = Z.load_tables(TEXT)["parasite"]
SEQ = {"P16": P3.SEQ["P16"], "PAR": P3.SEQ["Par"]}
MOLS = sorted(SEQ)

AND = lambda a, b: False if (a is False or b is False) else (None if (a is None or b is None) else True)
OR = lambda a, b: True if (a is True or b is True) else (None if (a is None or b is None) else False)
NOT = lambda a: None if a is None else (not a)


def props3(out):
    """out: {(X, Y): (A′, B′, L)} for the specified reactions only."""
    def cnt(z, x, y):
        if (x, y) not in out:
            return None
        A1, B1, L = out[(x, y)]
        return sum(1 for s in (A1, B1) + tuple(L) if s == SEQ[z])
    def cmp(z, x, y, more):
        c = cnt(z, x, y)
        b = (SEQ[x] == SEQ[z]) + (SEQ[y] == SEQ[z])
        return None if c is None else (c > b if more else c < b)
    repl2 = lambda x, y: cmp(y, x, y, True)
    repl1 = lambda x, y: cmp(x, x, y, True)
    repl = lambda x, y: OR(repl2(x, y), repl1(y, x))
    harm = lambda x, y, z: cmp(z, x, y, False)
    harm2 = lambda x, y, z: OR(harm(x, y, z), harm(y, x, z))
    parasitic = lambda p, r: AND(repl(r, p), NOT(repl(p, r)))
    virulent = lambda p, r: AND(parasitic(p, r), harm2(p, r, r))
    mutual = lambda a, b: AND(repl(a, b), repl(b, a))
    hyper = lambda a, b: AND(mutual(a, b), AND(NOT(repl(a, a)), NOT(repl(b, b))))
    show = lambda v: {True: "true", False: "false", None: "undetermined"}[v]
    return {"repl(P16, PAR)": show(repl("P16", "PAR")), "repl(PAR, P16)": show(repl("PAR", "P16")),
            "parasitic(PAR, P16)": show(parasitic("PAR", "P16")), "virulent(PAR, P16)": show(virulent("PAR", "P16")),
            "repl(P16, P16)": show(repl("P16", "P16")), "repl(PAR, PAR)": show(repl("PAR", "PAR")),
            "hypercycle(P16, PAR)": show(hyper("P16", "PAR"))}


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
            st, n_abs = Z.run(Z.parse(lv, DEFS)[0], A, B, bind, bindend, "2222")
            r = (st.S[1], st.S[0], tuple(st.L))
            rows.append(dict(reaction=f"{x} ⋗ {y}", plan=body, level=i + 1, abstract_moves=n_abs, same=r == mode))
            print(f"{x} ⋗ {y} ≜ {body}, level {i + 1}: abstract moves {n_abs}, same as smol's modal outcome "
                  f"({smol[key][mode]}/100 seeds): {r == mode}")
        out[(x, y)] = r
    P = props3(out)
    print("ZymeSpec on the table (unspecified pairs may do anything):")
    for k, v in P.items():
        print(f"  {k:24s} {v}")
    json.dump(dict(rows=rows, props=P), open(os.path.join(HERE, "data", "zp5_example.json"), "w"),
              ensure_ascii=False, indent=1)
    print("done")
