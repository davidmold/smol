#!/usr/bin/env python3
"""ZP Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Runs the reaction table parasite-pair (zymeplan_programs.txt):
each entry's plan with A = the first molecule's string and B = the second's (smol's binding sites), compares each
end state with smol's modal outcome (zp3_parasite.smol, 100 seeds), and evaluates the ZymeSpec network properties on
the table. Writes data/zp5_table.json.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp5 as Z  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zp3_parasite as P3  # noqa: E402

TEXT = open(os.path.join(HERE, "zymeplan_programs.txt"), encoding="utf-8").read()
DEFS, _ = Z.load(TEXT)
TABLE = Z.load_tables(TEXT)["parasite-pair"]
NAME = {"P16": "P16", "PAR": "Par"}          # table names -> zp3_parasite's names
SEQ = {k: P3.SEQ[v] for k, v in NAME.items()}

if __name__ == "__main__":
    smol = P3.smol()
    mode = {k: v.most_common(1)[0][0] for k, v in smol.items()}
    zt, rows = {}, []
    for x, op, y, body in TABLE:
        A, B = SEQ[x], SEQ[y]
        bind, bindend = SDc.align(A, B)
        st, _ = Z.run(Z.parse(body, DEFS)[0], A, B, bind, bindend, "2222")
        key = f"{NAME[x]} ⋗ {NAME[y]}"
        zt[key] = (st.S[1], st.S[0], tuple(st.L))
        rows.append(dict(entry=f"{x} {op} {y} ≜ {body}", same_as_smol_mode=zt[key] == mode[key],
                         smol_share=smol[key][mode[key]] / sum(smol[key].values())))
        print(f"{x} {op} {y} ≜ {body:16s} ZymePlan = smol's modal outcome: {zt[key] == mode[key]} "
              f"(that outcome in {smol[key][mode[key]]}/{sum(smol[key].values())} smol seeds)")
    props = P3.props(zt)
    for k, v in props.items():
        print(f"  {k:24s} {v}")
    json.dump(dict(rows=rows, props=props), open(os.path.join(HERE, "data", "zp5_table.json"), "w"),
              ensure_ascii=False, indent=1)
    print("done")
