#!/usr/bin/env python3
"""ZymePlan as frozen, ZP Step 10 (Susan Stepney, 27 Dec 2026; exploratory). Runs the small examples in zymeplan_constructs_zp10.txt with the
frozen interpreter (zymeplan_zp10.py), on the P16 and Par strings with smol's binding sites, and shows the static
checks rejecting some mistakes. These are interpreter outputs only (no smol comparison: the examples are not real
molecules' code, apart from the strings they run on). Writes data/zp10_constructs.json.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp10 as Z  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zp3_parasite as P3  # noqa: E402

TEXT = open(os.path.join(HERE, "zymeplan_constructs_zp10.txt"), encoding="utf-8").read()
DEFS, TXT = Z.load(TEXT)
P16, PAR = P3.SEQ["P16"], P3.SEQ["Par"]
HEAD = P16[:P16.index("WWRE") + 4]
NAMES = {P16: "P16", PAR: "PAR", HEAD: "P16 head"}


def show(s):
    return NAMES.get(s, f"{len(s)} symbols")


# (plan text, A, B, params of the definition it comes from, given parts)
RUNS = [("copyall", P16, PAR, {}), ("copyback(A, B)", P16, PAR, {}),
        ("copycut", P16, PAR, {"K": PAR[:PAR.index("OYHOB")]}),
        ("cut", PAR, P16, {"K": HEAD}), ("cut level 2", PAR, P16, {"K": HEAD, "T": "WWRE"}),
        ("park", P16, PAR, {}), ("mine(A)", P16, PAR, {}), ("copyoff(A, B)", P16, PAR, {})]
BAD = ["{R = A.start}", "copyoff(P, B)", "{A = B + C}", "{R on P}", "bad(X) ≜ {A = X + C}",
       "{B = M1 + U} ; F -> M1.end ; cleave", "{A = P, P.bind = A.bind}",
       "demo ≜ skip", "copyoff(A, B + C)", "demo"]

if __name__ == "__main__":
    print("static checks:", Z.check(TEXT))
    out = []
    for name, A, B, given in RUNS:
        if name == "cut level 2":
            prog = Z.parse(TXT["cut"][1][1], DEFS)[0]
        elif name in TXT and not TXT[name][0]:
            prog = Z.parse(TXT[name][1][0], DEFS)[0]
        else:
            prog = Z.parse(name, DEFS)[0]          # a use, e.g. copyback(A, B)
        st = Z.run(prog, A, B, *SDc.align(A, B), "2222", given)
        r = dict(plan=name, A=show(A), B=show(B), given=list(given), A_after=show(st.S[1]), B_after=show(st.S[0]),
                 products=[show(x) for x in st.L])
        out.append(r)
        print(f"{name:14s} A={r['A']:8s} B={r['B']:8s} -> A: {r['A_after']}, B: {r['B_after']}, products: "
              f"{r['products'] or 'none'}")
    errs = []
    for b in BAD:
        try:
            if b.startswith("bad("):
                Z.check(b)                              # on its own
            else:                                       # added to the constructs file
                Z.check(TEXT + "\n" + (b if "≜" in b else "x-bad ≜ " + b) + "\n")
            e = "no error (unexpected)"
        except Z.ZPError as ex:
            e = str(ex)
        errs.append(dict(text=b, error=e))
        print(f"  {b:40s} -> {e}")
    json.dump(dict(runs=out, static_errors=errs), open(os.path.join(HERE, "data", "zp10_constructs.json"), "w"),
              ensure_ascii=False, indent=1)
    print("done")
