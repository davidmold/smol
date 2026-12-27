#!/usr/bin/env python3
"""ZP Step 1 (Susan Stepney, 26 Dec 2026; exploratory). Checks that the ZP Step 1 syntax (zymeplan.py) covers the
examples so far and means the same as before.

C1  every definition and refinement level in zymeplan_programs.txt parses.
C2  the Step 8 decompiled D programs (srl2_decompile.json founders + all81, and the in vivo screen reactions:
    15,851 cases), translated mechanically into ZP Step 1, reach the same end state as srl2 (which reproduces smol).
C3  the six founder programs (zymeplan_programs.txt) in all 81 POINTERS conditions give the same end state as the
    Step 10 programs P_* (srlu_programs.txt), or both decline.
C4  the three refinement chains: every level reaches smol's end state in every condition where the chain's design
    is what smol does; for each level, how many declarative steps still move a pointer (0 = all are checks).
    Cross-check: the levels of chain 1 in chain 2's conditions.
C5  the 33 Step 9 catalogue designs as hand-written here against the Step 9 text (srl2) on the catalogue's
    reactions: same end state at the fitted k, j; and at k, j in {1, 3} on every reaction (same state or both fail).
Writes data/zymeplan_check.json.
"""
import collections, csv, itertools, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srl2 as D  # noqa: E402
import srlu as U  # noqa: E402
import zymeplan_zp1 as Z  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import spec_design as SD  # noqa: E402
import spec_catalogue as SC  # noqa: E402

DEC = json.load(open(os.path.join(HERE, "data", "srl2_decompile.json")))
SEQ = {r["founder"]: r["seq"] for r in csv.DictReader(open(os.path.join(HERE, "data", "viable_founder_conds.tsv")),
                                                    delimiter="\t")}
DEFS, TXT = Z.load(open(os.path.join(HERE, "zymeplan_programs_zp1.txt"), encoding="utf-8").read())
_, UPROGS = U.load(open(os.path.join(HERE, "srlu_programs.txt")).read())
digits = lambda c: c[1] + c[3] + c[5] + c[7]
end = lambda st: (st.S[1], st.S[0], list(st.L))


def zrun(text, A, B, bind, bindend, cond="2222"):
    return Z.run(Z.parse(text, DEFS)[0], A, B, bind, bindend, cond)


def c1():
    n = 0
    for name, (params, levels) in TXT.items():
        for lv in levels:
            Z.parse(lv, DEFS)
            n += 1
    return dict(definitions=len(TXT), levels=n)


def c2():
    res, bad, trans = collections.Counter(), [], {}
    cases = []
    for key in ("founders", "all81"):
        for r in DEC[key]:
            if r.get("ok"):
                A = SEQ[r["founder"]]
                bind, bindend = SDc.align(A, A)
                cases.append((key, r["text"], A, A, bind, bindend, digits(r["cond"]), None))
    for r in SD.screen_reactions():
        cases.append(("screen", r["text"], r["A"], r["B"], r["bind"], r["bindend"], "2222",
                      (r["A1"], r["B1"], list(r["L"]))))
    for key, text, A, B, bind, bindend, cond, ref in cases:
        if text not in trans:
            trans[text] = Z.from_srlu(U.Parser(text).program()) if text else "skip"
        if ref is None:
            ref = end(D.run(D.Parser(text).program(), A, B, bind, bindend))
        try:
            got = end(zrun(trans[text], A, B, bind, bindend, cond)[0])
        except Z.ZPError as ex:
            got = str(ex)
        ok = got == ref
        res[f"{key} {'same' if ok else 'differs'}"] += 1
        if not ok and len(bad) < 8:
            bad.append((key, text, trans[text], got if isinstance(got, str) else "differs"))
    ex = sorted(trans.items(), key=lambda kv: -len(kv[0]))[:3] + sorted(trans.items(), key=lambda kv: len(kv[0]))[1:4]
    return dict(res=dict(res), n_texts=len(trans), bad=bad, examples=ex)


def c3():
    res, bad = collections.Counter(), []
    for f, A in sorted(SEQ.items()):
        bind, bindend = SDc.align(A, A)
        for c in itertools.product("012", repeat=4):
            cond = "".join(c)
            try:
                ref = end(U.run(UPROGS["P_" + f][1], A, A, bind, bindend, cond))
            except U.SRLUError:
                ref = "declines"
            try:
                got = end(zrun(TXT[f.lower()][1][0], A, A, bind, bindend, cond)[0])
            except Z.ZPError:
                got = "declines"
            k = "both decline" if ref == got == "declines" else ("same" if got == ref else "differ")
            res[k] += 1
            if k == "differ" and len(bad) < 5:
                bad.append((f, cond))
    return dict(res=dict(res), bad=bad)


CHAINS = {"p16-chain": ("P16", "move(W := A.end, F := A.end) ; wr(B) ; cut()"),
          "p16b-chain": ("P16", "move(W := B.end, F := B.end) ; wr(B) ; cut()"),
          "s16-chain": ("S16", "move(W := A.end, F := A.end) ; wr(A) ; cut()")}


def chain_rows(name, A, conds, ref):
    bind, bindend = SDc.align(A, A)
    rows = []
    for i, lv in enumerate(Z.parse(" ⊑ ".join(TXT[name][1]), DEFS)):
        ok, errs, moving, ndecl = 0, collections.Counter(), 0, sum(s[0] == "decl" for s in lv)
        for c in conds:
            try:
                st, mv = Z.run(lv, A, A, bind, bindend, digits(c))
                ok += end(st) == ref[c]
                moving += sum(mv)
                if end(st) != ref[c]:
                    errs["different end state"] += 1
            except Z.ZPError as ex:
                errs[str(ex)[:50]] += 1
        rows.append(dict(level=i + 1, text=TXT[name][1][i], ok=ok, n=len(conds), decl_steps=ndecl,
                         moving_per_case=round(moving / max(1, len(conds)), 2), errs=dict(errs)))
    return rows


def c4():
    out = {}
    for name, (f, design) in CHAINS.items():
        conds = sorted({r["cond"] for r in DEC["all81"] if r.get("ok") and r["founder"] == f and r["text"] == design})
        A = SEQ[f]
        bind, bindend = SDc.align(A, A)
        ref = {c: end(D.run(D.Parser(design).program(), A, A, bind, bindend)) for c in conds}
        out[name] = dict(founder=f, conds=conds, levels=chain_rows(name, A, conds, ref))
    A = SEQ["P16"]
    other = out["p16b-chain"]["conds"]
    bind, bindend = SDc.align(A, A)
    ref = {c: end(D.run(D.Parser(CHAINS["p16b-chain"][1]).program(), A, A, bind, bindend)) for c in other}
    out["cross: p16-chain levels in p16b-chain conditions"] = chain_rows("p16-chain", A, other, ref)
    return out


def c5():
    rx = SC.build()
    hand = {n: TXT[n] for n, *_ in SC.CAT}
    out = []
    for name, spec, design, note in SC.CAT:
        params, levels = hand[name]
        n_fit = n_fit_ok = n_grid = n_grid_ok = 0
        for r in rx:
            fit = SC.captures(design, r) if design else dict(k=None, j=None)
            grid = [fit] if fit else []
            grid += [dict(k=k if "k" in params else None, j=j if "j" in params else None)
                     for k in (1, 3) for j in (1, 3)]
            for g_i, g in enumerate(grid):
                old_t = design
                new_t = name + ("(" + ", ".join(str(g[p]) for p in params) + ")" if params else "")
                for p in ("k", "j"):
                    if g.get(p) is not None:
                        old_t = re.sub(r"\b%s\b" % p, str(g[p]), old_t)
                try:
                    st = D.run(SC.prog(old_t), r["A"], r["B"], r["bind"], r["bindend"])
                    ref = end(st) if st.dead != "maxlen" else "maxlen"
                except (D.SRLError, IndexError, KeyError):
                    ref = "fails"
                try:
                    st, _ = zrun(new_t, r["A"], r["B"], r["bind"], r["bindend"])
                    got = end(st) if st.dead != "maxlen" else "maxlen"
                except Z.ZPError:
                    got = "fails"
                same = got == ref
                if fit and g_i == 0:
                    n_fit += 1; n_fit_ok += same
                else:
                    n_grid += 1; n_grid_ok += same
        out.append(dict(name=name, fitted=f"{n_fit_ok}/{n_fit}", grid=f"{n_grid_ok}/{n_grid}"))
    return out


def chain_level_from_old(name, prog):
    return prog


if __name__ == "__main__":
    R = {}
    R["c1"] = c1(); print("C1 parse:", R["c1"])
    R["c2"] = c2(); print("C2 Step 8 D programs, translated:", R["c2"]["res"], "texts", R["c2"]["n_texts"])
    for b in R["c2"]["bad"]:
        print("   ", b)
    for old, new in R["c2"]["examples"]:
        print("    old:", old, "\n    new:", new)
    R["c3"] = c3(); print("C3 founders x 81 conditions:", R["c3"])
    R["c4"] = c4(); print("C4 refinement chains")
    for k, v in R["c4"].items():
        rows = v["levels"] if isinstance(v, dict) else v
        print("  ", k, f"({len(v['conds'])} conditions)" if isinstance(v, dict) else "")
        for row in rows:
            print(f"     level {row['level']}: {row['ok']}/{row['n']}  decl steps {row['decl_steps']}, "
                  f"moving per case {row['moving_per_case']}  {row['errs'] or ''}")
    R["c5"] = c5()
    bad5 = [x for x in R["c5"] if x["fitted"].split("/")[0] != x["fitted"].split("/")[1]
            or x["grid"].split("/")[0] != x["grid"].split("/")[1]]
    print("C5 catalogue designs:", len(R["c5"]), "designs;", "all agree" if not bad5 else bad5)
    print("   fitted cases:", sum(int(x["fitted"].split("/")[1]) for x in R["c5"]),
          " grid cases:", sum(int(x["grid"].split("/")[1]) for x in R["c5"]))
    json.dump(R, open(os.path.join(HERE, "data", "zymeplan_check_zp1.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
