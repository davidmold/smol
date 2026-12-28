#!/usr/bin/env python3
"""ZP Step 15 (Susan Stepney, 28 Dec 2026; exploratory). Small changes to the worked plans that introduce errors
of each kind, and what the ZP15 interpreter (zymeplan_zp15.py) says about them. Also checks that the unchanged
plans pass, and lists the length conditions the designs' copies need.
Writes data/zp15_errors.json and zp15_errors.md.   Usage: zp15_errors.py   (ends with "done")
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp15 as Z  # noqa: E402

EX = open(os.path.join(HERE, "zymeplan_examples_zp15.txt"), encoding="utf-8").read()
SRC = open(os.path.join(HERE, "zp15_examples_src.txt"), encoding="utf-8").read()
DES = open(os.path.join(HERE, "zp15_designs.txt"), encoding="utf-8").read()

# (kind, what, base text, old, new)
CASES = [
    ("syntax", "an SStr line without its closing brace", EX,
     "  { Y+X^1 , X }\n  F -> X^1.start               %-- where to cleave",
     "  { Y+X^1 , X\n  F -> X^1.start               %-- where to cleave"),
    ("syntax", "a misspelt arrow", EX, "  R -> X.start                 %-- where reading starts",
     "  R => X.start                 %-- where reading starts"),
    ("syntax", "an unknown step", EX, "  copy to X.end                %-- how much to copy: all of X",
     "  copy upto X.end              %-- how much to copy: all of X"),
    ("syntax", "a fact without sem: or req:", EX, "{ sem: R @ X.bind }", "{ R @ X.bind }"),
    ("static", "a copy in the initial line", EX, "copyall ≜\n  { A , B }", "copyall ≜\n  { A , B^1 }"),
    ("static", "a copy not followed by an SStr line", EX,
     "copy to B_2.end\n  { A+B_1^1+B_2^1 , B_1+B_2 }\n  F -> B_1^1.start ; cleave",
     "copy to B_2.end\n  F -> B_1^1.start ; cleave"),
    ("static", "an index on an undivided strand", EX, "  F -> X^1.start               %-- where to cleave",
     "  F -> X_1^1.start             %-- where to cleave"),
    ("static", "an atom the initial line does not have", EX, "  F -> B_1.end                 %-- Par cuts",
     "  F -> B_3.end                 %-- Par cuts"),
    ("static", "a use of an undefined plan", EX, "replicase ≜ copyoff(A, B)", "replicase ≜ copyof(A, B)"),
    ("static", "a use with the wrong number of arguments", EX, "copyback(Y, X) ≜ copyoff(X, Y)",
     "copyback(Y, X) ≜ copyoff(X)"),
    ("static", "a reserved name as a parameter", EX, "copyback(Y, X) ≜ copyoff(X, Y)",
     "copyback(A, X) ≜ copyoff(X, A)"),
    ("dynamic", "a place on a released atom", EX, "  F -> B_1.end ; cleave\n  { A , B_1 , B_1^1+B_2^1 , B_2 }",
     "  F -> B_1^1.end ; cleave\n  { A , B_1 , B_1^1+B_2^1 , B_2 }"),
    ("dynamic", "F not placed again after a copy", EX,
     "  { Y+X^1 , X }\n  F -> X^1.start\n  cleave\n  { Y , X , X^1 }\n\n-- the parasite",
     "  { Y+X^1 , X }\n  cleave\n  { Y , X , X^1 }\n\n-- the parasite"),
    ("dynamic", "an SStr line the copy cannot make", EX,
     "  copy to X.end                %-- how much to copy: all of X\n  { Y+X^1 , X }",
     "  copy to X.end                %-- how much to copy: all of X\n  { Y , X+X^1 }"),
    ("dynamic", "a sem: fact that does not hold", EX, "{ sem: R @ X.bind }", "{ sem: R @ X.end }"),
    ("dynamic", "R at a binding site with no req:", EX,
     "⊑ { req: X.bind = X.start }    %-- needed by toggle R; ZymeCode's binding must give it\n",
     "⊑ "),
    ("dynamic", "a req: that cannot hold", EX, "{ req: X.bind = X.start }", "{ req: X.start = X.end }"),
    ("dynamic", "a copy whose stop is behind R", EX,
     "  R -> X.start                 %-- where reading starts\n  copy to X.end",
     "  R -> X.end                   %-- where reading starts\n  copy to X.start"),
    ("dynamic", "a step after the reaction has ended", DES,
     "releaseall(Y, X) ≜\n  { Y , X }\n  { ⊥ , X , Y }\n⊑ { Y , X }\n  F -> Y.start\n  cleave\n  { ⊥ , X , Y }",
     "releaseall(Y, X) ≜\n  { Y , X }\n  { ⊥ , X , Y }\n⊑ { Y , X }\n  F -> Y.start\n  cleave\n  { ⊥ , X , Y }\n"
     "  F -> X.start\n  cleave\n  { ⊥ , ⊥ , Y , X }"),
    ("dynamic", "a cleave at the end of a strand (Susan's ZP12 typo)", EX,
     "  { Y+X^1 , X }\n  F -> X^1.start               %-- where to cleave",
     "  { Y+X^1 , X }\n  F -> X^1.end                 %-- where to cleave"),
    ("refinement", "a later stage that drops a design line", EX,
     "⊑ { Y , X }\n  { Y+X^1 , X }                %-- design",
     "⊑ { Y , X }\n  { X^1+Y , X }                %-- design"),
    ("refinement", "a specification the plan does not meet", EX,
     "recopy ≜\n  { A , B }\n  { A+B^1 , B+B^{1,1} }", "recopy ≜\n  { A , B }\n  { A+B^1 , B+B^1 }"),
    ("implementation", "the worked examples before lowering (final stages with high-level moves)", SRC, None, None),
    ("implementation", "a move of F to another pointer", EX, "  W -> F                       %-- W at Y.end",
     "  F -> W                       %-- W at Y.end"),
]


def apply(base, old, new):
    if old is None:
        return base
    assert base.count(old) >= 1, old
    return base.replace(old, new, 1)


if __name__ == "__main__":
    base_ok = {n: Z.summary(Z.check(t)[0]) for n, t in (("examples", EX), ("designs", DES))}
    print("unchanged:", base_ok)
    out = []
    for kind, what, base, old, new in CASES:
        text = apply(base, old, new)
        iss, _ = Z.check(text)
        msgs = [e.text() for e in iss]
        out.append(dict(kind=kind, what=what, old=old, new=new, messages=msgs, kinds=sorted({e.kind for e in iss})))
        print(f"\n== {kind}: {what}")
        if old is not None:
            print("   change:  " + old.strip().split("\n")[0] + "   ->   " + new.strip().split("\n")[0])
        for m in msgs:
            print("   " + m.replace("\n", "\n   "))
        if kind not in {e.kind for e in iss}:
            print(f"   (NOTE: no {kind} problem reported)")
    # the copies' length conditions in the designs
    _, res = Z.check(DES)
    derived = {n: [d for s in r["stages"] for d in s.get("derived", [])] for n, r in res.items()}
    print("\nlength conditions the designs' copies need (from the SStr lines after each copy):")
    for n, ds in derived.items():
        if ds:
            print(f"  {n}: " + "; ".join(sorted(set(x.split('  (')[0] for x in ds))))
    json.dump(dict(base=base_ok, cases=out, derived=derived), open(os.path.join(HERE, "data", "zp15_errors.json"), "w"),
              ensure_ascii=False, indent=1)
    import html as H
    md = ["## ZP Step 15 results\n",
          "Made by `zp15_errors.py` with the ZP15 interpreter `zymeplan_zp15.py` (exploratory design work). The unchanged "
          f"plans pass with no problems: `zymeplan_examples_zp15.txt` (11 chains) and `zp15_designs.txt` (30 chains).",
          "Each case below makes one small change to a plan and shows what the interpreter says. Kinds of problem: "
          "syntax, static, dynamic (symbolic execution), refinement, implementation (the final stage is not implementable).\n"]
    for c in out:
        body = [f"<b>{H.escape(c['kind'])}: {H.escape(c['what'])}</b>"]
        if c["old"] is not None:
            body += ["- " + H.escape(x) for x in c["old"].strip("\n").split("\n")]
            body += ["+ " + H.escape(x) for x in c["new"].strip("\n").split("\n")]
        body.append("")
        body += [H.escape(m) for m in c["messages"]]
        md.append("<pre>" + "\n".join(body) + "</pre>\n")
    md.append("**Length conditions** the designs' copies need, read from the SStr line after each copy:\n")
    for n, ds in derived.items():
        if ds:
            md.append(f"- {n}: " + "; ".join(sorted(set(x.split('  (')[0] for x in ds))))
    open(os.path.join(HERE, "zp15_page.md"), "w", encoding="utf-8").write("\n".join(md) + "\n")
    print("done")
