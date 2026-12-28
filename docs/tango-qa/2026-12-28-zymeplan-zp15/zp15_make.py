#!/usr/bin/env python3
"""ZP Step 15 (Susan Stepney, 28 Dec 2026; exploratory). Writes the 30 ZPA designs in the frozen ZP15 syntax
(zp15_designs.txt). Each becomes a chain:
  stage 1, the specification: its initial and final SStr lines
  stage 2, the design: the ZP Step 12 recast (data/zp12_cast.json), with copies renamed to copy-tree paths
           (ZP Step 14) by following the design symbolically
  stage 3, implementable: stage 2 with every "magic" move lowered by the ZP15 interpreter (R and W moved only
           to F, F placed by a search on its own strand)
Names: the design's parameters (Y, X) for the ZP12 form's A, B.
Usage: zp15_make.py   (ends with "done")
"""
import json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp15 as Z  # noqa: E402

TOKG = re.compile(r"([AB])(?:_(\d+))?(?:\^\{c(\d+)\})?")


def gen_atoms(tex):
    """'A+B_1^{c1} , B , ⊥' -> [[(base, idx, gen)], ...]"""
    out = []
    tex = tex.strip()
    if tex.startswith("{ ") and tex.endswith(" }"):
        tex = tex[2:-2]
    for s in tex.split(" , "):
        s = s.strip()
        out.append([] if s == "⊥" else [(m.group(1), int(m.group(2)) if m.group(2) else None,
                                          int(m.group(3) or 0)) for m in (TOKG.fullmatch(x) for x in s.split("+"))])
    return out


def proj(line, ren):
    """A symbolic line -> the ZP12 (generation) form, strands named A, B."""
    inv = {v: k for k, v in ren.items()}
    return [[(inv[b], i, len(p)) for b, i, p in s] for s in line]


def convert(item):
    ren = {"A": "Y", "B": "X"}
    strands = ["Y", "X"]
    lines = item["stages"][0]["lines"]
    init = gen_atoms(lines[0][1]["tex"])
    init_ast = dict(kind="sstr", strands=[[(ren[b], i, ()) for b, i, g in s] for s in init], line=0)
    st = Z.Sym(init_ast, strands)
    st.trace = []
    out = [init_ast]
    pending = None
    for ln in lines[1:]:
        if ln[0] == "sstr":
            want = gen_atoms(ln[1]["tex"])
            if pending:
                c = pending
                ws, w, Cn = c["ws"], c["w"], c["Cn"]
                T = st.S[ws][w:]
                pick = None
                for j in range(len(T) + 1):
                    if j == 0 and T:
                        continue
                    cand = [list(st.S[0]), list(st.S[1])] + [list(x) for x in st.L]
                    cand[ws] = st.S[ws][:w] + Cn + T[j:]
                    if proj(cand, ren) == want:
                        pick = cand
                        break
                assert pick is not None, (item["label"], ln[1]["tex"])
                Z.copy_finish(st, c, pick, dict(line=0))
                pending = None
            assert proj(st.line(), ren) == want, (item["label"], ln[1]["tex"], st.line())
            out.append(dict(kind="sstr", strands=st.line(), line=0))
            continue
        if ln[0] == "fact":
            raise ValueError("a design with a fact")
        lead, txt = ln[1], ln[2]
        if txt is None:
            m = re.match(r"([RWF]) -> ([RWF])$", lead)
            if m:
                s = dict(kind="jump", X=m.group(1), Y=m.group(2), line=0)
                st.side[s["X"]] = st.side[s["Y"]]
                st.pos[s["X"]][st.side[s["Y"]]] = st.pos[s["Y"]][st.side[s["Y"]]]
            elif lead.startswith("toggle"):
                s = dict(kind="toggle", X=lead.split()[1], line=0)
                st.side[s["X"]] ^= 1
            elif lead == "copy":
                s = dict(kind="copy", p=None, line=0)
                pending = Z.copy_start(st, s)
            elif lead == "cleave":
                s = dict(kind="cleave", line=0)
                Z.cleave(st, s, [])
            elif lead == "skip":
                s = dict(kind="skip", line=0)
            else:
                raise ValueError(lead)
            out.append(s)
            continue
        nm, w = txt["tex"].rsplit(".", 1)
        b, i, g = gen_atoms(nm)[0][0]
        if w == "bind":
            a = (ren[b], None, ())
        else:
            hits = [t for k in (0, 1) for t in st.S[k] if t[0] == ren[b] and t[1] == i and len(t[2]) == g]
            assert len(hits) == 1, (item["label"], txt["tex"], hits)
            a = hits[0]
        p = dict(atom=a, w=w, line=0)
        if lead.startswith("copy to"):
            s = dict(kind="copy", p=p, line=0)
            pending = Z.copy_start(st, s)
        else:
            X = lead.split()[0]
            s = dict(kind="move", X=X, p=p, line=0)
            kk, v = st.place(p, "")
            st.side[X] = kk
            st.pos[X][kk] = v
        out.append(s)
    if out[-1]["kind"] != "sstr":                       # a stage ends with its result
        out.append(dict(kind="sstr", strands=st.line(), line=0))
    return out


def chain_text(head, stages, notes=None):
    """stages: list of step lists -> ZP15 text."""
    parts = []
    for k, steps in enumerate(stages):
        body = []
        for s in steps:
            body.append(Z.step_text(s))
        lead = "  " if k == 0 else "⊑ "
        parts.append(lead + ("\n  ".join(body)))
    return f"{head} ≜\n" + "\n".join(parts) + "\n"


if __name__ == "__main__":
    D = json.load(open(os.path.join(HERE, "data", "zp12_cast.json")))
    blocks = []
    for it in D["items"]:
        if it["group"] != "ZPA designs":
            continue
        name = it["label"].split("(")[0]
        design = convert(it)
        ls = [s for s in design if s["kind"] == "sstr"]
        spec = [ls[0], ls[-1]] if len(ls) > 1 else [ls[0], ls[0]]
        low = Z.lowered(dict(kind="steps", steps=design, line=0), ["Y", "X"])
        stages = [spec, design] + ([low["steps"]] if low and low["steps"] != design else [])
        head = f"{name}(Y, X)" if name != "inert" else "inert"
        if name == "inert":
            stages = [[dict(s, strands=[[("A", None, ())], [("B", None, ())]]) if s["kind"] == "sstr" else s
                       for s in st] for st in stages]
        blocks.append(f"-- {name}: from the ZPA designs (ZP Step 12 recast); stage 3 is stage 2 lowered by the ZP15 "
                      "interpreter\n" * (len(stages) == 3) + chain_text(head, stages))
    text = ("-- ZymePlan ZP Step 15 (Susan Stepney, 28 Dec 2026; exploratory). The 30 ZPA designs in the frozen ZP15\n"
            "-- syntax: stage 1 the specification, stage 2 the design, stage 3 (where needed) the design with its\n"
            "-- magic moves lowered (R and W moved only to F; F placed by a search on its own strand). Written by\n"
            "-- zp15_make.py; checked by zymeplan_zp15.py.\n\n" + "\n".join(blocks))
    open(os.path.join(HERE, "zp15_designs.txt"), "w", encoding="utf-8").write(text)
    iss, res = Z.check(text)
    for e in iss:
        print(e.text())
    print(f"zp15_designs.txt: {len(res)} chains; problems: {Z.summary(iss) or 'none'}")
    # the worked examples: add a lowered final stage where it is needed
    src = open(os.path.join(HERE, "zp15_examples_src.txt"), encoding="utf-8").read()
    lines = src.split("\n")
    defs = Z.parse(src)
    starts = sorted(d["line"] for d in defs)
    ins = {}
    for d in defs:
        if d["kind"] != "def" or d["chain"][-1]["kind"] != "steps":
            continue
        strands = d["params"] or ["A", "B"]
        low = Z.lowered(d["chain"][-1], strands)
        if low and low["steps"] != d["chain"][-1]["steps"]:
            nxt = [s for s in starts if s > d["line"]]
            end = (nxt[0] - 1) if nxt else len(lines)
            while end > d["line"] and (not lines[end - 1].strip() or lines[end - 1].lstrip().startswith("--")):
                end -= 1
            ins[end] = "⊑ " + "\n  ".join(Z.step_text(s) for s in low["steps"]) + \
                       "                 %-- lowered by the ZP15 interpreter" * 0
    out = []
    for k, ln in enumerate(lines, 1):
        out.append(ln)
        if k in ins:
            out.append(ins[k])
    ex = "\n".join(out).replace("Source for zymeplan_examples_zp15.txt: zp15_make.py adds", "Made by zp15_make.py from "
                                "zp15_examples_src.txt, which adds")
    open(os.path.join(HERE, "zymeplan_examples_zp15.txt"), "w", encoding="utf-8").write(ex)
    iss, res = Z.check(ex)
    for e in iss:
        print(e.text())
    print(f"zymeplan_examples_zp15.txt: {len(res)} chains (lowered stages added to {len(ins)}); problems: "
          f"{Z.summary(iss) or 'none'}")
    print("done")
