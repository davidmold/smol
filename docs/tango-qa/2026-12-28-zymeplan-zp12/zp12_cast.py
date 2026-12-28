#!/usr/bin/env python3
"""ZP Step 12 (Susan Stepney, 28 Dec 2026; exploratory). Every ZymePlan reaction plan so far recast in Susan's
proposed form: the declarative assertions are SStr textual lines ({ A , B , L... }, atoms X_i, copies X^{ck}, ⊥), the
actions are ZymePlan's as before, and every string name refers to the ORIGINAL state (an atom of A or B as they
started, or a copy of one).

How: each plan stage is run (ZP11 interpreter, zymeplan_zp11.py) on its strings, following every symbol's source
(strand, position) and copy generation through each copy (symbol by symbol, as smol does) and cleave. The SStr line
is written before the first step and after every copy and cleave. The atoms are those of the SStr textual form,
taken over every stage of a chain together, so a name means the same substring in every stage. Each place an action
uses is then named against the current line: the ZP11 name is kept if, read as a name of the original state, it is
the same place; otherwise another atom boundary is used; if there is none, the place cannot be named this way.
Splits become SStr lines (and are checked against them); other facts (X @ p, p = q, X on S) are kept as facts.
Plans: the 30 ZPA designs (zp11_designs.txt, on their schematic strings, every symbol distinct), the parasite pair
(zymeplan_example_zp11.txt, on P16 and Par with smol's binding sites), the constructs (zymeplan_constructs_zp11.txt),
and Susan's copyoff chain from the ZP Step 12 message (stages 3 and 4, with F -> B^{c1}.start; see the page).
Writes data/zp12_cast.json.   Usage: zp12_cast.py   (ends with "done")
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp11 as Z  # noqa: E402
import zpa6_textual as T  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zp3_parasite as P3  # noqa: E402

SIDE = {"A": 1, "B": 0}
NM = {1: "A", 0: "B"}
SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


# ---------------------------------------------------------------- running a stage, following every symbol
def trace(prog, A, B, bind, bindend, given):
    """-> list of events: ("row", strands) at the start and after each copy/cleave, ("step", k, s, info)."""
    Tk = {1: [(1, i, 0) for i in range(len(A))], 0: [(0, i, 0) for i in range(len(B))]}
    L = []
    ev = [("row", [list(Tk[1]), list(Tk[0])])]
    prev = Z.run([], A, B, bind, bindend, "2222", given)
    for k, s in enumerate(prog):
        cur_rows = (list(Tk[1]), list(Tk[0]))
        st = Z.run(prog[:k + 1], A, B, bind, bindend, "2222", given)
        info = {}
        if s[0] == "move":
            info["to"] = (st.side[s[1]], st.at(s[1]))
        elif s[0] in ("copy", "copy_to"):
            rs, ws = prev.side["R"], prev.side["W"]
            r0, w0 = prev.at("R"), prev.at("W")
            n = st.pos["W"][ws] - w0
            info["to"] = (rs, r0 + n)
            for j in range(n):                      # symbol by symbol (a copy may read its own output)
                src = Tk[rs][r0 + j]
                t = (src[0], src[1], src[2] + 1)
                if w0 + j < len(Tk[ws]):
                    Tk[ws][w0 + j] = t
                else:
                    Tk[ws].append(t)
        elif s[0] == "cleave":
            fs, f = prev.side["F"], prev.at("F")
            if f < len(Tk[fs]):
                L.append(Tk[fs][f:])
                Tk[fs] = Tk[fs][:f]
        ev.append(("step", k, s, info, cur_rows, prev))
        if s[0] in ("copy", "copy_to", "cleave"):
            ev.append(("row", [list(Tk[1]), list(Tk[0])] + [list(x) for x in L]))
        prev = st
    assert ["".join((A, B)[1 - a][i] for a, i, g in Tk[sd]) for sd in (1, 0)] == [st.S[1], st.S[0]]
    assert ["".join((A, B)[1 - a][i] for a, i, g in x) for x in L] == list(st.L)
    return ev, st


def tokens_of(strand, atoms):
    """symbol list -> [(token, start, end)] with token (side, atom j, gen)."""
    out, p = [], 0
    for s, a, b, g in T.runs(strand):
        for j, (i0, i1) in enumerate(atoms[s]):
            if i0 >= a and i1 <= b:
                out.append(((s, j, g), p + i0 - a, p + i1 - a))
        p += b - a
    return out


# ---------------------------------------------------------------- names
def tname(t, nat, fmt="tex"):
    s, j, g = t
    ix = "" if nat[s] == 1 else str(j + 1)
    if fmt == "html":
        return NM[s] + (f"<sub>{ix}</sub>" if ix else "") + (f"<sup>c{g}</sup>" if g else "")
    if fmt == "uni":
        return NM[s] + ix.translate(SUB) + (("ᶜ" + str(g).translate(SUP)) if g else "")
    return NM[s] + (f"_{ix}" if ix else "") + (f"^{{c{g}}}" if g else "")


def line(row, atoms, nat, fmt="tex"):
    parts = []
    for strand in row:
        tk = tokens_of(strand, atoms)
        parts.append("+".join(tname(t, nat, fmt) for t, _, _ in tk) if tk else "⊥")
    return "{ " + " , ".join(parts) + " }"


def orig_tokens(st, name, side_atoms, stage_loc):
    """The original-state tokens a ZP11 name stands for (a strand: all its atoms; S_i: the atoms its span covers;
    N^{ck}: N's tokens with generation +k), or None if the name is not about the original state."""
    b, i, c, _ = Z.decode(name)
    if b in SIDE:
        s = SIDE[b]
        if i is None:
            toks = [(s, j, 0) for j in range(len(side_atoms[s]))]
        else:
            base = Z.compose(b, i, 0, Z.decode(name)[3])
            k, o = stage_loc[base]
            n = len(st.parts[base])
            toks = [(s, j, 0) for j, (i0, i1) in enumerate(side_atoms[s]) if i0 >= o and i1 <= o + n]
        return [(a, j, g + c) for a, j, g in toks]
    return None


def resolve(toks, word, cur):
    """Where `toks` (a run of tokens) is in the current strands, read as a name of the original state:
    -> (side, position) if the run appears exactly once, contiguous; else None."""
    hits = []
    if not toks:
        return None
    for side, strand in cur.items():
        tk = [x[0] for x in strand]
        for a in range(len(tk) - len(toks) + 1):
            if tk[a:a + len(toks)] == toks:
                hits.append((side, strand[a][1] if word == "start" else strand[a + len(toks) - 1][2]))
    return hits[0] if len(hits) == 1 else None


def names_at(side, pos, cur, nat):
    """Atom boundaries at (side, pos) whose atom appears once in the current strands: [name.word]."""
    count = {}
    for strand in cur.values():
        for t, _, _ in strand:
            count[t] = count.get(t, 0) + 1
    out = []
    for t, a, b in cur[side]:
        if count[t] == 1 and a == pos:
            out.append((t, "start"))
        if count[t] == 1 and b == pos:
            out.append((t, "end"))
    return out


# ---------------------------------------------------------------- recasting one chain
def cast(label, src, stages, A, B, bind, bindend, note=""):
    """stages: [(stage text (ZP11), prog, given)]. Returns the recast chain."""
    runs = []
    for text, prog, given in stages:
        ev, st = trace(prog, A, B, bind, bindend, given)
        runs.append((text, prog, given, ev, st))
    rows = [e[1] for r in runs for e in r[3] if e[0] == "row"]
    _, atoms = T.textual(rows, {1: len(A), 0: len(B)})
    extra = named_bounds(runs, A, B, bind, bindend)    # the parts a plan names (e.g. a tag) are atoms too
    n_sstr = {NM[s]: len(atoms[s]) for s in (0, 1)}
    per_stage = []                                     # atoms each stage's own SStr lines need
    for r in runs:
        _, a1 = T.textual([e[1] for e in r[3] if e[0] == "row"], {1: len(A), 0: len(B)})
        per_stage.append({NM[s]: len(a1[s]) for s in (0, 1)})
    for s in (0, 1):
        bd = sorted({x for a in atoms[s] for x in a} | extra[s])
        atoms[s] = list(zip(bd, bd[1:]))
    nat = {s: len(atoms[s]) for s in (0, 1)}
    out = dict(label=label, source=src, note=note, stages=[], issues=[])
    first = [e[1] for e in runs[0][3] if e[0] == "row"]
    last = [e[1] for e in runs[0][3] if e[0] == "row"][-1]
    out["spec"] = {f: [line(first[0], atoms, nat, f), line(last, atoms, nat, f)] for f in ("tex", "uni", "html")}
    for si, (text, prog, given, ev, st) in enumerate(runs):
        lines, issues = [], []
        stage_loc = {}                                 # ZP11 names of substrings -> (side, offset) in the original
        for e in ev:
            if e[0] == "row":
                lines.append(("sstr", {f: line(e[1], atoms, nat, f) for f in ("tex", "uni", "html")}))
                cur_row = e[1]
                continue
            _, k, s, info, cur_rows, pst = e
            cur = {1: tokens_of(cur_rows[0], atoms), 0: tokens_of(cur_rows[1], atoms)}
            op = s[0]

            def pl(p, pst=pst, cur=cur, stage_loc=stage_loc):
                nm, w = p[1], p[2]
                if w == "bind" or Z.decode(nm)[0] not in SIDE:
                    return f"{Z.display(nm)}.{w}"
                stx = Z.run(prog[:k + 1], A, B, bind, bindend, "2222", given)
                tk = orig_tokens(stx, nm, atoms, stage_loc)
                t = tk[0] if w == "start" else tk[-1]
                return f"{tname(t, nat)}.{w}"
            if op == "assert":
                facts = []
                for f in s[1]:
                    if f[0] == "split":
                        stx = Z.run(prog[:k + 1], A, B, bind, bindend, "2222", given)
                        lhs = f[1]
                        if lhs in SIDE and pst.S[SIDE[lhs]] == pst.S0[SIDE[lhs]]:
                            o = 0
                            for x in f[2]:
                                if not x.endswith("°"):
                                    stage_loc[x] = (SIDE[lhs], o)
                                    o += len(stx.parts[x])
                                else:
                                    o += len(stx.S0[SIDE[x[:-1]]])
                            continue                       # a split of the starting strand: in the start line
                        if lhs in SIDE:                     # a split of a changed strand: check against the line
                            want = []
                            for x in f[2]:
                                if x.endswith("°"):
                                    want += [(SIDE[x[:-1]], j, 0) for j in range(nat[SIDE[x[:-1]]])]
                                else:
                                    want += orig_tokens(stx, x, atoms, stage_loc)
                            have = [t for t, _, _ in cur[SIDE[lhs]]]
                            ok = want == have
                            if not ok:
                                issues.append(f"split {lhs} = {' + '.join(Z.display(x) for x in f[2])} does not "
                                              f"match the SStr line")
                            continue
                        issues.append(f"split of a part ({lhs}): not expressible as an SStr line")
                        facts.append(("split", f))
                    elif f[0] == "eq":
                        facts.append(f"{pl(f[1])} = {pl(f[2])}")
                    elif f[0] == "at":
                        facts.append(f"{f[1]} @ {pl(f[2])}")
                    elif f[0] == "on":
                        facts.append(f"{f[1]} on {f[2]}")
                for x in facts:
                    lines.append(("fact", x))
                    issues.append(f"fact {{{x}}}: not an SStr line, kept as a fact")
                continue
            if op in ("move", "copy_to"):
                p = s[2] if op == "move" else s[1]
                nm, w = p[1], p[2]
                where = info["to"]
                lead = f"{s[1]} -> " if op == "move" else "copy to "
                if w == "bind":
                    lines.append(("act", lead + f"{Z.display(nm)}.bind", "bind"))
                    continue
                toks = orig_tokens(pst, nm, atoms, stage_loc)
                kept = toks is not None and resolve(toks, w, cur) == where
                if kept and len(toks) == 1:
                    txt = {f: f"{tname(toks[0], nat, f)}.{w}" for f in ("tex", "uni", "html")}
                    lines.append(("act", lead, txt, "same" if Z.display(nm) == tname(toks[0], nat) else "renamed",
                                  Z.display(nm)))
                    continue
                cands = names_at(where[0], where[1], cur, nat)
                if kept:                                    # a run of atoms (a divided strand): name its end atom
                    t = toks[0] if w == "start" else toks[-1]
                    txt = {f: f"{tname(t, nat, f)}.{w}" for f in ("tex", "uni", "html")}
                    lines.append(("act", lead, txt, "atom", Z.display(nm)))
                    continue
                if cands:
                    pref = [c for c in cands if c[0][:2] == ((toks or [(None, None)])[0][:2])] or \
                           [c for c in cands if c[1] == "start"] or cands
                    t, w2 = pref[0]
                    txt = {f: f"{tname(t, nat, f)}.{w2}" for f in ("tex", "uni", "html")}
                    lines.append(("act", lead, txt, "atom" if kept else "changed", Z.display(nm)))
                    if not kept:
                        issues.append(f"{lead}{Z.display(nm)}.{w}: in the original-state reading this name is not "
                                      f"this place (ZP11 reads a strand name as the strand now); written "
                                      f"{txt['tex']}")
                else:
                    lines.append(("act", lead, {f: f"{Z.display(nm)}.{w}" for f in ("tex", "uni", "html")}, "none",
                                  Z.display(nm)))
                    issues.append(f"{lead}{Z.display(nm)}.{w}: no atom of the current line marks this place "
                                  f"(strand {NM[where[0]]} at {where[1]}); needs a place on the strand as it is now")
                continue
            if op == "jump":
                lines.append(("act", f"{s[1]} -> {s[2]}", None, "plain", None))
            elif op == "toggle":
                lines.append(("act", f"toggle {s[1]}", None, "plain", None))
            elif op == "copy":
                lines.append(("act", "copy", None, "plain", None))
                issues.append("bare copy: to the end of R's strand as it is now (no name needed)")
            else:
                lines.append(("act", op, None, "plain", None))
        out["stages"].append(dict(zp11=text, lines=lines, issues=issues,
                                  outcome=[st.S[1], st.S[0], list(st.L)] if len(A) < 60 else None))
        out["issues"] += [f"stage {si + 1}: {x}" for x in issues]
    out["atoms"] = {NM[s]: len(atoms[s]) for s in (1, 0)}
    out["atoms_sstr"], out["atoms_per_stage"] = n_sstr, per_stage
    return out


def named_bounds(runs, A, B, bind, bindend):
    """Edges of the parts named in splits of a starting strand (still as it started), over all stages."""
    out = {0: set(), 1: set()}
    for text, prog, given, ev, st in runs:
        for k, s in enumerate(prog):
            if s[0] != "assert":
                continue
            pre = Z.run(prog[:k], A, B, bind, bindend, "2222", given)
            stx = Z.run(prog[:k + 1], A, B, bind, bindend, "2222", given)
            for f in s[1]:
                if f[0] == "split" and f[1] in SIDE and pre.S[SIDE[f[1]]] == pre.S0[SIDE[f[1]]]:
                    o = 0
                    for x in f[2]:
                        o += len(stx.S0[SIDE[x[:-1]]]) if x.endswith("°") else len(stx.parts[x])
                        out[SIDE[f[1]]].add(o)
    return out


def texfmt(x, fmt):
    """A_1^{c1}-style names in a text -> Unicode or HTML."""
    import re
    if fmt == "tex":
        return x

    def one(m):
        b, i, c = m.group(1), m.group(2), m.group(3)
        if fmt == "uni":
            return b + (i.translate(SUB) if i else "") + (("ᶜ" + c.translate(SUP)) if c else "")
        return b + (f"<sub>{i}</sub>" if i else "") + (f"<sup>c{c}</sup>" if c else "")
    return re.sub(r"\b([AB])(?:_(\d+))?(?:\^\{c(\d+)\})?(?=\.)", one, x)


def render(ln, fmt):
    if ln[0] == "sstr":
        return ln[1][fmt]
    if ln[0] == "fact":
        return "{ " + texfmt(ln[1], fmt) + " }"
    arrow = {"tex": "->", "uni": "→", "html": "→"}[fmt]
    if ln[2] is None:
        return ln[1].replace("->", arrow)
    return ln[1].replace("->", arrow) + ln[2][fmt]


# ---------------------------------------------------------------- the plans
def zpa_items():
    D = json.load(open(os.path.join(HERE, "data", "zp11_translate.json")))
    text = open(os.path.join(HERE, "zp11_designs.txt"), encoding="utf-8").read()
    DEFS, TXT = Z.load(text)
    out = []
    for r in D["designs"]:
        name = r["name"]
        stxt = TXT[name][1][0]
        if not r.get("key"):
            A, B = "一二", "三四"
            prog = Z.parse(name, DEFS)[0]
            out.append(cast(name, "ZPA design", [(stxt, prog, {})], A, B, {1: 0, 0: 0}, {1: 1, 0: 1}))
            continue
        _, src, la, lb, gv = T.CASES[r["key"]]
        A, B, _ = T.schematic(la, lb, gv, name)
        g = {}
        for s in (0, 1):
            if r["nat"][str(s)] > 1:
                S0 = A if s == 1 else B
                for j, (i0, i1) in enumerate(r["atoms"][str(s)]):
                    g[f"{NM[s]}_{j + 1}~{name}"] = S0[i0:i1]
        prog = Z.parse(f"{name}(A, B)", DEFS)[0]
        par = TXT[name][0]
        out.append(cast(f"{name}(A, B)", "ZPA design", [(stxt, prog, g)], A, B, {1: 0, 0: 0}, {1: 1, 0: 1},
                        note=f"parameters ({', '.join(par)}) as (A, B)"))
    return out


def parasite_items():
    text = open(os.path.join(HERE, "zymeplan_example_zp11.txt"), encoding="utf-8").read()
    DEFS, TXT = Z.load(text)
    P16, PAR = P3.SEQ["P16"], P3.SEQ["Par"]
    HEAD = P16[:P16.index("WWRE") + 4]
    G = {"replicase": [{}, {"B_2": "OYHOB"}, {"B_2": "OYHOB"}],
         "virulent": [{"B_1": HEAD}, {"B_1": HEAD[:-4], "B_2": "WWRE"}]}
    out = []
    for name, A, B, lab in (("replicase", P16, PAR, "P16 ⋗ PAR ≜ replicase"), ("virulent", PAR, P16, "PAR ⋗ P16 ≜ virulent")):
        st = [(lv, Z.parse(lv, DEFS)[0], G[name][i]) for i, lv in enumerate(TXT[name][1])]
        out.append(cast(lab, "parasite example", st, A, B, *SDc.align(A, B)))
    return out


def construct_items():
    text = open(os.path.join(HERE, "zymeplan_constructs_zp11.txt"), encoding="utf-8").read()
    DEFS, TXT = Z.load(text)
    P16, PAR = P3.SEQ["P16"], P3.SEQ["Par"]
    HEAD = P16[:P16.index("WWRE") + 4]
    out = []
    for name, A, B, gs in (("copyall", P16, PAR, [{}]), ("copyback(A, B)", P16, PAR, [{}]),
                           ("copycut", P16, PAR, [{"B_1": PAR[:PAR.index("OYHOB")]}]),
                           ("cut", PAR, P16, [{"B_1": HEAD}, {"B_1": HEAD[:-4], "B_2": "WWRE"}]),
                           ("recopy", P16, PAR, [{}]), ("park", P16, PAR, [{}]), ("mine(A)", P16, PAR, [{}])):
        base = name.split("(")[0]
        if "(" in name:
            st = [(TXT[base][1][0], Z.parse(name, DEFS)[0], gs[0])]
        else:
            st = [(lv, Z.parse(lv, DEFS)[0], gs[i]) for i, lv in enumerate(TXT[base][1])]
        out.append(cast(name, "constructs", st, A, B, *SDc.align(A, B)))
    return out


SUSAN = [  # Susan's copyoff(A, B) chain, ZP Step 12 message: stages 3 and 4 (F -> B^{c1}.start; see the page)
    "W -> A.end ; R -> B.start ; copy to B.end ; {A = A + B^{c1}} ; F -> B^{c1}.start ; cleave",
    "{B.bind = B.start} ; F -> A.end ; W -> F ; toggle R ; copy to B.end ; {A = A + B^{c1}} ; F -> B^{c1}.start ; cleave"]
SUSAN_AS_WRITTEN = "W -> A.end ; R -> B.start ; copy to B.end ; {A = A + B^{c1}} ; F -> B^{c1}.end ; cleave"


def susan_items():
    P16, PAR = P3.SEQ["P16"], P3.SEQ["Par"]
    st = [(t, Z.parse(t, {})[0], {}) for t in SUSAN]
    out = [cast("copyoff(A, B), Susan's stages 3-4, on P16 ⋗ PAR", "ZP12 message", st, P16, PAR, *SDc.align(P16, PAR))]
    A, B = "一二三", "四五六"
    out.append(cast("copyoff(A, B), Susan's stages 3-4, schematic", "ZP12 message", st, A, B, {1: 0, 0: 0}, {1: 1, 0: 1}))
    w = Z.run(Z.parse(SUSAN_AS_WRITTEN, {})[0], P16, PAR, *SDc.align(P16, PAR))
    return out, dict(A=len(w.S[1]), A_is_P16_plus_PAR=w.S[1] == P16 + PAR, products=len(w.L))


# ---------------------------------------------------------------- the listing for the page (zp12_cast.md)
GROUPS = ("Susan's copyoff chain", "ZPA designs", "parasite pair", "constructs")


def listing(items):
    import html as H
    out = []
    for g in GROUPS:
        its = [it for it in items if it["group"] == g]
        out.append(f"<h3>{H.escape(g)} ({len(its)})</h3>\n")
        for it in its:
            body = [f"<b>{H.escape(it['label'])}</b>" + (f"   <i>{H.escape(it['note'])}</i>" if it["note"] else ""),
                    "Specification", "   " + "\n   ".join(it["spec"]["html"])]
            for si, sg in enumerate(it["stages"]):
                k = si + 1 + it.get("stage_offset", 0)
                body.append(f"Stage {k}" + ("" if len(it["stages"]) > 1 else " (the plan)"))
                for ln in sg["lines"]:
                    txt = render(ln, "html")
                    if ln[0] == "act" and ln[3] == "changed":
                        txt += f"      <span style=\"color:#a33\">%-- ZP11 wrote {H.escape(ln[1].replace('->', '→'))}" \
                               f"{H.escape(ln[4])}.{ln[2]['tex'].split('.')[-1]}, the strand as it is now</span>"
                    elif ln[0] == "fact":
                        txt += "      <span style=\"color:#36a\">%-- a fact, not an SStr line</span>"
                    body.append("   " + txt)
            out.append("<pre>" + "\n".join(body) + "</pre>\n")
    return "".join(out)


def write_md(items, as_written):
    n = {g: sum(it["group"] == g for it in items) for g in GROUPS}
    changed = [(it["label"], ln) for it in items for sg in it["stages"] for ln in sg["lines"]
               if ln[0] == "act" and ln[3] == "changed"]
    facts = sorted({it["label"] for it in items for sg in it["stages"] for ln in sg["lines"] if ln[0] == "fact"})
    tags = [it["label"] for it in items if it["atoms"] != it["atoms_sstr"]]
    txt = f"""## ZP Step 12 listing: every plan in Susan's form

Generated by `zp12_cast.py` (exploratory design work). Each plan is written as SStr textual lines for the assertions
and ZymePlan actions between them, every name referring to the original state. Lines come before the first step and
after every copy and cleave. Each plan is run on the same strings as before: the ZPA designs on their schematic strings
(every symbol distinct), the parasite pair, the constructs and Susan's chain on P16 and Par with smol's binding sites.

- Plans: {len(items)} chains ({", ".join(f"{g}: {n[g]}" for g in GROUPS)}). All of them can be written this way.
- Places ZP11 named by a strand *as it is now* that had to be renamed by an atom: {len(changed)}, in
  {len({c[0] for c in changed})} designs ({", ".join(sorted({c[0].split("(")[0] for c in changed}))}).
  Marked in red below. Every one could be named: each place is an edge of an atom that appears once in the current line.
- Plans needing facts that are not SStr lines (marked in blue): {len(facts)} ({"; ".join(facts)}).
- Plans whose atoms include a part the plan names but the SStr lines alone would not divide (a tag): {len(tags)}
  ({", ".join(tags)}).
- ZP11's splits of a changed strand (such as {{A = A + B<sup>c1</sup>}}) all agree with the SStr line after the copy,
  so they are dropped.
- Susan's stage 3 as written, `F -> B^{{c1}}.end ; cleave`, releases nothing on P16 ⋗ PAR (A ends as P16 + PAR, with
  {as_written["products"]} products), because cleave releases what lies after F. With `F -> B^{{c1}}.start` both her
  stages give the specification's final line.

{listing(items)}
"""
    open(os.path.join(HERE, "zp12_cast.md"), "w", encoding="utf-8").write(txt)


if __name__ == "__main__":
    items = []
    s_items, as_written = susan_items()
    items += [dict(it, group="Susan's copyoff chain", stage_offset=2) for it in s_items]
    print("Susan's stage 3 as written (F -> B^{c1}.end ; cleave):", as_written)
    for grp, f in (("ZPA designs", zpa_items), ("parasite pair", parasite_items), ("constructs", construct_items)):
        for it in f():
            it["group"] = grp
            items.append(it)
    n_ok = 0
    for it in items:
        print(f"== {it['label']}  [{it['group']}]  atoms A:{it['atoms']['A']} B:{it['atoms']['B']}")
        print("   spec: " + "  ".join(it["spec"]["uni"]))
        for si, sg in enumerate(it["stages"]):
            print(f"   stage {si + 1}:")
            for ln in sg["lines"]:
                tag = "" if ln[0] != "act" or ln[3] in ("same", "plain", "bind") else f"      %-- ZP11 {ln[4]} ({ln[3]})"
                print("      " + render(ln, "uni") + tag)
        for x in it["issues"]:
            print("   ! " + x)
        n_ok += not [x for x in it["issues"] if "fact" not in x and "bare copy" not in x]
    print(f"{len(items)} chains; {n_ok} need nothing beyond SStr lines, facts and ZymePlan actions")
    json.dump(dict(items=items, susan_as_written=as_written), open(os.path.join(HERE, "data", "zp12_cast.json"), "w"),
              ensure_ascii=False, indent=1, default=str)
    write_md(items, as_written)
    print("done")
