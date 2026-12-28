#!/usr/bin/env python3
"""ZP Step 14 (Susan Stepney, 28 Dec 2026; exploratory). Three syntax tweaks, checked on worked plans:
  i)  static semantics: every copy and cleave is followed at once by an SStr assertion of what it achieves.
  ii) copy names show the path down the copy tree: B^{1} is the first copy of B, B^{2} the second, B^{1,1} the first
      copy of B^{1}, and so on. The generation (the old c-count) is the length of the list.
  iii) facts are marked {sem: ...} (they follow from the semantics, and are checked) and conditions are marked
      {req: ...} (ZymeCode must make them hold; here they are checked on the test strings). A plain {...} is an
      SStr line.
Plans are written in the new syntax (PLANS below) and run by a small interpreter written here. It uses ZymePlan's
action semantics as in zymeplan_zp11.py: pointers start at the binding sites; toggle returns a pointer to where it
last was on the other strand; a copy goes symbol by symbol, overwriting, and its stop is fixed when it starts; F is
unknown after a copy; a cleave releases what lies after F, and a cleave that empties a strand ends the reaction.
Every symbol's copy-tree path is followed. A node's children are numbered in the order they are made, over the
whole reaction, products included. Each SStr assertion is compared with the state; every place is named by an atom
that appears exactly once in the current A and B. The final strings are also checked against the ZP11 designs
where there is one.
Writes data/zp14_tree.json and the typeset figures zp14_*.png.   Usage: zp14_tree.py   (ends with "done")
"""
import json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp11 as Z  # noqa: E402

SIDE = {"A": 1, "B": 0}
NM = {1: "A", 0: "B"}
TOK = re.compile(r"([AB])(?:_(\d+))?(?:\^(?:\{([\d,]+)\}|(\d+)))?$")


class PlanError(Exception):
    pass


def parse_tok(t):
    m = TOK.match(t.strip())
    if not m:
        raise PlanError(f"not an atom name: {t!r}")
    path = m.group(3) or m.group(4)
    return SIDE[m.group(1)], (int(m.group(2)) - 1 if m.group(2) else 0), \
        tuple(int(x) for x in path.split(",")) if path else ()


def parse_line(body):
    """'A+B^{1} , B , ⊥' -> [[tokens], ...]"""
    return [[] if s.strip() == "⊥" else [parse_tok(x) for x in s.split("+")] for s in split_top(body)]


def split_top(body):
    """Split a line at the commas that separate strands (not those inside ^{...})."""
    out, depth, cur = [], 0, ""
    for ch in body:
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return [x for x in out if x.strip()]


def steps_of(text):
    out = []
    for ln in text.split("\n"):
        ln = ln.split("%--")[0].strip()
        if ln:
            out.append(ln)
    return out


class State:
    def __init__(self, A, B, bind, atoms):
        self.src = {1: A, 0: B}
        self.S = {1: [(1, i, ()) for i in range(len(A))], 0: [(0, i, ()) for i in range(len(B))]}
        self.L = []
        self.bind = dict(bind)
        self.pos = {X: {1: bind[1], 0: bind[0]} for X in "RWF"}
        self.side = {X: 1 for X in "RWF"}
        self.kids = {}                                   # (side, idx, path) -> children made so far
        self.atoms = atoms                               # side -> [(i0, i1)]
        self.ended = False

    def at(self, X):
        return self.pos[X][self.side[X]]

    def atom_of(self, s, i):
        for j, (i0, i1) in enumerate(self.atoms[s]):
            if i0 <= i < i1:
                return j
        raise PlanError("symbol outside the atoms")

    def tokens(self, strand):
        """[(token, start, end)], token = (side, atom j, path)."""
        out = []
        for p, (s, i, path) in enumerate(strand):
            t = (s, self.atom_of(s, i), path)
            if out and out[-1][0] == t and strand[p - 1][1] == i - 1:
                out[-1] = (t, out[-1][1], p + 1)
            else:
                out.append((t, p, p + 1))
        return out

    def line(self):
        return [[t for t, _, _ in self.tokens(x)] for x in (self.S[1], self.S[0])] + \
               [[t for t, _, _ in self.tokens(x)] for x in self.L]

    def place(self, p):
        nm, w = p.rsplit(".", 1)
        if w == "bind":
            s = SIDE[nm]
            return s, self.bind[s]
        t = parse_tok(nm)
        hits = [(s, a if w == "start" else b) for s in (1, 0) for tt, a, b in self.tokens(self.S[s]) if tt == t]
        if len(hits) != 1:
            raise PlanError(f"{p}: {'not in' if not hits else 'more than once in'} the current A and B")
        return hits[0]

    def copy(self, n=None):
        rs, ws = self.side["R"], self.side["W"]
        event = {}
        k = 0
        while (k < n) if n is not None else (self.pos["R"][rs] < len(self.S[rs])):
            r, w = self.pos["R"][rs], self.pos["W"][ws]
            s, i, path = self.S[rs][r]
            key = (s, i, path)
            if key not in event:                          # this node's next child, once per copy event
                self.kids[key] = self.kids.get(key, 0) + 1
                event[key] = self.kids[key]
            sym = (s, i, path + (event[key],))
            if w < len(self.S[ws]):
                self.S[ws][w] = sym
            else:
                self.S[ws].append(sym)
            self.pos["W"][ws] += 1
            self.pos["R"][rs] += 1
            k += 1
        self.pos["F"] = {0: None, 1: None}

    def cleave(self):
        fs, f = self.side["F"], self.at("F")
        if f is None:
            raise PlanError("cleave: F has no known position")
        if f < len(self.S[fs]):
            self.L.append(self.S[fs][f:])
            self.S[fs] = self.S[fs][:f]
            for X in "RWF":
                for sd in (0, 1):
                    if self.pos[X][sd] is not None:
                        self.pos[X][sd] = min(self.pos[X][sd], len(self.S[sd]))
            if not self.S[fs]:
                self.ended = True

    def strings(self):
        word = lambda x: "".join(self.src[s][i] for s, i, _ in x)  # noqa: E731
        return [word(self.S[1]), word(self.S[0]), [word(x) for x in self.L]]


def fact(st, f):
    f = f.strip()
    m = re.match(r"([RWF]) @ (\S+)$", f)
    if m:
        return (st.side[m.group(1)], st.at(m.group(1))) == st.place(m.group(2))
    m = re.match(r"([RWF]) on ([AB])$", f)
    if m:
        return st.side[m.group(1)] == SIDE[m.group(2)]
    m = re.match(r"(\S+) = (\S+)$", f)
    if m:
        return st.place(m.group(1)) == st.place(m.group(2))
    raise PlanError(f"unknown fact: {f}")


def run(text, A, B, bind, given):
    """Run a plan; returns (state, report)."""
    steps = steps_of(text)
    first = next(s for s in steps if s.startswith("{") and not re.match(r"\{\s*(sem|req):", s))
    start = parse_line(first[1:-1])
    atoms = {}
    for s, strand in ((1, A), (0, B)):
        toks = start[0] if s == 1 else start[1]
        n = len(toks)
        if n == 1:
            atoms[s] = [(0, len(strand))]
        else:
            o, a = 0, []
            for j in range(n):
                v = given[f"{NM[s]}_{j + 1}"]
                if strand[o:o + len(v)] != v:
                    raise PlanError(f"{NM[s]}_{j + 1} is not where the start line says")
                a.append((o, o + len(v)))
                o += len(v)
            if o != len(strand):
                raise PlanError(f"the atoms of {NM[s]} do not cover it")
            atoms[s] = a
    st = State(A, B, bind, atoms)
    rep = dict(static=[], lines=[], facts=[], ok=True)
    for k, s in enumerate(steps):                        # i) static semantics
        if s in ("cleave",) or s.startswith("copy"):
            nxt = steps[k + 1] if k + 1 < len(steps) else ""
            if not (nxt.startswith("{") and not re.match(r"\{\s*(sem|req):", nxt)):
                rep["static"].append(f"step {k + 1} ({s}) is not followed by an SStr assertion")
    for s in steps:
        if st.ended and not s.startswith("{"):
            raise PlanError(f"{s}: the reaction has ended")
        if s.startswith("{"):
            body = s[1:-1].strip()
            m = re.match(r"(sem|req):\s*(.*)$", body)
            if m:
                ok = fact(st, m.group(2))
                rep["facts"].append((m.group(1), m.group(2), ok))
                rep["ok"] &= ok
            else:
                want = parse_line(body)
                have = st.line()
                ok = [list(x) for x in want] == [list(x) for x in have]
                rep["lines"].append((body, ok, None if ok else render_line(have, st)))
                rep["ok"] &= ok
            continue
        m = re.match(r"([RWF]) -> ([RWF])$", s)
        if m:
            X, Y = m.groups()
            st.side[X] = st.side[Y]
            st.pos[X][st.side[X]] = st.at(Y)
            continue
        m = re.match(r"([RWF]) -> (\S+)$", s)
        if m:
            X = m.group(1)
            sd, v = st.place(m.group(2))
            st.side[X] = sd
            st.pos[X][sd] = v
            continue
        m = re.match(r"toggle ([RWF])$", s)
        if m:
            st.side[m.group(1)] ^= 1
            continue
        m = re.match(r"copy to (\S+)$", s)
        if m:
            sd, b = st.place(m.group(1))
            if sd != st.side["R"] or b < st.at("R"):
                raise PlanError(f"{s}: not ahead of R on R's strand")
            st.copy(b - st.at("R"))
            continue
        if s == "copy":
            st.copy()
            continue
        if s == "cleave":
            st.cleave()
            continue
        if s == "skip":
            continue
        raise PlanError(f"unknown step: {s}")
    return st, rep


def tok_text(t, nat, fmt):
    s, j, path = t
    ix = str(j + 1) if nat[s] > 1 else ""
    p = ",".join(map(str, path))
    if fmt == "tex":
        return NM[s] + (f"_{ix}" if ix else "") + (f"^{{{p}}}" if p else "")
    if fmt == "html":
        return NM[s] + (f"<sub>{ix}</sub>" if ix else "") + (f"<sup>{p}</sup>" if p else "")
    if fmt == "math":
        return NM[s] + (f"_{{{ix}}}" if ix else "") + (f"^{{{p}}}" if p else "")


def render_line(line, st, fmt="tex"):
    nat = {s: len(st.atoms[s]) for s in (0, 1)}
    return " , ".join("+".join(tok_text(t, nat, fmt) for t in x) if x else "⊥" for x in line)


# ---------------------------------------------------------------- the worked plans
COPYOFF = {
    "Stage 1 (specification)": """
{ A , B }                 %-- the names of the input strands
{ A , B , B^{1} }         %-- A and B unchanged; the product is a copy of B
""",
    "Stage 2 (design: copy B onto A)": """
{ A , B }
{ A+B^{1} , B }           %-- B copied onto the end of A
{ A , B , B^{1} }
""",
    "Stage 3 (high-level actions)": """
{ A , B }
W -> A.end                %-- where writing starts
R -> B.start              %-- where reading starts
copy to B.end             %-- how much to copy: all of B
{ A+B^{1} , B }
F -> B^{1}.start          %-- where to cleave
cleave                    %-- cleave off the copy of B
{ A , B , B^{1} }
""",
    "Stage 4 (lower-level actions)": """
{ req: B.bind = B.start } %-- needed by toggle R; ZymeCode's binding must give it
{ A , B }
F -> A.end                %-- implementable by a search
W -> F                    %-- W at A.end
toggle R                  %-- R to where it last was on B: B.bind
{ sem: R @ B.bind }       %-- from the semantics of initialisation and toggle
copy to B.end
{ A+B^{1} , B }
F -> B^{1}.start
cleave
{ A , B , B^{1} }
""",
}

REGROW = {
    "Stage 1 (specification)": """
{ A , B_1+B_2+B_3 }
{ A+B_1^{1} , B_1+B_2 , A^{1}+B_1^{1,1} }
""",
    "Stage 2 (actions)": """
{ A , B_1+B_2+B_3 }
W -> A.end
R -> B_1.start
copy to B_1.end           %-- copy B_1 onto the end of A
{ A+B_1^{1} , B_1+B_2+B_3 }
W -> B_3.start
R -> A.start
copy to B_1^{1}.end       %-- copy A, now with B_1's copy, over B_3
{ A+B_1^{1} , B_1+B_2+A^{1}+B_1^{1,1} }
F -> B_2.end
cleave                    %-- release the copy of the copy
{ A+B_1^{1} , B_1+B_2 , A^{1}+B_1^{1,1} }
""",
}

TWOCOPY = {
    "Stage 1 (specification)": """
{ A , B_1+B_2 }
{ A , B_1+B_2+B_2^{1,1} , B_1^{2}+B_2^{2} , B_1^{1}+B_2^{1} }
""",
    "Stage 2 (actions)": """
{ req: B.bind = B.start }
{ A , B_1+B_2 }
F -> A.end
W -> F
toggle R
{ sem: R @ B.bind }
copy to B_2.end           %-- the first copy of B
{ A+B_1^{1}+B_2^{1} , B_1+B_2 }
R -> B_1.start
copy to B_2.end           %-- the second copy of B, after the first
{ A+B_1^{1}+B_2^{1}+B_1^{2}+B_2^{2} , B_1+B_2 }
F -> B_1^{2}.start
cleave                    %-- release the second copy
{ A+B_1^{1}+B_2^{1} , B_1+B_2 , B_1^{2}+B_2^{2} }
W -> B_2.end
R -> B_2^{1}.start
copy to B_2^{1}.end       %-- copy part of the first copy back onto B
{ A+B_1^{1}+B_2^{1} , B_1+B_2+B_2^{1,1} , B_1^{2}+B_2^{2} }
F -> B_1^{1}.start
cleave                    %-- release the first copy
{ A , B_1+B_2+B_2^{1,1} , B_1^{2}+B_2^{2} , B_1^{1}+B_2^{1} }
""",
}

AUTORUN = {
    "Stage 1 (actions)": """
{ A_1+A_2 , B }
W -> A_2.end
R -> A_1.start
copy to A_2.end           %-- A copies itself onto its own end
{ A_1+A_2+A_1^{1}+A_2^{1} , B }
copy to A_1^{1}.end       %-- and runs on, reading its own copy
{ A_1+A_2+A_1^{1}+A_2^{1}+A_1^{1,1} , B }
F -> A_1^{1}.start
cleave
{ A_1+A_2 , B , A_1^{1}+A_2^{1}+A_1^{1,1} }
""",
}

PLANS = [("copyoff(A, B)", COPYOFF, "copyoff", None),
         ("regrow(A, B)", REGROW, "regrow", {"B_1": 2, "B_2": 2, "B_3": 2}),
         ("twocopy(A, B)  (illustrative, not an observed reaction)", TWOCOPY, None, {"B_1": 2, "B_2": 2}),
         ("autocopyoff-run(A, B)", AUTORUN, "autocopyoff-run", {"A_1": 2, "A_2": 2})]


def schematic(layout):
    """Distinct symbols: A of 3 (or its atoms), B of 3 (or its atoms)."""
    la = [(k, n) for k, n in (layout or {}).items() if k.startswith("A")] or [("A", 3)]
    lb = [(k, n) for k, n in (layout or {}).items() if k.startswith("B")] or [("B", 3)]
    c, A, B, given = 0x4E00, "", "", {}
    for lay, which in ((la, "A"), (lb, "B")):
        for k, n in lay:
            s = "".join(chr(c + i) for i in range(n))
            c += n
            given[k] = s
            if which == "A":
                A += s
            else:
                B += s
    return A, B, given


def figure(title, plan, fn):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = []
    for stage, text in plan.items():
        rows.append(("h", stage))
        for ln in text.strip("\n").split("\n"):
            code, _, com = ln.partition("%--")
            rows.append(("l", math_step(code.strip()), com.strip()))
    fig = plt.figure(figsize=(11, 0.32 * len(rows) + 0.8))
    fig.text(0.02, 1 - 0.25 / (0.32 * len(rows) + 0.8), title, fontsize=13, weight="bold", va="top")
    y = 1 - 0.75 / (0.32 * len(rows) + 0.8)
    dy = 0.32 / (0.32 * len(rows) + 0.8)
    for r in rows:
        if r[0] == "h":
            fig.text(0.02, y, r[1], fontsize=11, style="italic", color="#333", va="top")
        else:
            fig.text(0.05, y, r[1], fontsize=12, va="top")
            if r[2]:
                fig.text(0.55, y, "— " + r[2], fontsize=9.5, color="#666", va="top")
        y -= dy
    fig.savefig(os.path.join(HERE, fn), dpi=130, bbox_inches="tight")
    plt.close(fig)


def math_step(s):
    """A plan step in mathtext: atoms in math italic, pointers with hats, sem:/req: in roman."""
    def atom(m):
        b, i, p1, p2 = m.group(1), m.group(2), m.group(3), m.group(4)
        p = p1 or p2
        return f"${b}" + (f"_{{{i}}}" if i else "") + (f"^{{{p}}}" if p else "") + "$"
    s = s.replace("->", "→")
    s = re.sub(r"\b([RWF])\b", lambda m: rf"$\hat{{\mathtt{{{m.group(1)}}}}}$", s)
    s = re.sub(r"\b([AB])(?:_(\d+))?(?:\^(?:\{([\d,]+)\}|(\d+)))?(?=[\s.+,}]|$)", atom, s)
    return s


if __name__ == "__main__":
    out = []
    D11 = Z.load(open(os.path.join(HERE, "zp11_designs.txt"), encoding="utf-8").read())[0]
    for title, plan, zp11, layout in PLANS:
        A, B, given = schematic(layout)
        rec = dict(title=title, stages={})
        last = list(plan)[-1]
        full = [parse_line(s[1:-1]) for s in steps_of(plan[last]) if s.startswith("{")
                and not re.match(r"\{\s*(sem|req):", s)]
        for stage, text in plan.items():
            lines = [parse_line(s[1:-1]) for s in steps_of(text) if s.startswith("{")
                     and not re.match(r"\{\s*(sem|req):", s)]
            if all(s.startswith("{") for s in steps_of(text)):   # no actions: a specification or design stage
                it = iter(full)
                sub = all(any(x == y for y in it) for x in lines)
                ok = lines[0] == full[0] and lines[-1] == full[-1] and sub
                rec["stages"][stage] = dict(text=text, assertions_only=True, ok=ok)
                print(f"{title} / {stage}: assertions only; first and last lines and order agree with the "
                      f"actions stage: {ok}")
                continue
            st, rep = run(text, A, B, {1: 0, 0: 0}, given)
            rec["stages"][stage] = dict(text=text, report=rep, final=st.strings())
            print(f"{title} / {stage}: lines {sum(x[1] for x in rep['lines'])}/{len(rep['lines'])} match, "
                  f"facts {[(a, b, c) for a, b, c in rep['facts']]}, static {rep['static'] or 'ok'}")
            for body, ok, have in rep["lines"]:
                if not ok:
                    print(f"     MISMATCH {body}  (state: {have})")
        if zp11:
            g11 = {f"{k}~{zp11}": v for k, v in given.items()}
            z = Z.run(Z.parse(f"{zp11}(A, B)", D11)[0], A, B, {1: 0, 0: 0}, {1: 1, 0: 1}, "2222", g11)
            same = [z.S[1], z.S[0], list(z.L)] == rec["stages"][last]["final"]
            rec["zp11_same"] = same
            print(f"   final strings same as the ZP11 design {zp11}: {same}")
        fn = "zp14_" + title.split("(")[0].strip().replace("-", "_") + ".png"
        figure(title, plan, fn)
        rec["figure"] = fn
        out.append(rec)
    # the tree: parent and generation from the name alone
    for nm, parent, gen in (("B^{1}", "B", 1), ("B^{1,1}", "B^{1}", 2), ("B^{2,1,1}", "B^{2,1}", 3)):
        s, j, p = parse_tok(nm)
        print(f"{nm}: generation {len(p)} (want {gen}), parent {NM[s] + (('^{' + ','.join(map(str, p[:-1])) + '}') if p[:-1] else '')} (want {parent})")
    # a static-semantics failure: a cleave with no assertion after it
    st, rep = run("{ A , B }\nW -> A.end\nR -> B.start\ncopy to B.end\n{ A+B^{1} , B }\nF -> B^{1}.start\ncleave",
                  *schematic(None)[:2], {1: 0, 0: 0}, {})
    print("static check on a plan ending in a bare cleave:", rep["static"])
    json.dump(dict(plans=out, static_example=rep["static"]), open(os.path.join(HERE, "data", "zp14_tree.json"), "w"),
              ensure_ascii=False, indent=1, default=str)
    print("done")
