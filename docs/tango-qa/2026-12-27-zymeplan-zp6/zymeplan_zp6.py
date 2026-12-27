#!/usr/bin/env python3
"""ZymePlan (provisional name), ZP Step 6 form (Susan Stepney, 27 Dec 2026; exploratory). Earlier forms:
zymeplan_zp1.py (ZP Step 1), zymeplan_zp2.py (ZP Steps 2-3), zymeplan_zp4.py (ZP Step 4), zymeplan_zp5.py (ZP Step 5;
the check suite zymeplan_check.py and zymeplan_programs.txt still use that form).

ZP Step 6 changes (Susan's items 1-4):
  1. No Stringmol strings in a plan. A tag is a part: a substring named by a split  {B = H·T·U}.  A split names its
     parts for some way of splitting the string; which one (the actual strings) is the implementation's choice, and
     is supplied to run() as `given`.
  2. search (and toggle) are gone: every pointer movement is  X > PLACE  (or  X > Y, pointer to pointer). A part is a
     place base: T.start, T.end, T.2 are positions on the strand where the split found T.
  3. copy leaves F unknown (in Stringmol a copy loop jumps back through F), so a fact about F must be re-established
     after a copy before F is used.
  4. move is written  X > PLACE ; one pointer per step, steps in sequence.
The pointer semantics otherwise are those of the Step 10 language (srlu.py), which was checked against smol.

Names: A, B are the strands now (side 1, side 0); A₀, B₀ (or A0, B0) are their contents when the reaction began.
Declarative   { fact, ... }     what is true here. It changes nothing; a false one is an error.
Procedural    X > PLACE | X > Y | copy [to PLACE] | cleave | skip
Usage: zymeplan.py FILE   parses every definition.
"""
import os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srlu as U  # noqa: E402  (State, copy, solve: the Step 10 semantics)

SIDE = {"A": 1, "B": 0}
NAME = {1: "A", 0: "B"}
PTRS = ("R", "W", "F")
XPTRS = PTRS + ("I",)
WORDS = ("start", "end", "bind", "bindend")
VERBS = ("copy", "cleave", "skip")
RESERVED = {"A", "B", "R", "W", "F", "I"}


class ZPError(Exception):
    pass


TOK = re.compile(r"\s*(?:(≜|⊑|[{}(),;.=+\-·|>])|(\d+)|([a-z][a-z0-9]*(?:-[a-z][a-z0-9]*)*)|([A-Z][A-Za-z0-9]*?(?:₀|0)?)(?![A-Za-z0-9₀]))")


def lex(src):
    out, i = [], 0
    while True:
        while i < len(src) and src[i].isspace():
            i += 1
        if i >= len(src):
            return out
        m = TOK.match(src, i)
        if not m or m.end() == i:
            raise ZPError(f"cannot read {src[i:i + 15]!r}")
        i = m.end()
        for g, k in ((1, "sym"), (2, "num"), (3, "low"), (4, "up")):
            if m.group(g):
                v = m.group(g)
                if g == 4 and v.endswith("0") and v[:-1] in SIDE:
                    v = v[:-1] + "₀"
                out.append((k, v))
                break


class Parser:
    def __init__(self, toks, defs):
        self.t, self.i, self.defs = toks, 0, defs

    def peek(self, k=0):
        j = self.i + k
        return self.t[j] if j < len(self.t) else ("eof", None)

    def take(self, v=None, kind=None):
        tok = self.peek()
        if (v is not None and tok[1] != v) or (kind is not None and tok[0] != kind):
            raise ZPError(f"expected {v or kind}, got {tok[1]!r}")
        self.i += 1
        return tok[1]

    def chain(self):
        levels = [self.plan()]
        while self.peek()[1] == "⊑":
            self.take()
            levels.append(self.plan())
        return levels

    def plan(self):
        out = self.step()
        while self.peek()[1] == ";":
            self.take()
            out += self.step()
        return out

    def step(self):
        k, v = self.peek()
        if v == "{":
            self.take("{")
            facts = [self.fact()]
            while self.peek()[1] == ",":
                self.take(",")
                facts.append(self.fact())
            self.take("}")
            return [("assert", facts)]
        if v in XPTRS and self.peek(1)[1] == ">":
            return [self.move()]
        if v in VERBS:
            return [self.action()]
        if k == "low":                                  # use of a definition: its first (most abstract) plan
            name = self.take()
            if name not in self.defs:
                raise ZPError(f"{name} is not defined")
            params, toks = self.defs[name]
            args = []
            if self.peek()[1] == "(":
                self.take("(")
                args.append(self.peek()); self.i += 1
                while self.peek()[1] == ",":
                    self.take(","); args.append(self.peek()); self.i += 1
                self.take(")")
            if len(args) != len(params):
                raise ZPError(f"{name} takes {len(params)} arguments")
            sub = dict(zip(params, args))
            for p, a in zip(params, args):              # Y₀ follows Y
                if a[1] in SIDE:
                    sub[p + "₀"] = ("up", a[1] + "₀")
            return Parser([sub.get(t[1], t) if t[0] == "up" else t for t in toks], self.defs).chain()[0]
        raise ZPError(f"unexpected {v!r}")

    def move(self):
        X = self.take()
        self.take(">")
        if self.peek()[1] in XPTRS and self.peek(1)[1] != ".":
            Y = self.take()
            if "I" in (X, Y) and (X, Y) != ("I", "F"):
                raise ZPError(f"{X} > {Y}: I's position is not modelled; only I > F")
            return ("jump", X, Y)
        if X == "I":
            raise ZPError("I > PLACE: I's position is not modelled; only I > F")
        return ("move", X, self.place())

    def action(self):
        v = self.take()
        if v == "cleave":
            return ("cleave",)
        if v == "skip":
            return ("skip",)
        if self.peek()[1] == "to":                      # copy
            self.take()
            return ("copy_to", self.place())
        return ("copy",)

    def fact(self):
        k, v = self.peek()
        if v in PTRS and self.peek(1)[1] == "=":
            self.take(); self.take("=")
            return ("at", v, self.place())
        if v in XPTRS and self.peek(1)[1] == "on":
            self.take(); self.take("on")
            return ("on", v, self.take(kind="up"))
        if k == "up" and self.peek(1)[1] == "=":       # split  B = H·T·U
            self.take(); self.take("=")
            parts = [self.take(kind="up")]
            while self.peek()[1] == "·":
                self.take(); parts.append(self.take(kind="up"))
            if set(parts) & RESERVED:               # A₀, B₀ may appear: they are known strings
                raise ZPError(f"a part may not be called A, B, R, W, F or I: {parts}")
            return ("split", v, parts)
        p1 = self.place()
        self.take("=")
        return ("eq", p1, self.place())

    def place(self):
        s = self.take(kind="up")
        if s.endswith("₀") or s in PTRS + ("I",):
            raise ZPError(f"{s}.…: a place is on a strand (A, B) or a part")
        self.take(".")
        return ("at", s, self.offset())

    def offset(self):
        terms = [(1, self.term())]
        while self.peek()[1] in ("+", "-"):
            sg = 1 if self.take() == "+" else -1
            terms.append((sg, self.term()))
        return terms

    def term(self):
        k = self.take()
        if re.fullmatch(r"\d+", k):
            return ("num", int(k))
        if k == "|":
            parts = [self.take(kind="up")]
            while self.peek()[1] == "·":
                self.take(); parts.append(self.take(kind="up"))
            self.take("|")
            return ("len", parts)
        if k in WORDS:
            return ("word", k)
        if re.fullmatch(r"[a-z]", k):
            return ("param", k)
        raise ZPError(f"bad offset term {k!r}")


def split_tables(lines):
    """ZP Step 5 reaction tables (unchanged).  table NAME / X ⋗ Y ≜ chain / X ▶ Y / end.
    A pair that is not listed is unspecified: the reaction may do anything. Each ordered pair at most once."""
    rest, tables, cur = [], {}, None
    for ln in lines:
        m = re.match(r"table\s+([a-z][a-z0-9\-]*)\s*$", ln)
        if m:
            cur = tables.setdefault(m.group(1), [])
            continue
        if cur is not None:
            if ln == "end":
                cur = None
                continue
            m = re.match(r"([A-Z][A-Z0-9]*)\s*(⋗|▶)\s*([A-Z][A-Z0-9]*)\s*(?:≜\s*(.*))?$", ln)
            if not m or (m.group(2) == "⋗") != (m.group(4) is not None):
                raise ZPError(f"not a table entry: {ln!r}")
            if {m.group(1), m.group(3)} & RESERVED:
                raise ZPError(f"molecule names may not be A, B, R, W, F or I: {ln!r}")
            cur.append((m.group(1), m.group(2), m.group(3), m.group(4)))
            continue
        rest.append(ln)
    for name, rows in tables.items():
        pairs = [(r[0], r[2]) for r in rows]
        twice = sorted({f"{x} {y}" for x, y in pairs if pairs.count((x, y)) > 1})
        if twice:
            raise ZPError(f"table {name}: repeated pairs {twice}")
    return rest, tables


def load_tables(text):
    return split_tables(_lines(text))[1]


def _lines(text):
    """Logical lines. A line continues the one before when it ends in '\\', or when the one before ends in ';', ','
    or '≜', or when it starts with '⊑'. '--' starts a comment."""
    lines, buf = [], ""
    for ln in text.splitlines():
        ln = re.sub(r"--.*", "", ln).rstrip()
        if not ln.strip():
            continue
        if lines and not buf and (ln.lstrip().startswith("⊑") or lines[-1].endswith((";", ",", "≜"))):
            buf = lines.pop() + " "
        if ln.endswith("\\"):
            buf += ln[:-1].strip() + " "
            continue
        buf += ln.strip()
        lines.append(buf.strip())
        buf = ""
    return lines


def load(text):
    lines = split_tables(_lines(text))[0]
    defs, out = {}, {}
    for ln in lines:
        m = re.match(r"([a-z][a-z0-9\-]*)\s*(?:\(([^)]*)\))?\s*≜\s*(.*)", ln)
        if not m:
            raise ZPError(f"not a definition: {ln!r}")
        name, params, body = m.group(1), [p.strip() for p in (m.group(2) or "").split(",") if p.strip()], m.group(3)
        toks = lex(body)
        cut = toks.index(("sym", "⊑")) if ("sym", "⊑") in toks else len(toks)
        defs[name] = (params, toks[:cut])
        out[name] = (params, [s.strip() for s in body.split("⊑")])
    return defs, out


def parse(text, defs):
    return Parser(lex(text), defs).chain()


# ------------------------------------------------------------------------------------------------- semantics
def string(st, x):
    if x in SIDE:
        return st.S[SIDE[x]]
    if x.endswith("₀") and x[:-1] in SIDE:
        return st.S0[SIDE[x[:-1]]]
    if x in st.parts and x not in SIDE:
        return st.parts[x]
    raise ZPError(f"{x} is not named")


def where(st, x):
    """(side, start) of strand or part x now; a part must still be where its split found it."""
    if x in SIDE:
        return SIDE[x], 0
    if x not in st.loc:
        raise ZPError(f"{x} has no place (name it in a split of A or B)")
    k, o = st.loc[x]
    if st.S[k][o:o + len(st.parts[x])] != st.parts[x]:
        raise ZPError(f"{x} is no longer where the split found it")
    return k, o


def place(st, p):
    """-> (side, index)."""
    _, x, terms = p
    k, o = where(st, x)
    tot = 0
    for sg, t in terms:
        if t[0] == "num":
            v = t[1]
        elif t[0] == "len":
            v = sum(len(string(st, y)) for y in t[1])
        elif t[0] == "param":
            raise ZPError(f"parameter {t[1]} has no value")
        elif t[1] in ("bind", "bindend"):
            if x not in SIDE:
                raise ZPError(f"{x}.{t[1]}: bind is a place on a strand")
            v = st.bind[k] if t[1] == "bind" else st.bindend[k]
        else:
            v = {"start": 0, "end": len(string(st, x))}[t[1]]
        tot += sg * v
    return k, o + tot


def run(prog, A, B, bind, bindend, cond="2222", given=None):
    """given: the implementation's choice of part strings, {name: string}. Returns the state."""
    st = U.State(A, B, bind, bindend, cond)
    st.parts = dict(given or {})
    st.loc = {}
    for s in prog:
        if st.dead == "maxlen":
            break
        if st.dead:
            raise ZPError("step after the reaction ended")
        op = s[0]
        if op == "assert":
            for f in s[1]:
                if f[0] == "split":
                    whole = string(st, f[1])
                    known = {x: string(st, x) for x in f[2] if x in st.parts or (x.endswith("₀") and x[:-1] in SIDE)}
                    sols = U.solve(f[2], whole, known)
                    if len(sols) != 1:
                        raise ZPError(f"split {f[1]} = {'·'.join(f[2])}: "
                                      + ("more than one way (the implementation must choose: give the parts)"
                                         if sols else "no way"))
                    st.parts.update(sols[0])
                    if f[1] in SIDE or f[1] in st.loc:  # parts of a strand now, or of a placed part, have places
                        k, o = where(st, f[1])
                        for x in f[2]:
                            st.loc[x] = (k, o)
                            o += len(st.parts[x])
                elif f[0] == "eq":
                    if place(st, f[1]) != place(st, f[2]):
                        raise ZPError(f"assertion fails: {f}")
                elif f[0] == "on":
                    if (st.s_I if f[1] == "I" else st.side[f[1]]) != SIDE[f[2]]:
                        raise ZPError(f"assertion fails: {f[1]} on {f[2]}")
                elif f[0] == "at":
                    if (st.side[f[1]], st.at(f[1])) != place(st, f[2]):
                        raise ZPError(f"assertion fails: {f[1]} = {f[2]}")
        elif op == "move":
            X = s[1]
            k, v = place(st, s[2])
            if st.pins[X] is not None and st.pins[X] != k:
                raise ZPError(f"not realisable: {X} is fixed on {NAME[st.pins[X]]}")
            if not 0 <= v <= len(st.S[k]):
                raise ZPError(f"{X} > {NAME[k]}.{v}: outside the strand")
            st.side[X] = k
            st.pos[X][k] = v
        elif op == "jump":                              # X > Y: X to Y's place
            X, Y = s[1], s[2]
            if X == "I":
                if st.pins["I"] is None or st.pins["I"] == st.side["F"]:
                    st.s_I = st.side["F"]
                continue
            if st.at(Y) is None:
                raise ZPError(f"{X} > {Y}: {Y} has no known position")
            if st.pins[X] is not None and st.pins[X] != st.side[Y]:
                raise ZPError(f"not realisable: {X} is fixed on {NAME[st.pins[X]]}")
            st.side[X] = st.side[Y]
            st.pos[X][st.side[X]] = st.at(Y)
        elif op in ("copy", "copy_to"):
            rs, r = st.side["R"], st.at("R")
            if r is None:
                raise ZPError("R has no known position")
            if op == "copy":
                U.copy(st, rs, None)
            else:
                k, b = place(st, s[1])
                if k != rs:
                    raise ZPError(f"copy to {NAME[k]}: R is on {NAME[rs]}")
                if b < r:
                    raise ZPError("copy: the stop is behind R")
                U.copy(st, rs, b - r)
            st.pos["F"] = {0: None, 1: None}            # item 3: the copy loop uses F
        elif op == "cleave":
            fs, f = st.side["F"], st.at("F")
            if f is None:
                raise ZPError("cleave: F has no known position (after a copy, place F again)")
            s_ = st.S[fs]
            if f < len(s_):
                st.L.append(s_[f:])
                st.S[fs] = s_[:f]
                for sd in (0, 1):
                    for X in PTRS:
                        if st.pos[X][sd] is not None and st.pos[X][sd] > len(st.S[sd]):
                            st.pos[X][sd] = len(st.S[sd])
                if not st.S[fs]:
                    st.dead = True
    return st


if __name__ == "__main__":
    defs, txt = load(open(sys.argv[1], encoding="utf-8").read())
    for name, (params, levels) in txt.items():
        for lv in levels:
            parse(lv, defs)
    print(f"{len(txt)} definitions, {sum(len(v[1]) for v in txt.values())} plans: all parse")
