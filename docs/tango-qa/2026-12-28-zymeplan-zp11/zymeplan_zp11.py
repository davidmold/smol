#!/usr/bin/env python3
"""ZymePlan ZP Step 11 (Susan Stepney, 28 Dec 2026; exploratory): ZP Step 10 plus subscripted and copy names,
so ZymePlan and the SStr textual form use the same names.
  <name> := <base> [ "_" <nat> ] [ "^" "c" <nat> ]      (TeX braces allowed: A_{12}, B^{c1}; written A_1, B_1^{c1})
  S_i      the i-th substring of strand S's starting contents (S = A, B or a strand parameter). It must first be
           named in a split of S while S is still as it started.
  N^{ck}   the k-th copy of N (N^{c1} a copy of N, N^{c2} a copy of N^{c1}); the run checks it equals its parent,
           and a known parent gives the copy its string (and the other way round).
  S        a strand name on the right of a split stands for S's starting contents (S undivided, as in the SStr text
           form). On the left it is the strand now.
  A name that appears twice on the right of one split has no place there.
Everything else as ZP Step 10 below.
ZP Step 10 notes: ZymePlan as frozen by Susan Stepney, 27 Dec 2026 (ZP Step 10: ZP Step 9 with <plans> renamed <plan> and
<plan> renamed <stage>; definition in zymeplan_definition.md; exploratory). Earlier forms:
zymeplan_zp1.py (ZP Step 1), zymeplan_zp2.py (ZP Steps 2-3), zymeplan_zp4.py (ZP Step 4), zymeplan_zp5.py (ZP Step 5;
the check suite zymeplan_check.py and zymeplan_programs.txt still use that form), zymeplan_zp6.py (ZP Step 6), zymeplan_zp7.py (ZP Step 7), zymeplan_zp8.py (ZP Step 8).

ZP Step 6 (Susan's items 1-4): no Stringmol strings (a tag is a part, named by a split; the implementation chooses
the strings, supplied to run() as `given`); no search; after a copy F is unknown; one pointer per move.
ZP Step 7 (items 7-12):
  7. toggle X is back: X changes strand, to where it last was on the other strand (at first, that strand's bind).
  8. a move is written  X -> PLACE  or  X -> Y.
  9. no A₀ / B₀: to refer to earlier contents, name them earlier with a split, e.g. {A = P} before a copy and
     {A = P + C} after it.
 10. no I.
 11. no numbers or arithmetic in places: a place is S.start, S.end (S a strand or a part) or S.bind (S a strand).
 12. concatenation is +.
ZP Step 8 (items 13-17):
 13. a pointer's place is the fact  X @ PLACE  (= is left for splits and equal places).
 17. one class of names (upper case and digits) for strands, strand parameters, parts and molecule names. A, B and
     the pointers R, W, F are reserved. What a name is comes from where it is introduced: A, B always strands; a
     definition's parameters are strands inside it; a split's right-hand names are parts; table entries name
     molecules. Checked: arguments of a use are A, B or the enclosing definition's parameters; `X on S` and S.bind
     need a strand S; a part is not a reserved name, a strand parameter or a molecule name. A definition's parts are
     local to it (renamed when it is used, so they cannot capture the caller's names).
Declarative   { fact, ... }     what is true here. It changes nothing; a false one is an error.
ZP Step 9 (items 18-20): parameters and arguments are both <names> (an argument is always a whole strand, so a
     single name); a move is  X -> ( Y | PLACE ); plans and tables share one kind of name, <def_name>, and must not
     share a name.
Facts         X @ PLACE | X on S | PLACE = PLACE | S = P + Q + ...
Procedural    X -> PLACE | X -> Y | toggle X | copy [to PLACE] | cleave | skip
Usage: zymeplan.py FILE   parses every definition.
"""
import os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srlu as U  # noqa: E402  (State, copy, solve: the Step 10 semantics)

SIDE = {"A": 1, "B": 0}
NAME = {1: "A", 0: "B"}
PTRS = ("R", "W", "F")
WORDS = ("start", "end", "bind")
VERBS = ("toggle", "copy", "cleave", "skip")
RESERVED = {"A", "B", "R", "W", "F"}


class ZPError(Exception):
    pass


TOK = re.compile(r"\s*(?:(->|≜|⊑|[{}(),;.=+@])|([a-z][a-z0-9]*(?:-[a-z][a-z0-9]*)*)|"
                 r"([A-Z][A-Za-z0-9]*(?:_(?:\d+|\{\d+\}))?(?:\^(?:c\d+|\{c\d+\}))?))")
NAMEPAT = re.compile(r"([A-Z][A-Za-z0-9]*)(?:_\{?(\d+)\}?)?(?:\^\{?c(\d+)\}?)?$")


def decode(x):
    """name -> (base, index or None, copy number, local suffix)."""
    x, _, suf = x.partition("~")
    m = NAMEPAT.match(x)
    if not m:
        raise ZPError(f"not a name: {x!r}")
    return m.group(1), (int(m.group(2)) if m.group(2) else None), int(m.group(3) or 0), suf


def compose(base, idx, c, suf=""):
    return base + (f"_{idx}" if idx is not None else "") + (f"^{{c{c}}}" if c else "") + (f"~{suf}" if suf else "")


def canon(x):
    return compose(*decode(x))


def display(x):
    return x.split("~")[0]


def parent(x):
    """The name x is a copy of (N^{c1} -> N; a strand S^{c1} -> S's starting contents, S°), or None."""
    b, i, c, s = decode(x)
    if not c:
        return None
    if c == 1 and i is None and b in SIDE:
        return b + "°"
    return compose(b, i, c - 1, s)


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
        for g, k in ((1, "sym"), (2, "low"), (3, "up")):
            if m.group(g):
                out.append((k, canon(m.group(g)) if k == "up" else m.group(g)))
                break


class Parser:
    """strands: the names that may be used as strands here (A, B and the enclosing definition's parameters).
    seen: the part names the plan itself introduces (for the static check against molecule names)."""
    def __init__(self, toks, defs, strands=frozenset(SIDE), seen=None):
        self.t, self.i, self.defs, self.strands = toks, 0, defs, frozenset(strands)
        self.seen = set() if seen is None else seen

    def strand(self, x, what):
        if x not in self.strands:
            raise ZPError(f"{what}: {x} is not a strand here (A, B or a strand parameter)")
        return x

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
        levels = [self.stage()]
        while self.peek()[1] == "⊑":
            self.take()
            levels.append(self.stage())
        return levels

    def stage(self):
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
        if v in PTRS and self.peek(1)[1] == "->":
            return [self.move()]
        if v in VERBS:
            return [self.action()]
        if k == "low":                                  # use of a definition: its first (most abstract) plan
            name = self.take()
            if name not in self.defs:
                raise ZPError(f"{name} is not a definition that can be used (a table cannot be)")
            params, toks = self.defs[name]
            args = []
            if self.peek()[1] == "(":
                self.take("(")
                args.append(self.take(kind="up"))
                while self.peek()[1] == ",":
                    self.take(","); args.append(self.take(kind="up"))
                self.take(")")
            if len(args) != len(params):
                raise ZPError(f"{name} takes {len(params)} arguments")
            for a in args:
                self.strand(a, f"argument of {name}")
            sub = dict(zip(params, args))
            out = []                                    # parameters -> arguments; the callee's parts are local
            for t in toks:                              # to it, so they are renamed (no capture)
                if t[0] == "up":
                    b, i, c, s = decode(t[1])
                    plain = i is None and not c
                    if b in sub:                        # a parameter, or a substring or copy of one
                        b = decode(sub[b])[0]
                        t = ("up", compose(b, i, c, s) if plain else compose(b, i, c, s or name))
                    elif not (plain and b in RESERVED):
                        t = ("up", compose(b, i, c, s or name))
                out.append(t)
            return Parser(out, self.defs, self.strands, set()).chain()[0]
        raise ZPError(f"unexpected {v!r}")

    def move(self):
        X = self.take()
        self.take("->")
        if self.peek()[1] in PTRS and self.peek(1)[1] != ".":
            return ("jump", X, self.take())
        return ("move", X, self.place())

    def action(self):
        v = self.take()
        if v == "toggle":
            X = self.take(kind="up")
            if X not in PTRS:
                raise ZPError(f"toggle {X}: only R, W, F")
            return ("toggle", X)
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
        if v in PTRS and self.peek(1)[1] == "@":
            self.take(); self.take("@")
            return ("at", v, self.place())
        if v in PTRS and self.peek(1)[1] == "=":
            raise ZPError(f"{v} = …: a pointer's place is written {v} @ PLACE")
        if v in PTRS and self.peek(1)[1] == "on":
            self.take(); self.take("on")
            return ("on", v, self.strand(self.take(kind="up"), f"{v} on"))
        if k == "up" and self.peek(1)[1] == "=":       # split  B = H + T + U
            self.take(); self.take("=")
            parts = [self.take(kind="up")]
            while self.peek()[1] == "+":
                self.take(); parts.append(self.take(kind="up"))
            out = []
            for x in parts:
                b, i, c, s = decode(x)
                if b in PTRS:
                    raise ZPError(f"split {v}: {x}: R, W and F cannot be parts")
                if i is not None and b not in self.strands:
                    raise ZPError(f"split {v}: {x}: a subscript names a substring of a strand (A, B or a strand "
                                  f"parameter), not of {b}")
                if i is None and not c and b in self.strands:
                    x = b + "°"                          # a strand on the right: its starting contents
                out.append(x)
            self.seen.update(decode(x)[0] for x in parts if "~" not in x and decode(x)[0] not in self.strands)
            return ("split", v, out)
        p1 = self.place()
        self.take("=")
        return ("eq", p1, self.place())

    def place(self):
        s = self.take(kind="up")
        if decode(s)[0] in PTRS:
            raise ZPError(f"{s}.…: a place is on a strand (A, B) or a part")
        self.take(".")
        w = self.take(kind="low")
        if w not in WORDS:
            raise ZPError(f"{s}.{w}: a place is .start, .end or (on a strand) .bind")
        if w == "bind":
            self.strand(s, f"{s}.bind")
        return ("at", s, w)


def split_tables(lines):
    """ZP Step 5 reaction tables (unchanged).  table NAME / X ⋗ Y ≜ chain / X ▶ Y / end.
    A pair that is not listed is unspecified: the reaction may do anything. Each ordered pair at most once."""
    rest, tables, cur = [], {}, None
    for ln in lines:
        m = re.match(r"table\s+([a-z][a-z0-9\-]*)\s*$", ln)
        if m:
            if m.group(1) in tables:
                raise ZPError(f"table {m.group(1)} is defined twice")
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
                raise ZPError(f"molecule names may not be A, B, R, W or F: {ln!r}")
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
        if name in out:
            raise ZPError(f"{name} is defined twice")
        toks = lex(body)
        cut = toks.index(("sym", "⊑")) if ("sym", "⊑") in toks else len(toks)
        defs[name] = (params, toks[:cut])
        out[name] = (params, [s.strip() for s in body.split("⊑")])
    return defs, out


def parse(text, defs, params=(), seen=None):
    return Parser(lex(text), defs, set(SIDE) | set(params), seen).chain()


def check(text):
    """Static checks of a whole file: every plan of every definition and table entry parses with its definition's
    strand parameters; parameters are distinct and not reserved; no part is named like a molecule in a table.
    Returns (number of definitions, number of plans, number of table entries)."""
    defs, txt = load(text)
    tables = load_tables(text)
    mols = {r[0] for rows in tables.values() for r in rows} | {r[2] for rows in tables.values() for r in rows}
    if set(txt) & set(tables):
        raise ZPError(f"a plan and a table share a name: {sorted(set(txt) & set(tables))}")
    seen, n = set(), 0
    for name, (params, levels) in txt.items():
        if len(set(params)) != len(params) or set(params) & RESERVED:
            raise ZPError(f"{name}: parameters must be distinct and not A, B, R, W or F")
        for lv in levels:
            parse(lv, defs, params, seen)
            n += 1
    for rows in tables.values():
        for x, op, y, body in rows:
            if body is not None:
                parse(body, defs, (), seen)
    if seen & mols:
        raise ZPError(f"parts named like molecules: {sorted(seen & mols)}")
    return len(txt), n, sum(len(r) for r in tables.values())


# ------------------------------------------------------------------------------------------------- semantics
def string(st, x):
    if x in SIDE:
        return st.S[SIDE[x]]
    if x.endswith("°"):
        return st.S0[SIDE[x[:-1]]]
    if x in st.parts:
        return st.parts[x]
    raise ZPError(f"{display(x)} is not named")


def where(st, x):
    """(side, start) of strand or part x now; a part must still be where its split found it."""
    if x in SIDE:
        return SIDE[x], 0
    if x not in st.loc:
        raise ZPError(f"{display(x)} has no place (name it in a split of A or B)")
    if st.loc[x] is None:
        raise ZPError(f"{display(x)} appears more than once in its last split, so it has no place")
    k, o = st.loc[x]
    if st.S[k][o:o + len(st.parts[x])] != st.parts[x]:
        raise ZPError(f"{x} is no longer where the split found it")
    return k, o


def place(st, p):
    """-> (side, index)."""
    _, x, w = p
    k, o = where(st, x)
    if w == "bind":
        if x not in SIDE:
            raise ZPError(f"{x}.bind: bind is a place on a strand")
        return k, st.bind[k]
    return k, o + (0 if w == "start" else len(string(st, x)))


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
                    known = {}
                    for x in f[2]:
                        if x.endswith("°"):
                            known[x] = st.S0[SIDE[x[:-1]]]
                        elif x in st.parts:
                            known[x] = st.parts[x]
                    for _ in range(3):                  # copies and their parents give each other strings
                        for x in f[2]:
                            px = parent(x) if not x.endswith("°") else None
                            if px is None:
                                continue
                            pv = st.S0[SIDE[px[:-1]]] if px.endswith("°") else st.parts.get(px)
                            if x not in known and pv is not None:
                                known[x] = pv
                    sols = U.solve(f[2], whole, known)
                    if len(sols) != 1:
                        raise ZPError(f"split {f[1]} = {' + '.join(f[2])}: "
                                      + ("more than one way (the implementation must choose: give the parts)"
                                         if sols else "no way"))
                    for x, v in sols[0].items():
                        if x.endswith("°"):
                            continue
                        b, i, c, s = decode(x)
                        if i is not None and not c and x not in st.parts:   # a substring of a starting strand
                            if f[1] != b or st.S[SIDE[b]] != st.S0[SIDE[b]]:
                                raise ZPError(f"{display(x)}: name a substring of {b} in a split of {b} "
                                              f"while {b} is as it started")
                        st.parts[x] = v
                    for x in f[2]:                      # a copy equals its parent; a known copy names its parent
                        px = parent(x) if not x.endswith("°") else None
                        if px is None:
                            continue
                        pv = st.S0[SIDE[px[:-1]]] if px.endswith("°") else st.parts.get(px)
                        if pv is None:
                            st.parts[px] = st.parts[x]
                        elif pv != st.parts[x]:
                            raise ZPError(f"{display(x)} is not a copy of {display(px).rstrip('°')}")
                    if f[1] in SIDE or f[1] in st.loc:  # parts of a strand now, or of a placed part, have places
                        k, o = where(st, f[1])
                        for x in f[2]:
                            if x.endswith("°"):
                                o += len(st.S0[SIDE[x[:-1]]])
                                continue
                            st.loc[x] = None if f[2].count(x) > 1 else (k, o)
                            o += len(st.parts[x])
                elif f[0] == "eq":
                    if place(st, f[1]) != place(st, f[2]):
                        raise ZPError(f"assertion fails: {f}")
                elif f[0] == "on":
                    if st.side[f[1]] != SIDE[f[2]]:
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
                raise ZPError(f"{X} -> {NAME[k]}.{v}: outside the strand")
            st.side[X] = k
            st.pos[X][k] = v
        elif op == "toggle":                            # to the other strand, where X last was there
            if st.pins[s[1]] is None:
                st.side[s[1]] ^= 1
        elif op == "jump":                              # X -> Y: X to Y's place
            X, Y = s[1], s[2]
            if st.at(Y) is None:
                raise ZPError(f"{X} -> {Y}: {Y} has no known position")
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
    nd, npl, nt = check(open(sys.argv[1], encoding="utf-8").read())
    print(f"{nd} definitions, {npl} stages, {nt} table entries: all parse and pass the static checks")
