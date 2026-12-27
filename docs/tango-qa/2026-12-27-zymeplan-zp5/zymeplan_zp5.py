#!/usr/bin/env python3
"""ZymePlan (provisional name), ZP Step 5 form (Susan Stepney, 27 Dec 2026; exploratory): ZP Step 2, plus the instruction pointer I as a pointer
(toggle I, move I to F, {I on B}; ZP Step 4), plus reaction tables (ZP Step 5; split_tables). Earlier: zymeplan_zp1.py (ZP Step 1), zymeplan_zp2.py (ZP Steps 2-3), zymeplan_zp4.py (ZP Step 4).
Parser and interpreter for the grammar in zymeplan_steps.md. Pointer semantics are those of the Step 10 language
(srlu.py), which was checked against smol.

Names: A, B are the strands now (side 1, side 0); A₀, B₀ (or A0, B0) are their contents when the reaction began.
Declarative   { fact, ... }     a statement of what is true here. It changes nothing; a false one is an error.
              A split  A = U·V  also names the parts U, V for later steps.
Procedural    abstract:  move X to PLACE, ...             put the pointers there, by a route not yet given
              concrete:  move R to F | move W to F | toggle X | search [TAG] | copy [to PLACE | through TAG]
                         | cleave | skip
A plan is concrete when it has no abstract move.
Usage: zymeplan.py FILE   parses every definition.
"""
import os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srlu as U  # noqa: E402  (State, copy, solve: the Step 10 semantics)

SIDE = {"A": 1, "B": 0}
NAME = {1: "A", 0: "B"}
PTRS = ("R", "W", "F")
WORDS = ("start", "end", "bind", "bindend")
VERBS = ("move", "toggle", "search", "copy", "cleave", "skip")
TAGCH = r"A-Z$%^}>?="


class ZPError(Exception):
    pass


TOK = re.compile(r"\s*(?:(≜|⊑|[{}(),;.=+\-·|])|(\d+)|([a-z][a-z0-9]*(?:-[a-z][a-z0-9]*)*)|([A-Z][A-Za-z]*(?:₀|0)?))")


def lex(src):
    out, i = [], 0
    tag = re.compile(r"[%s]+" % TAGCH)
    while True:
        while i < len(src) and src[i].isspace():
            i += 1
        if i >= len(src):
            return out
        prev = out[-1][1] if out else None
        if prev in ("search", "through", "past"):
            m = tag.match(src, i)
            if m:
                out.append(("tag", m.group()))
                i = m.end()
                continue
            if prev != "search":
                raise ZPError(f"expected a tag at {src[i:i + 12]!r}")
        m = TOK.match(src, i)
        if not m or m.end() == i:
            raise ZPError(f"cannot read {src[i:i + 15]!r}")
        i = m.end()
        for g, k in ((1, "sym"), (2, "num"), (3, "low"), (4, "up")):
            if m.group(g):
                out.append((k, m.group(g).replace("0", "₀") if g == 4 else m.group(g)))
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
            return Parser([sub.get(t[1], t) for t in toks], self.defs).chain()[0]
        raise ZPError(f"unexpected {v!r}")

    def action(self):
        v = self.take()
        if v == "toggle":
            return ("toggle", self.take(kind="up"))
        if v == "search":
            return ("search", self.take() if self.peek()[0] == "tag" else None)
        if v == "cleave":
            return ("cleave",)
        if v == "skip":
            return ("skip",)
        if v == "copy":
            if self.peek()[1] == "to":
                self.take()
                return ("copy_to", self.place())
            if self.peek()[1] == "through":
                self.take()
                return ("copy_through", self.take(kind="tag"))
            return ("copy",)
        # move
        X = self.take(kind="up")
        self.take("to")
        if self.peek()[1] == "F" and self.peek(1)[1] != ".":
            self.take()
            if X not in ("R", "W", "I"):
                raise ZPError(f"move {X} to F: only R, W and I (the > opcode)")
            return ("jump", X)
        asg = [(X, self.place())]
        while self.peek()[1] == "," and self.peek(1)[1] in PTRS and self.peek(2)[1] == "to":
            self.take(",")
            Y = self.take()
            self.take("to")
            asg.append((Y, self.place()))
        return ("move", asg)

    def fact(self):
        k, v = self.peek()
        if v in PTRS and self.peek(1)[1] == "=":
            self.take(); self.take("=")
            return ("at", v, self.place())
        if v in PTRS + ("I",) and self.peek(1)[1] == "on":
            self.take(); self.take("on")
            return ("on", v, self.take(kind="up"))
        if k == "up" and self.peek(1)[1] == "=":       # split  A = U·V
            self.take(); self.take("=")
            parts = [self.take(kind="up")]
            while self.peek()[1] == "·":
                self.take(); parts.append(self.take(kind="up"))
            return ("split", v, parts)
        p1 = self.place()
        self.take("=")
        return ("eq", p1, self.place())

    def place(self):
        if self.peek()[1] == "past":
            self.take()
            tag = self.take(kind="tag")
            self.take("from")
            if self.peek()[1] in PTRS and self.peek(1)[1] != ".":
                return ("past", tag, ("ptr", self.take()))
            return ("past", tag, self.place())
        s = self.take(kind="up")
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
            return ("param", k)                         # a number parameter (k, j): given a value when run
        raise ZPError(f"bad offset term {k!r}")


RESERVED = {"A", "B", "R", "W", "F", "I"}


def split_tables(lines):
    """ZP Step 5: reaction tables.
        table NAME
          X ⋗ Y ≜ chain        the reaction plan of X ⋗ Y: in it, A is X's strand and B is Y's
          X ▶ Y                X and Y do not bind with X as A
        end
    A pair that is not listed is unspecified: the reaction may do anything.
    Returns (other lines, {NAME: [(X, op, Y, body or None)]})."""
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
    for name, rows in tables.items():                  # static: each ordered pair at most once; a missing pair
        pairs = [(r[0], r[2]) for r in rows]            # is unspecified (the reaction may do anything)
        twice = sorted({f"{x} {y}" for x, y in pairs if pairs.count((x, y)) > 1})
        if twice:
            raise ZPError(f"table {name}: repeated pairs {twice}")
    return rest, tables


def load_tables(text):
    return split_tables(_lines(text))[1]


def _lines(text):
    """Logical lines. A line continues the one before when it ends in '\\', or when the one before ends in ';', ','
    or '≜', or when it starts with '⊑'."""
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
    """Definitions  name[(params)] ≜ chain  (see _lines for layout; '--' comments); tables are skipped."""
    lines = _lines(text)
    lines = split_tables(lines)[0]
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
def side_of(s):
    if s not in SIDE:
        raise ZPError(f"{s} is not a strand")
    return SIDE[s]


def string(st, x):
    if x in SIDE:
        return st.S[SIDE[x]]                            # the strand now
    if x.endswith("₀") and x[:-1] in SIDE:
        return st.S0[SIDE[x[:-1]]]                      # its contents when the reaction began
    if x in st.parts:
        return st.parts[x]
    raise ZPError(f"{x} is not named")


def offset(st, terms, side):
    tot = 0
    for sg, t in terms:
        if t[0] == "num":
            v = t[1]
        elif t[0] == "len":
            v = sum(len(string(st, x)) for x in t[1])
        elif t[0] == "param":
            raise ZPError(f"parameter {t[1]} has no value")
        else:
            v = {"start": 0, "end": len(st.S[side]), "bind": st.bind[side], "bindend": st.bindend[side]}[t[1]]
        tot += sg * v
    return tot


def place(st, p):
    """-> (side, index)."""
    if p[0] == "at":
        k = side_of(p[1])
        return k, offset(st, p[2], k)
    _, tag, frm = p
    if frm[0] == "ptr":
        k, i = st.side[frm[1]], st.at(frm[1])
        if i is None:
            raise ZPError(f"{frm[1]} has no known position")
    else:
        k, i = place(st, frm)
    j = st.S[k].find(tag, i)
    if j < 0:
        raise ZPError(f"past {tag}: not found")
    return k, j + len(tag)


def run(prog, A, B, bind, bindend, cond="2222"):
    """Returns (state, n_abstract): the number of abstract moves executed."""
    st = U.State(A, B, bind, bindend, cond)
    n_abs = 0
    for s in prog:
        if st.dead == "maxlen":
            break
        if st.dead:
            raise ZPError("step after the reaction ended")
        op = s[0]
        if op == "assert":
            for f in s[1]:
                if f[0] == "split":
                    sols = U.solve(f[2], string(st, f[1]), {x: string(st, x) for x in st.parts})
                    if len(sols) != 1:
                        raise ZPError(f"assertion fails: {f[1]} = {'·'.join(f[2])} ({len(sols)} splits)")
                    st.parts.update(sols[0])
                elif f[0] == "eq":
                    if place(st, f[1]) != place(st, f[2]):
                        raise ZPError(f"assertion fails: {f}")
                elif f[0] == "on":
                    if (st.s_I if f[1] == "I" else st.side[f[1]]) != side_of(f[2]):
                        raise ZPError(f"assertion fails: {f[1]} on {f[2]}")
                elif f[0] == "at":
                    if (st.side[f[1]], st.at(f[1])) != place(st, f[2]):
                        raise ZPError(f"assertion fails: {f[1]} = {f[2]}")
        elif op == "move":                              # abstract: all targets evaluated first
            n_abs += 1
            new = [(X, place(st, p)) for X, p in s[1]]
            for X, (k, v) in new:
                if st.pins[X] is not None and st.pins[X] != k:
                    raise ZPError(f"not realisable: {X} is fixed on {NAME[st.pins[X]]}")
                if not 0 <= v <= len(st.S[k]):
                    raise ZPError(f"move {X} to {NAME[k]}.{v}: outside the strand")
                st.side[X] = k
                st.pos[X][k] = v
        elif op == "toggle":
            if s[1] == "I":                             # execution passes to the other strand's code
                if st.pins["I"] is None:
                    st.s_I ^= 1
            elif st.pins[s[1]] is None:
                st.side[s[1]] ^= 1
        elif op == "jump":                              # the > opcode: X to F, strand included
            X = s[1]
            if X == "I":                                # I's position is not modelled, only its strand
                if st.pins["I"] is None or st.pins["I"] == st.side["F"]:
                    st.s_I = st.side["F"]
                continue
            if st.pins[X] is None or st.pins[X] == st.side["F"]:
                st.side[X] = st.side["F"]
                st.pos[X][st.side[X]] = st.at("F")
        elif op == "search":
            if s[1] is None:                            # empty search: F to I (I's position is not modelled)
                if st.pins["F"] is None or st.pins["F"] == st.s_I:
                    st.side["F"] = st.s_I
                    st.pos["F"][st.s_I] = None
                else:
                    raise ZPError("control: an empty search is blocked by a fixed F")
            else:                                       # F just past the first TAG on F's strand; none: its start
                k = st.side["F"]
                j = st.S[k].find(s[1])
                st.pos["F"][k] = 0 if j < 0 else j + len(s[1])
        elif op in ("copy", "copy_to", "copy_through"):
            rs, r = st.side["R"], st.at("R")
            if r is None:
                raise ZPError("R has no known position")
            if op == "copy":
                U.copy(st, rs, None)
            else:
                k, b = place(st, s[1] if op == "copy_to" else ("past", s[1], ("ptr", "R")))
                if k != rs:
                    raise ZPError(f"copy to {NAME[k]}: R is on {NAME[rs]}")
                if b < r:
                    raise ZPError("copy: the stop is behind R")
                U.copy(st, rs, b - r)
        elif op == "cleave":
            fs, f = st.side["F"], st.at("F")
            if f is None:
                raise ZPError("cleave: F has no known position")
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
    return st, n_abs


# ------------------------------------------------------------------- translation from the Step 10 syntax (srlu)
def _terms(terms, strand):
    out = []
    for sg, t in terms:
        if t[0] == "num":
            x = str(t[1])
        elif t[0] == "len":                             # Step 10's |A|, |U| meant the strings at the start
            x = "|" + "·".join(p + "₀" if p in SIDE else p for p in t[1]) + "|"
        elif t[0] == "after":
            raise ZPError("after() inside an offset: write it by hand")
        elif t[1] == "end0":
            x = f"|{strand}₀|"
        else:
            x = t[1]
        out.append(("" if not out else (" + " if sg > 0 else " - ")) + x)
    return "".join(out)


def from_srlu(ops):
    """Step 10 parsed D program (srlu.Parser) -> ZP Step 2 text."""
    out = []
    for s in ops:
        if s[0] == "where":
            out.append("{%s = %s}" % (s[1], "·".join(s[2])))
        elif s[0] == "move":
            out.append("move " + ", ".join(f"{X} to {k}.{_terms(t, k)}" for X, k, t in s[1]))
        elif s[0] == "wr":
            k, lo, hi = s[1], s[2], s[3]
            out.append("move R to %s.%s" % (k, "start" if lo is None else _terms(lo, k)))
            out.append("copy to %s.%s" % (k, "end" if hi is None else _terms(hi, k)))
        elif s[0] == "cut":
            out.append("cleave")
        else:
            raise ZPError(f"cannot translate {s[0]}")
    return " ; ".join(out) if out else "skip"


if __name__ == "__main__":
    defs, txt = load(open(sys.argv[1], encoding="utf-8").read())
    for name, (params, levels) in txt.items():
        for lv in levels:
            parse(lv, defs)
    print(f"{len(txt)} definitions, {sum(len(v[1]) for v in txt.values())} plans: all parse")
