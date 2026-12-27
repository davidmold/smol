#!/usr/bin/env python3
"""ZymePlan (provisional name), ZP Step 1 form (Susan Stepney, 26 Dec 2026; exploratory).
Parser and interpreter for the grammar in zymeplan_steps.md. Pointer semantics are those of the Step 10 language
(srlu.py), which was checked against smol; this file only changes the syntax and how a declarative step works.

Declarative step   { fact, ... }    make the facts true by moving only the pointers they name; a fact that names
                                    no pointer is a precondition (it must hold); a split  A = U·V  names the parts.
                                    All targets are evaluated on the state before the step.
Procedural steps   toggle X | X to Y | X to n | seek TAG | write [to PLACE | through TAG] | cut | skip
A run reports, for each declarative step, whether it moved a pointer. A plan is fully procedural for a case when
no declarative step moves anything: its declarative steps are then checks (asserts) and may be dropped.
Usage: zymeplan.py FILE   parses every definition and prints them back.
"""
import os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srlu as U  # noqa: E402  (State, copy, solve: the Step 10 semantics)

SIDE = {"A": 1, "B": 0}
NAME = {1: "A", 0: "B"}
PTRS = ("R", "W", "F")
WORDS = ("start", "end", "bind", "bindend")
ACTIONS = ("toggle", "seek", "write", "cut", "skip")
TAGCH = r"A-Z$%^}>?="


class ZPError(Exception):
    pass


TOK = re.compile(r"\s*(?:(≜|⊑|[{}(),;.=+\-·|])|(\d+)|([a-z][a-z0-9]*(?:-[a-z][a-z0-9]*)*)|([A-Z][A-Za-z0-9]*′*))")


def lex(src):
    out, i = [], 0
    while True:
        while i < len(src) and src[i].isspace():
            i += 1
        if i >= len(src):
            return out
        prev = out[-1][1] if out else None
        if prev in ("seek", "through") or (prev == "(" and len(out) > 1 and out[-2][1] == "after"):
            m = re.compile(r"[%s]+" % TAGCH).match(src, i)
            if not m:
                raise ZPError(f"expected a tag at {src[i:i + 12]!r}")
            out.append(("tag", m.group()))
            i = m.end()
            continue
        m = TOK.match(src, i)
        if not m or m.end() == i:
            raise ZPError(f"cannot read {src[i:i + 15]!r}")
        i = m.end()
        for g, k in ((1, "sym"), (2, "num"), (3, "low"), (4, "up")):
            if m.group(g):
                out.append((k, m.group(g)))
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
        levels = [self.body()]
        while self.peek()[1] == "⊑":
            self.take()
            levels.append(self.body())
        return levels

    def body(self):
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
            return [("decl", facts)]
        if v in ACTIONS:
            return [self.action()]
        if k == "up" and v in PTRS and self.peek(1)[1] == "to":
            return [self.action()]
        if k == "low":                                  # use of a definition: expand its first (most abstract) level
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
            body = [sub.get(t[1], t) for t in toks]
            return Parser(body, self.defs).chain()[0]
        raise ZPError(f"unexpected {v!r}")

    def action(self):
        v = self.take()
        if v == "toggle":
            return ("toggle", self.take(kind="up"))
        if v == "seek":
            return ("seek", self.take(kind="tag"))
        if v == "cut":
            return ("cut",)
        if v == "skip":
            return ("skip",)
        if v == "write":
            if self.peek()[1] == "to":
                self.take()
                return ("write_to", self.place())
            if self.peek()[1] == "through":
                self.take()
                return ("write_through", self.take(kind="tag"))
            return ("write",)
        X = v                                           # X to Y | X to n
        self.take("to")
        if self.peek()[1] in PTRS + ("I",) and self.peek(1)[1] in (";", "⊑", None, "eof"):
            return ("jump", X, self.take())
        if self.peek()[1] in PTRS + ("I",) and self.peek(1)[0] == "eof":
            return ("jump", X, self.take())
        return ("set", X, self.offset())

    def fact(self):
        k, v = self.peek()
        if v in PTRS and self.peek(1)[1] == "=":
            self.take(); self.take("=")
            return ("at", v, self.place())
        if v in PTRS and self.peek(1)[1] == "on":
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
        s = self.take(kind="up")
        self.take(".")
        return (s, self.offset())

    def offset(self):
        terms = [(1, self.term())]
        while self.peek()[1] in ("+", "-"):
            sg = 1 if self.take() == "+" else -1
            terms.append((sg, self.term()))
        return terms

    def term(self):
        k, v = self.take(), None
        if re.fullmatch(r"\d+", k):
            return ("num", int(k))
        if k == "|":
            parts = [self.take(kind="up")]
            while self.peek()[1] == "·":
                self.take(); parts.append(self.take(kind="up"))
            self.take("|")
            return ("len", parts)
        if k == "after":
            self.take("(")
            tag = self.take(kind="tag")
            self.take(")")
            return ("after", tag)
        if k in WORDS:
            return ("word", k)
        if re.fullmatch(r"[a-z]", k):
            return ("param", k)                         # a number parameter (k, j): given a value when run
        raise ZPError(f"bad offset term {k!r}")


def load(text):
    """Definitions  name[(params)] ≜ chain,  one per line ('\\' continues; '--' comments). Returns
    {name: (params, chain levels as text, parsed levels)}."""
    lines, buf = [], ""
    for ln in text.splitlines():
        ln = re.sub(r"--.*", "", ln).rstrip()
        if ln.endswith("\\"):
            buf += ln[:-1] + " "
            continue
        buf += ln
        if buf.strip():
            lines.append(buf.strip())
        buf = ""
    defs, out = {}, {}
    for ln in lines:
        m = re.match(r"([a-z][a-z0-9\-]*)\s*(?:\(([^)]*)\))?\s*≜\s*(.*)", ln)
        if not m:
            raise ZPError(f"not a definition: {ln!r}")
        name, params, body = m.group(1), [p.strip() for p in (m.group(2) or "").split(",") if p.strip()], m.group(3)
        toks = lex(body)
        cut = toks.index(("sym", "⊑")) if ("sym", "⊑") in toks else len(toks)
        defs[name] = (params, toks[:cut])
        levels = [s.strip() for s in body.split("⊑")]
        out[name] = (params, levels)
    return defs, out


def parse(text, defs):
    return Parser(lex(text), defs).chain()


# ------------------------------------------------------------------------------------------------- semantics
def val(st, terms, side, frm=0):
    tot = 0
    for sg, t in terms:
        if t[0] == "num":
            v = t[1]
        elif t[0] == "len":
            if any(x not in st.parts for x in t[1]):
                raise ZPError(f"part {t[1]} not named")
            v = sum(len(st.parts[x]) for x in t[1])
        elif t[0] == "after":
            i = st.S[side].find(t[1], frm)
            if i < 0:
                raise ZPError(f"after({t[1]}): not found")
            v = i + len(t[1])
        elif t[0] == "param":
            raise ZPError(f"parameter {t[1]} has no value")
        else:
            v = {"start": 0, "end": len(st.S[side]), "bind": st.bind[side], "bindend": st.bindend[side]}[t[1]]
        tot += sg * v
    return tot


def side_of(s):
    if s not in SIDE:
        raise ZPError(f"{s} is not a strand")
    return SIDE[s]


def run(prog, A, B, bind, bindend, cond="2222"):
    """Returns (state, moved): moved[i] is True when declarative step i moved a pointer."""
    st = U.State(A, B, bind, bindend, cond)
    moved = []
    for s in prog:
        if st.dead == "maxlen":
            break
        if st.dead:
            raise ZPError("step after the reaction ended")
        op = s[0]
        if op == "decl":
            facts = s[1]
            for f in facts:
                if f[0] == "split":
                    sols = U.solve(f[2], st.S0[side_of(f[1])], st.parts)
                    if len(sols) != 1:
                        raise ZPError(f"{f[1]} = {'·'.join(f[2])}: {len(sols)} splits")
                    st.parts.update(sols[0])
            new = {}
            for f in facts:
                if f[0] == "eq":
                    (s1, o1), (s2, o2) = f[1], f[2]
                    if val(st, o1, side_of(s1)) != val(st, o2, side_of(s2)):
                        raise ZPError(f"precondition fails: {f}")
                elif f[0] == "on":
                    X, k = f[1], side_of(f[2])
                    new[X] = (k, st.pos[X][k])
                elif f[0] == "at":
                    X, (k, off) = f[1], f[2]
                    k = side_of(k)
                    new[X] = (k, val(st, off, k))
            mv = False
            for X, (k, v) in new.items():
                if st.pins[X] is not None and st.pins[X] != k:
                    raise ZPError(f"not realisable: {X} is fixed on {NAME[st.pins[X]]}")
                if v is not None and not 0 <= v <= len(st.S[k]):
                    raise ZPError(f"{X} = {NAME[k]}.{v} is outside the strand")
                if (st.side[X], st.at(X)) != (k, v):
                    mv = True
                st.side[X] = k
                st.pos[X][k] = v
            moved.append(mv)
        elif op == "toggle":
            if s[1] in PTRS and st.pins[s[1]] is None:
                st.side[s[1]] ^= 1
        elif op == "jump":
            X, Y = s[1], s[2]
            if Y == "I":
                if st.pins[X] is None or st.pins[X] == st.s_I:
                    st.side[X] = st.s_I
                    st.pos[X][st.s_I] = None
                else:
                    raise ZPError("control: F to I blocked by a fixed F")
            elif st.pins[X] is None or st.pins[X] == st.side[Y]:
                st.side[X] = st.side[Y]
                st.pos[X][st.side[X]] = st.at(Y)
        elif op == "set":
            st.pos[s[1]][st.side[s[1]]] = val(st, s[2], st.side[s[1]])
        elif op == "seek":
            st.pos["F"][st.side["F"]] = val(st, [(1, ("after", s[1]))], st.side["F"])
        elif op in ("write", "write_to", "write_through"):
            rs = st.side["R"]
            r = st.at("R")
            if r is None:
                raise ZPError("R has no known position")
            if op == "write":
                U.copy(st, rs, None)
            else:
                if op == "write_to":
                    k, off = s[1]
                    if side_of(k) != rs:
                        raise ZPError(f"write to {k}: R is on {NAME[rs]}")
                    b = val(st, off, rs)
                else:
                    b = val(st, [(1, ("after", s[1]))], rs, frm=r)
                if b < r:
                    raise ZPError("write: the stop is behind R")
                U.copy(st, rs, b - r)
        elif op == "cut":
            fs, f = st.side["F"], st.at("F")
            if f is None:
                raise ZPError("cut: F has no known position")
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
    return st, moved


# ------------------------------------------------------------------- translation from the Step 10 syntax (srlu)
def _terms(terms, strand):
    out = []
    for sg, t in terms:
        if t[0] == "num":
            x = str(t[1])
        elif t[0] == "len":
            x = "|" + "·".join(t[1]) + "|"
        elif t[0] == "after":
            x = f"after({t[1]})"
        elif t[1] == "end0":
            x = f"|{strand}|"
        else:
            x = t[1]
        out.append(("" if not out else (" + " if sg > 0 else " - ")) + x)
    return "".join(out)


def from_srlu(ops):
    """Step 10 parsed program (srlu.Parser) -> ZP Step 1 text. Covers the D programs and P blocks."""
    out = []
    for s in ops:
        if s[0] == "where":
            out.append("{%s = %s}" % (s[1], "·".join(s[2])))
        elif s[0] == "move":
            out.append("{" + ", ".join(f"{X} = {k}.{_terms(t, k)}" for X, k, t in s[1]) + "}")
        elif s[0] == "wr":
            k, lo, hi = s[1], s[2], s[3]
            out.append("{R = %s.%s}" % (k, "start" if lo is None else _terms(lo, k)))
            out.append("write to %s.%s" % (k, "end" if hi is None else _terms(hi, k)))
        elif s[0] == "cut":
            out.append("cut")
        elif s[0] == "block":
            for m in s[1]:
                if m[0] == "toggle":
                    out.append(f"toggle {m[1]}")
                elif m[0] in ("to", "toI"):
                    out.append(f"{m[1]} to {m[2] if m[0] == 'to' else 'I'}")
                elif m[0] == "set" and len(m[2]) == 1 and m[2][0][1][0] == "after":
                    out.append(f"seek {m[2][0][1][1]}")
                else:
                    out.append(f"{m[1]} to {_terms(m[2], '?')}")
        elif s[0] == "wrR":
            hi = s[1]
            if hi is None:
                out.append("write")
            elif len(hi) == 1 and hi[0][1][0] == "after":
                out.append(f"write through {hi[0][1][1]}")
            else:
                raise ZPError("wr(R..p) with a general p needs R's strand: write it by hand")
        else:
            raise ZPError(f"cannot translate {s[0]}")
    return " ; ".join(out) if out else "skip"


if __name__ == "__main__":
    defs, txt = load(open(sys.argv[1], encoding="utf-8").read())
    for name, (params, levels) in txt.items():
        for i, lv in enumerate(levels):
            parse(lv, defs)
    print(f"{len(txt)} definitions, {sum(len(v[1]) for v in txt.values())} levels: all parse")
