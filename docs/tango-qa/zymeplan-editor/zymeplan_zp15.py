#!/usr/bin/env python3
"""ZymePlan ZP Step 15 (Susan Stepney, 28 Dec 2026; exploratory): the frozen syntax with SStr assertions
(zymeplan_definition_zp15.md), and an interpreter that checks plans by symbolic execution.

The state is symbolic: each strand is a list of atoms (S, S_i, and copies S^{p} with p the path down the copy tree);
no strings are needed. Pointer positions are atom edges (or a binding site, until a req: fact ties it to an edge).
Checks, in order, with the kind of each problem found:
  syntax          the grammar (line numbers given)
  static          names, the initial line (no copies, no products), every copy and cleave followed by an SStr
                  line, a stage ending in an SStr line, uses (known definitions, arity, arguments), the table
  dynamic         symbolic execution of every stage: each place must be an atom that is in A or B exactly once;
                  pointers must have known positions (F is unknown after a copy; a binding site needs a req:);
                  copies stop ahead of R on R's strand and may not read where they write; each SStr line must
                  be what the actions make (after a copy, which atoms the copy wrote over is read from the line,
                  and the length condition this needs is reported); sem: facts must hold; req: facts tie binding
                  sites to atom edges (or must hold); no step after the reaction has ended
  refinement      every stage starts and ends with the specification's lines, and keeps the lines of the stage
                  before it, in order
  implementation  the final stage of each chain uses only what Stringmol can do (src/reaction.rs): F is moved by
                  a search ($), which looks only on F's own strand; R and W move only to F (>); a pointer can
                  toggle (^); copy, cleave. A direct move of R or W to a place, a move of F to the other strand,
                  or a move to another pointer than F is "magic" there. A suggested lowering is given.
Amended at IDE Step 6 (Susan Stepney, 30 Dec 2026): a head may be name(X ⋗ Y); a table entry's use may name the
entry's own strands (they are mapped to A and B when parsed). Plans written before mean the same.
Amended at IDE Step 7 (31 Dec 2026): A and B are not reserved. They are ordinary names, used as the default
parameters of a definition without any; a table entry names its own strands (A and B no longer mean the entry's
strand 1 and strand 2). Only the pointer names R, W and F are reserved, in the text form.
Usage: zymeplan_zp15.py FILE [--lower]    (--lower prints each chain's final stage with its magic moves lowered)
"""
import re, sys

PTRS = ("R", "W", "F")
RESERVED = {"R", "W", "F"}         # IDE Step 7: A and B are ordinary names; R, W, F are pointers
ACTION_WORDS = ("toggle", "copy", "cleave", "skip", "to", "on")
SUBD = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
SUPD = str.maketrans("0123456789,", "⁰¹²³⁴⁵⁶⁷⁸⁹˒")


class Issue(Exception):
    def __init__(self, kind, msg, line=None, fix=None):
        super().__init__(msg)
        self.kind, self.msg, self.line, self.fix = kind, msg, line, fix

    def text(self, where=""):
        s = f"{where}line {self.line}: " if self.line else where
        return f"{s}[{self.kind}] {self.msg}" + (f"\n      suggestion: {self.fix}" if self.fix else "")


# ---------------------------------------------------------------- lexer
TOKRE = re.compile(r"""(?P<sp>[ \t]+)|(?P<nl>\n)|(?P<arrow>->)|(?P<sym>[≜⊑⋗▶{}(),;+@=.^_:⊥])|(?P<nat>\d+)
                       |(?P<up>[A-Z][A-Z0-9]*)|(?P<low>[a-z][a-z0-9]*(?:-[a-z0-9]+)*)|(?P<bad>.)""", re.X)


def lex(src):
    out, line = [], 1
    for raw in src.split("\n"):
        code = re.split(r"%--|--", raw, maxsplit=1)[0]
        for m in TOKRE.finditer(code):
            k = m.lastgroup
            if k == "sp":
                continue
            if k == "bad":
                hint = "-> (a move)" if m.group() == ">" else None
                raise Issue("syntax", f"unexpected character {m.group()!r}", line, fix=hint and f"did you mean {hint}?")
            out.append((k, m.group(), line))
        out.append(("nl", "\n", line))
        line += 1
    out.append(("eof", "", line))
    return out


# ---------------------------------------------------------------- parser
class Parser:
    def __init__(self, toks):
        self.t, self.i = toks, 0

    def peek(self, k=0):
        return self.t[self.i + k]

    def take(self, val=None, kind=None):
        k, v, ln = self.t[self.i]
        if (val is not None and v != val) or (kind is not None and k != kind):
            want = repr(val) if val is not None else kind
            raise Issue("syntax", f"expected {want}, got {v!r}" if v != "\n" else f"expected {want}, got end of line", ln)
        self.i += 1
        return v

    def skip_nl(self):
        while self.peek()[0] == "nl":
            self.i += 1

    def plan(self):
        defs = []
        self.skip_nl()
        while self.peek()[0] != "eof":
            defs.append(self.definition())
            self.skip_nl()
        return defs

    def line_has_def(self):
        """At a line start: does this line begin a definition (a def_name ... ≜) or a table?"""
        k, v, ln = self.peek()
        if k == "low" and v == "table":
            return True
        if k != "low":
            return False
        j = self.i
        while self.t[j][0] not in ("nl", "eof"):
            if self.t[j][1] == "≜":
                return True
            j += 1
        return False

    def definition(self):
        ln = self.peek()[2]
        if self.peek()[1] == "table":
            self.take("table")
            name = self.take(kind="low")
            entries = []
            self.skip_nl()
            while self.peek()[1] != "end":
                if self.peek()[0] == "eof":
                    raise Issue("syntax", f"table {name}: no 'end'", ln)
                eln = self.peek()[2]
                x = self.take(kind="up")
                op = self.take()
                if op not in ("⋗", "▶"):
                    raise Issue("syntax", f"expected ⋗ or ▶, got {op!r}", eln)
                y = self.take(kind="up")
                if op == "⋗":
                    self.take("≜")
                    ch = self.chain(table=True)
                    # IDE Step 7: an entry names its own strands, and A and B are not special. Inside the
                    # checker an entry's strands are called A (strand 1) and B (strand 2), so the entry's names
                    # are mapped to those once, here; args_src keeps the names as written, for the static check.
                    if x != y:
                        ren = {x: "A", y: "B"}
                        for k, sg in enumerate(ch):
                            if sg["kind"] == "use":
                                sg["args_src"] = list(sg["args"])
                                sg["args"] = [ren.get(a, "?" + a) for a in sg["args"]]
                            else:
                                ch[k] = rename_stage(sg, ren)
                    else:
                        for sg in ch:
                            if sg["kind"] == "use":
                                sg["args_src"] = list(sg["args"])
                                if sg["args"] == [x, x]:
                                    sg["args"] = ["A", "B"]     # X ⋗ X ≜ d(X, X): in the entry's order
                    entries.append(dict(x=x, op=op, y=y, chain=ch, line=eln))
                else:
                    entries.append(dict(x=x, op=op, y=y, line=eln))
                self.skip_nl()
            self.take("end")
            return dict(kind="table", name=name, entries=entries, line=ln)
        name = self.take(kind="low")
        params = []
        head_op = None
        if self.peek()[1] == "(":
            params, head_op = self.names(head=True)
        self.take("≜")
        return dict(kind="def", name=name, params=params, head_op=head_op, chain=self.chain(), line=ln)

    def names(self, head=False):
        """(X, Y), or in a definition's head also (X ⋗ Y) (IDE Step 6: X binds Y and executes; the same meaning)."""
        self.take("(")
        out = [self.take(kind="up")]
        sep = None
        while self.peek()[1] == "," or (head and self.peek()[1] == "⋗" and sep is None):
            sep = self.take()
            out.append(self.take(kind="up"))
        if head:
            self.take(")")
            return out, sep
        self.take(")")
        return out

    def chain(self, table=False):
        stages = [self.stage(table)]
        while True:
            j = self.i
            self.skip_nl()
            if self.peek()[1] == "⊑":
                self.take("⊑")
                stages.append(self.stage(table))
            else:
                self.i = j
                return stages

    def at_stage_end(self, table):
        k, v, ln = self.peek()
        if k == "eof" or v == "⊑":
            return True
        if table and (k == "up" or v == "end"):
            return True
        return False

    def stage(self, table):
        self.skip_nl_in_stage()
        k, v, ln = self.peek()
        if k == "low" and v not in ACTION_WORDS and not self.line_has_def():
            name = self.take()
            args = self.names() if self.peek()[1] == "(" else []
            return dict(kind="use", name=name, args=args, line=ln)
        steps = []
        while True:
            self.skip_nl_in_stage()
            k, v, ln = self.peek()
            if k == "eof" or v == "⊑" or (self.peek_line_start() and self.line_has_def()) or \
                    (table and (k == "up" and self.t[self.i + 1][1] in ("⋗", "▶") or v == "end")):
                break
            steps.append(self.step())
            k, v, _ = self.peek()
            if v == ";":
                self.take(";")
            elif k not in ("nl", "eof"):
                raise Issue("syntax", f"expected ; or a new line after a step, got {v!r}", ln)
        if not steps:
            raise Issue("syntax", "an empty stage", ln)
        return dict(kind="steps", steps=steps, line=steps[0]["line"])

    def peek_line_start(self):
        return self.i == 0 or self.t[self.i - 1][0] == "nl"

    def skip_nl_in_stage(self):
        while self.peek()[0] == "nl":
            self.i += 1

    def step(self):
        k, v, ln = self.peek()
        if v == "{":
            return self.assertion()
        if v in PTRS and self.t[self.i + 1][1] == "->":
            X = self.take()
            self.take("->")
            if self.peek()[1] in PTRS and self.t[self.i + 1][1] != ".":
                return dict(kind="jump", X=X, Y=self.take(), line=ln)
            return dict(kind="move", X=X, p=self.place(), line=ln)
        if v == "toggle":
            self.take()
            X = self.take(kind="up")
            if X not in PTRS:
                raise Issue("syntax", f"toggle {X}: a pointer is R, W or F", ln)
            return dict(kind="toggle", X=X, line=ln)
        if v == "copy":
            self.take()
            if self.peek()[1] == "to":
                self.take()
                return dict(kind="copy", p=self.place(), line=ln)
            return dict(kind="copy", p=None, line=ln)
        if v in ("cleave", "skip"):
            self.take()
            return dict(kind=v, line=ln)
        raise Issue("syntax", f"not a step: {v!r}", ln)

    def atom(self):
        ln = self.peek()[2]
        b = self.take(kind="up")
        idx, path = None, ()
        if self.peek()[1] == "_":
            self.take("_")
            idx = int(self.take(kind="nat"))
            if idx < 1:
                raise Issue("syntax", f"{b}_{idx}: substrings are numbered from 1", ln)
        if self.peek()[1] == "^":
            self.take("^")
            if self.peek()[1] == "{":
                self.take("{")
                path = [int(self.take(kind="nat"))]
                while self.peek()[1] == ",":
                    self.take(",")
                    path.append(int(self.take(kind="nat")))
                self.take("}")
            else:
                path = [int(self.take(kind="nat"))]
            if any(x < 1 for x in path):
                raise Issue("syntax", "copies are numbered from 1", ln)
        return (b, idx, tuple(path))

    def place(self):
        ln = self.peek()[2]
        a = self.atom()
        self.take(".")
        w = self.take(kind="low")
        if w not in ("start", "end", "bind"):
            raise Issue("syntax", f".{w}: a place is .start, .end or .bind", ln)
        return dict(atom=a, w=w, line=ln)

    def assertion(self):
        ln = self.peek()[2]
        self.take("{")
        k, v, _ = self.peek()
        if v in ("sem", "req") and self.t[self.i + 1][1] == ":":
            self.take()
            self.take(":")
            f = self.fact()
            self.take("}")
            return dict(kind=v, fact=f, line=ln)
        if v in PTRS and self.t[self.i + 1][1] in ("@", "on") or self.t[self.i + 1][1] == "." and \
                self.t[self.i + 3][1] == "=":
            raise Issue("syntax", "a fact needs sem: or req: (a plain { } is a schema)", ln,
                        fix="write {sem: ...} for a fact that follows from the semantics, {req: ...} for a condition "
                            "ZymeCode must establish")
        strands = [self.strand()]
        while self.peek()[1] == ",":
            self.take(",")
            strands.append(self.strand())
        self.take("}")
        return dict(kind="sstr", strands=strands, line=ln)

    def strand(self):
        if self.peek()[1] == "⊥":
            self.take()
            return []
        out = [self.atom()]
        while self.peek()[1] == "+":
            self.take("+")
            out.append(self.atom())
        return out

    def fact(self):
        ln = self.peek()[2]
        if self.peek()[1] in PTRS and self.t[self.i + 1][1] in ("@", "on"):
            X = self.take()
            op = self.take()
            if op == "@":
                return dict(kind="at", X=X, p=self.place(), line=ln)
            return dict(kind="on", X=X, S=self.take(kind="up"), line=ln)
        p = self.place()
        self.take("=")
        return dict(kind="eq", p=p, q=self.place(), line=ln)


def rename_stage(sg, ren):
    """A stage with its strand names renamed by `ren` (all at once)."""
    def ra(a):
        return (ren.get(a[0], a[0]),) + tuple(a[1:])

    def rp(p):
        return dict(p, atom=ra(p["atom"])) if isinstance(p, dict) and "atom" in p else p

    def rs(s):
        s = dict(s)
        if s["kind"] == "sstr":
            s["strands"] = [[ra(tuple(a)) for a in x] for x in s["strands"]]
        if s.get("p"):
            s["p"] = rp(s["p"])
        if s["kind"] in ("sem", "req"):
            f = dict(s["fact"])
            for k in ("p", "q"):
                if k in f:
                    f[k] = rp(f[k])
            if "S" in f:
                f["S"] = ren.get(f["S"], f["S"])
            s["fact"] = f
        return s
    if sg["kind"] == "use":
        return dict(sg, args=[ren.get(a, a) for a in sg["args"]])
    return dict(sg, steps=[rs(s) for s in sg["steps"]])


def parse(text):
    return Parser(lex(text)).plan()


# ---------------------------------------------------------------- names and display
def aname(a, fmt="tex"):
    b, i, p = a
    s = ",".join(map(str, p))
    if fmt == "uni":
        return b + (str(i).translate(SUBD) if i else "") + (s.translate(SUPD) if s else "")
    if fmt == "html":
        return b + (f"<sub>{i}</sub>" if i else "") + (f"<sup>{s}</sup>" if s else "")
    return b + (f"_{i}" if i else "") + ((f"^{{{s}}}" if len(p) > 1 else f"^{s}") if s else "")


def sstr_text(strands, fmt="tex"):
    return "{ " + " , ".join("+".join(aname(a, fmt) for a in s) if s else "⊥" for s in strands) + " }"


def step_text(s, fmt="tex"):
    arrow = "->" if fmt == "tex" else "→"
    k = s["kind"]
    if k == "sstr":
        return sstr_text(s["strands"], fmt)
    if k in ("sem", "req"):
        return "{ " + k + ": " + fact_text(s["fact"], fmt) + " }"
    if k == "move":
        return f"{s['X']} {arrow} {place_text(s['p'], fmt)}"
    if k == "jump":
        return f"{s['X']} {arrow} {s['Y']}"
    if k == "toggle":
        return f"toggle {s['X']}"
    if k == "copy":
        return "copy" + (f" to {place_text(s['p'], fmt)}" if s["p"] else "")
    return k


def place_text(p, fmt="tex"):
    return f"{aname(p['atom'], fmt)}.{p['w']}"


def fact_text(f, fmt="tex"):
    if f["kind"] == "at":
        return f"{f['X']} @ {place_text(f['p'], fmt)}"
    if f["kind"] == "on":
        return f"{f['X']} on {f['S']}"
    return f"{place_text(f['p'], fmt)} = {place_text(f['q'], fmt)}"


# ---------------------------------------------------------------- static checks
def static(defs):
    issues = []
    names = {}
    for d in defs:
        if d["name"] in names:
            issues.append(Issue("static", f"{d['name']} is defined twice (first at line {names[d['name']]['line']})",
                                d["line"]))
        names.setdefault(d["name"], d)
    for d in defs:
        if d["kind"] == "def":
            ps = d["params"]
            if len(set(ps)) != len(ps):
                issues.append(Issue("static", f"{d['name']}: parameters must be distinct", d["line"]))
            for p in ps:
                if p in RESERVED:
                    issues.append(Issue("static", f"{d['name']}: parameter {p} is a pointer name (R, W, F)", d["line"]))
            if ps and len(ps) != 2:
                issues.append(Issue("static", f"{d['name']}: a definition has two strand parameters (or none)",
                                    d["line"]))
            strands = ps if len(ps) == 2 else ["A", "B"]
            issues += static_chain(d["chain"], strands, names, d["name"])
        else:
            seen = {}
            for e in d["entries"]:
                key = (e["x"], e["y"])
                if key in seen:
                    issues.append(Issue("static", f"table {d['name']}: the pair {e['x']}, {e['y']} appears twice",
                                        e["line"]))
                seen[key] = e
                for m in (e["x"], e["y"]):
                    if m in RESERVED:
                        issues.append(Issue("static", f"table {d['name']}: {m} is a pointer name, not a strand name",
                                            e["line"]))
                if e["op"] == "⋗":
                    if e["x"] == e["y"] and any(sg["kind"] != "use" for sg in e["chain"]):
                        issues.append(Issue("static", f"table {d['name']}: in the entry {e['x']} ⋗ {e['y']} both "
                                            f"strands have the same name, so its chain must be a use", e["line"],
                                            fix=f"define the reaction as a plan, for example d({e['x']} ⋗ Y), and "
                                                f"use it: {e['x']} ⋗ {e['x']} ≜ d({e['x']}, {e['x']})"))
                        continue
                    issues += static_chain(e["chain"], ["A", "B"], names, f"{e['x']} ⋗ {e['y']}",
                                           shown=[e["x"], e["y"]] if e["x"] != e["y"] else [e["x"]])
    return issues


def atoms_of_initial(line, strands):
    """The initial SStr line -> {strand: number of atoms}; raises Issue if it is not a proper initial state."""
    if len(line["strands"]) != 2:
        raise Issue("static", "the initial line has exactly the two strands, and no products", line["line"])
    n = {}
    for S, st in zip(strands, line["strands"]):
        if not st:
            raise Issue("static", f"the initial line: strand {S} is ⊥", line["line"])
        for k, (b, i, p) in enumerate(st):
            if p:
                raise Issue("static", f"the initial line has a copy ({aname((b, i, p))}); a starting strand has none",
                            line["line"], fix=f"write {aname((b, i, ()))}")
            if b != S:
                raise Issue("static", f"the initial line: {aname((b, i, p))} is in the place of strand {S}", line["line"])
            want = None if len(st) == 1 else k + 1
            if i != want:
                raise Issue("static", f"the initial line: strand {S} should be "
                            + ("S" if len(st) == 1 else " + ".join(f"{S}_{j + 1}" for j in range(len(st)))).replace("S", S, 1)
                            + " (no index when it is not divided; indices 1, 2, ... in order)", line["line"])
        n[S] = len(st)
    return n


def static_chain(chain, strands, names, where, shown=None):
    issues = []
    init = None
    for si, sg in enumerate(chain):
        if sg["kind"] == "use":
            d = names.get(sg["name"])
            if d is None:
                issues.append(Issue("static", f"{where}: {sg['name']} is not defined", sg["line"]))
            elif d["kind"] == "table":
                issues.append(Issue("static", f"{where}: {sg['name']} is a table, not a plan", sg["line"]))
            else:
                if len(sg["args"]) != len(d["params"]):
                    issues.append(Issue("static", f"{where}: {sg['name']} takes {len(d['params'])} arguments, given "
                                        f"{len(sg['args'])}", sg["line"]))
                for a in sg.get("args_src", sg["args"]) if shown else sg["args"]:
                    if a not in (shown or strands):
                        fix = None
                        if shown and a in ("A", "B"):        # IDE Step 7: A and B no longer mean the entry's strands
                            fix = (f"name the entry's own strands, {sg['name']}({', '.join(shown * (3 - len(shown)))}): "
                                   f"A and B are ordinary names, not strand 1 and strand 2 (IDE Step 7)")
                        issues.append(Issue("static", f"{where}: argument {a} is not a strand here "
                                            f"({', '.join(shown or strands)})", sg["line"], fix=fix))
                if len(set(sg["args"])) != len(sg["args"]) and not (shown and len(shown) == 1):
                    issues.append(Issue("static", f"{where}: the two arguments must be different strands", sg["line"]))
            continue
        steps = sg["steps"]
        first = next((k for k, s in enumerate(steps) if s["kind"] == "sstr"), None)
        if first is None:
            issues.append(Issue("static", f"{where}, stage {si + 1}: no schema (the initial state)", sg["line"]))
            continue
        for s in steps[:first]:
            if s["kind"] != "req":
                issues.append(Issue("static", f"{where}, stage {si + 1}: only req: facts may come before the initial "
                                    f"schema, not '{step_text(s)}'", s["line"]))
        try:
            n = atoms_of_initial(steps[first], strands)
            if init is None:
                init = (n, steps[first])
            elif [canon(steps[first]["strands"])] != [canon(init[1]["strands"])]:
                issues.append(Issue("refinement", f"{where}, stage {si + 1}: the initial line differs from stage 1's "
                                    f"({sstr_text(init[1]['strands'])})", steps[first]["line"]))
        except Issue as e:
            issues.append(e)
            continue
        for k, s in enumerate(steps):                    # every copy and cleave followed by an SStr line
            if s["kind"] in ("copy", "cleave"):
                nxt = steps[k + 1] if k + 1 < len(steps) else None
                if not nxt or nxt["kind"] != "sstr":
                    issues.append(Issue("static", f"{where}, stage {si + 1}: '{step_text(s)}' is not followed by an "
                                        "schema saying what it achieves", s["line"],
                                        fix="add the line the strands should be in after it"))
        if steps[-1]["kind"] != "sstr":
            issues.append(Issue("static", f"{where}, stage {si + 1}: a stage ends with a schema (its result)",
                                steps[-1]["line"]))
        for s in steps:                                  # names
            for a, ln, bind in atoms_in(s):
                b, i, p = a
                if b not in strands:
                    issues.append(Issue("static", f"{aname(a)}: {b} is not a strand here ({', '.join(strands)})", ln))
                    continue
                if bind:
                    if i or p:
                        issues.append(Issue("static", f"{aname(a)}.bind: bind is a place on a whole strand", ln,
                                            fix=f"{b}.bind"))
                    continue
                if n[b] == 1 and i is not None:
                    issues.append(Issue("static", f"{aname(a)}: {b} is not divided in the initial line, so it has no "
                                        "index", ln, fix=aname((b, None, p))))
                elif n[b] > 1 and i is None:
                    issues.append(Issue("static", f"{aname(a)}: {b} is divided ({' + '.join(f'{b}_{j + 1}' for j in range(n[b]))}), "
                                        "so name one of its subunits", ln))
                elif n[b] > 1 and i > n[b]:
                    issues.append(Issue("static", f"{aname(a)}: {b} has only {n[b]} subunits", ln))
            if s["kind"] in ("sem", "req") and s["fact"]["kind"] == "on" and s["fact"]["S"] not in strands:
                issues.append(Issue("static", f"on {s['fact']['S']}: not a strand here", s["line"]))
    return issues


def atoms_in(s):
    """(atom, line, is-bind) for every name a step uses."""
    out = []

    def pl(p):
        out.append((p["atom"], p["line"], p["w"] == "bind"))
    k = s["kind"]
    if k == "sstr":
        out += [(a, s["line"], False) for st in s["strands"] for a in st]
    elif k in ("sem", "req"):
        f = s["fact"]
        if f["kind"] == "at":
            pl(f["p"])
        elif f["kind"] == "eq":
            pl(f["p"])
            pl(f["q"])
    elif k == "move" or (k == "copy" and s["p"]):
        pl(s["p"])
    return out


def canon(strands, order=None, ren=None):
    """A line in a form that can be compared across definitions: strand names renamed by `ren`, the first two
    strands put in `order`."""
    ren = ren or {}
    out = [tuple((ren.get(b, b), i, p) for b, i, p in st) for st in strands]
    return tuple(out)


# ---------------------------------------------------------------- symbolic execution
class Sym:
    def __init__(self, init, strands):
        self.names = strands                      # strand name -> slot 0 (first) / 1 (second)
        self.slot = {S: k for k, S in enumerate(strands)}
        self.S = {k: [tuple(a) for a in init["strands"][k]] for k in (0, 1)}
        self.L = []
        self.pos = {X: {0: "bind", 1: "bind"} for X in PTRS}
        self.side = {X: 0 for X in PTRS}
        self.bind = {0: None, 1: None}            # a binding site tied to an atom edge by a req:
        self.kids = {}
        self.ended = False
        self.derived = []                         # length conditions the plan's copies need

    def line(self):
        return [list(self.S[0]), list(self.S[1])] + [list(x) for x in self.L]

    def find(self, a, ln, what):
        hits = [(k, j) for k in (0, 1) for j, t in enumerate(self.S[k]) if t == tuple(a)]
        if len(hits) == 1:
            return hits[0]
        here = ", ".join(aname(t) for k in (0, 1) for t in self.S[k])
        if not hits:
            gone = any(tuple(a) == t for x in self.L for t in x)
            raise Issue("dynamic", f"{what}: {aname(a)} is not in {self.names[0]} or {self.names[1]} now"
                        + (" (it has been released)" if gone else ""), ln, fix=f"name a subunit that is there: {here}")
        raise Issue("dynamic", f"{what}: {aname(a)} is in {self.names[0]} and {self.names[1]} more than once, so this "
                    "place is ambiguous", ln)

    def place(self, p, what):
        b, i, path = p["atom"]
        if p["w"] == "bind":
            return self.slot[b], "bind"
        k, j = self.find(p["atom"], p["line"], what)
        return k, (j if p["w"] == "start" else j + 1)

    def resolve(self, k, v, who, ln):
        """An edge index for a position, or raise."""
        if v == "bind":
            if self.bind[k] is None:
                raise Issue("dynamic", f"{who} is at {self.names[k]}.bind, which is not known to be a subunit edge", ln,
                            fix=f"add {{req: {self.names[k]}.bind = ...}} before it (e.g. {self.names[k]}.start): "
                                "ZymeCode's binding must then give it")
            return self.bind[k]
        if v is None:
            raise Issue("dynamic", f"{who} has no known position here"
                        + (" (F is unknown after a copy: the copy loop uses it)" if who.startswith("F") else ""), ln,
                        fix=f"place {who.split()[0]} again")
        return v

    def remap(self, k, f):
        for X in PTRS:
            v = self.pos[X][k]
            if isinstance(v, int):
                self.pos[X][k] = f(v)
        if isinstance(self.bind[k], int):
            self.bind[k] = f(self.bind[k])


def run_stage(sg, strands, where):
    """Symbolic execution of one stage. Returns (lines established, issues, state)."""
    steps = sg["steps"]
    first = next(k for k, s in enumerate(steps) if s["kind"] == "sstr")
    st = Sym(steps[first], strands)
    st.trace = []
    st.pending = None
    issues, lines = [], []
    if not any(s["kind"] not in ("sstr", "sem", "req") for s in steps):   # a specification or design stage
        return [[list(map(tuple, x)) for x in s["strands"]] for s in steps if s["kind"] == "sstr"], [], st
    pending = None                                       # a copy waiting for its SStr line
    k = 0
    for s in steps[:first]:
        try:
            req(st, s, issues)
        except Issue as e:
            issues.append(e)
    lines.append(st.line())
    for k, s in enumerate(steps[first + 1:], first + 1):
        try:
            if st.ended and s["kind"] not in ("sstr", "sem", "req"):
                raise Issue("dynamic", f"'{step_text(s)}': the reaction has already ended (a cleave emptied a strand)",
                            s["line"])
            if s["kind"] == "sstr":
                want = [list(map(tuple, x)) for x in s["strands"]]
                if pending:
                    copy_finish(st, pending, want, s)
                    pending = None
                elif want != st.line():
                    raise Issue("dynamic", f"this schema does not hold: {sstr_text(want)}; the strands are "
                                f"{sstr_text(st.line())}", s["line"], fix=f"write {sstr_text(st.line())}")
                lines.append(st.line())
            elif s["kind"] == "sem":
                sem(st, s)
            elif s["kind"] == "req":
                req(st, s, issues)
            elif s["kind"] == "move":
                kk, v = st.place(s["p"], f"{s['X']} -> {place_text(s['p'])}")
                st.trace.append((k, kk, st.side["F"]))
                st.side[s["X"]] = kk
                st.pos[s["X"]][kk] = v
            elif s["kind"] == "jump":
                Y = s["Y"]
                v = st.pos[Y][st.side[Y]]
                if v is None:
                    raise Issue("dynamic", f"{s['X']} -> {Y}: {Y} has no known position", s["line"],
                                fix=f"place {Y} first")
                st.side[s["X"]] = st.side[Y]
                st.pos[s["X"]][st.side[Y]] = v
            elif s["kind"] == "toggle":
                st.side[s["X"]] ^= 1
            elif s["kind"] == "copy":
                pending = copy_start(st, s)
            elif s["kind"] == "cleave":
                cleave(st, s, issues)
        except Issue as e:
            issues.append(e)
            st.pending = None
            return lines, issues, st
    st.pending = pending
    return lines, issues, st


def sem(st, s):
    f = s["fact"]
    ok = True
    if f["kind"] == "at":
        k, v = st.place(f["p"], "sem")
        pv = st.pos[f["X"]][st.side[f["X"]]]
        same = st.side[f["X"]] == k and (pv == v or (pv == "bind" and st.bind[k] == v) or (v == "bind" and
                                                                                            st.bind[k] == pv))
        ok = same
        S = st.names[st.side[f["X"]]]
        now = f"is on {S} at " + (f"{S}.bind" if pv == "bind" else "an unknown place" if pv is None else
                                   edge_name(st, st.side[f["X"]], pv))
    elif f["kind"] == "on":
        ok = st.side[f["X"]] == st.slot[f["S"]]
        now = f"on {st.names[st.side[f['X']]]}"
    else:
        a, b = st.place(f["p"], "sem"), st.place(f["q"], "sem")
        ok = a == b
        now = "they differ"
    if not ok:
        raise Issue("dynamic", f"{{sem: {fact_text(f)}}} does not hold: {f.get('X', '')} {now}".replace("  ", " "),
                    s["line"])


def edge_name(st, k, v):
    S = st.S[k]
    if v < len(S):
        return f"{aname(S[v])}.start"
    return f"{aname(S[v - 1])}.end" if S else f"{st.names[k]}.start"


def req(st, s, issues):
    f = s["fact"]
    if f["kind"] == "eq":
        a = st.place(f["p"], "req")
        b = st.place(f["q"], "req")
        if a[0] != b[0]:
            issues.append(Issue("dynamic", f"{{req: {fact_text(f)}}}: the two places are on different strands", s["line"]))
            return
        if a[1] == "bind" and b[1] != "bind":
            a, b = b, a
        if b[1] == "bind" and a[1] != "bind":
            if st.bind[b[0]] is not None and st.bind[b[0]] != a[1]:
                issues.append(Issue("dynamic", f"{{req: {fact_text(f)}}} contradicts an earlier req:", s["line"]))
            st.bind[b[0]] = a[1]
        elif a != b:
            issues.append(Issue("dynamic", f"{{req: {fact_text(f)}}} cannot hold: they are different subunit edges",
                                s["line"]))
    else:
        try:
            sem(st, s)
        except Issue as e:
            issues.append(Issue("dynamic", "req: " + e.msg, s["line"]))


def copy_start(st, s):
    rs, ws = st.side["R"], st.side["W"]
    r = st.resolve(rs, st.pos["R"][rs], "R (where the copy reads from)", s["line"])
    w = st.resolve(ws, st.pos["W"][ws], "W (where the copy writes)", s["line"])
    if s["p"]:
        k, b = st.place(s["p"], "copy to")
        if k != rs:
            raise Issue("dynamic", f"copy to {place_text(s['p'])}: that is on {st.names[k]}, but R is on "
                        f"{st.names[rs]}", s["line"], fix=f"toggle R, or stop at a place on {st.names[rs]}")
        b = st.resolve(k, b, "the stop", s["line"])
        if b < r:
            raise Issue("dynamic", f"copy to {place_text(s['p'])}: the stop is behind R", s["line"])
    else:
        b = len(st.S[rs])
    inplace = ws == rs and w == r            # ZPA Step 9: an in-place copy (W at R) writes each subunit over itself
    if ws == rs and r < w < b:
        raise Issue("dynamic", "the copy would read where it is writing (W is inside the part being copied, after R); "
                    "symbolic execution cannot follow this without subunit lengths", s["line"],
                    fix="an in-place copy (W exactly at R) is allowed: it makes identity copies, S -> S^1")
    C = st.S[rs][r:b]
    if not C:
        raise Issue("dynamic", "the copy copies nothing (R is already at the stop)", s["line"])
    ev = {}
    Cn = []
    for t in C:
        if t not in ev:
            st.kids[t] = st.kids.get(t, 0) + 1
            ev[t] = st.kids[t]
        Cn.append((t[0], t[1], t[2] + (ev[t],)))
    return dict(rs=rs, ws=ws, r=r, w=w, b=b, C=C, Cn=Cn, line=s["line"], inplace=inplace)


def copy_options(st, c):
    """The lines a copy can make: [(atoms written over, line)]. It writes over what is there, never inserts."""
    ws, w, Cn = c["ws"], c["w"], c["Cn"]
    T = st.S[ws][w:]
    opts = []
    if c.get("inplace"):                     # it overwrites exactly what it reads: one outcome
        line = [list(st.S[0]), list(st.S[1])] + [list(x) for x in st.L]
        line[ws] = st.S[ws][:w] + Cn + T[len(Cn):]
        return [(len(Cn), line)]
    for j in range(len(T) + 1):
        if j == 0 and T:
            continue
        line = [list(st.S[0]), list(st.S[1])] + [list(x) for x in st.L]
        line[ws] = st.S[ws][:w] + Cn + T[j:]
        opts.append((j, line))
    return opts


def copy_finish(st, c, want, s):
    """The SStr line after a copy says how much the copy wrote over; check it is one the copy can make."""
    ws, w, Cn, C = c["ws"], c["w"], c["Cn"], c["C"]
    T = st.S[ws][w:]
    opts = copy_options(st, c)
    hit = [(j, ln) for j, ln in opts if ln == want]
    if not hit:
        raise Issue("dynamic", f"this schema is not what the copy makes: {sstr_text(want)}", s["line"],
                    fix="the copy of " + " + ".join(aname(t) for t in C) + " can give " +
                        " or ".join(sstr_text(ln) for _, ln in opts))
    j, line = hit[0]
    cname = " + ".join(aname(t) for t in C)
    if 0 < j < len(T):
        st.derived.append(f"|{cname}| = |{' + '.join(aname(t) for t in T[:j])}|  (line {c['line']})")
    elif T and j == len(T):
        st.derived.append(f"|{cname}| ≥ |{' + '.join(aname(t) for t in T)}|  (line {c['line']})")
    st.S[ws] = line[ws]
    old_end = w + j

    def f(v):
        if v <= w:
            return v
        if v >= old_end and (j < len(T) or v > old_end):
            return v - j + len(Cn)
        return None
    st.remap(ws, f)
    rs = c["rs"]
    st.pos["R"][rs] = f(c["b"]) if rs == ws else c["b"]
    st.pos["W"][ws] = w + len(Cn)
    st.pos["F"] = {0: None, 1: None}


def cleave(st, s, issues):
    fs = st.side["F"]
    f = st.resolve(fs, st.pos["F"][fs], "F", s["line"])
    if f >= len(st.S[fs]):
        issues.append(Issue("dynamic", f"cleave: F is at the end of {st.names[fs]}, so nothing is released", s["line"],
                            fix="place F at the start of what should be released"))
        return
    st.L.append(st.S[fs][f:])
    st.S[fs] = st.S[fs][:f]
    st.remap(fs, lambda v: min(v, f))
    if not st.S[fs]:
        st.ended = True                                  # smol ends a reaction when a cleave empties a strand


# ---------------------------------------------------------------- implementability and lowering
def magic(sg, strands):
    """Steps of a final stage that Stringmol cannot do directly, each with a lowering (None if there is none).
    The strand each place is on comes from the symbolic run (an atom can be on either strand, e.g. a copy)."""
    _, _, st = run_stage(sg, strands, "")
    at = {k: (kk, fs) for k, kk, fs in st.trace}
    out = []
    for k, s in enumerate(sg["steps"]):
        if s["kind"] == "move" and k in at:
            ps, fs = at[k]
            if s["X"] in ("R", "W"):
                low = ([dict(kind="toggle", X="F", line=s["line"])] if fs != ps else []) + \
                      [dict(kind="move", X="F", p=s["p"], line=s["line"]),
                       dict(kind="jump", X=s["X"], Y="F", line=s["line"])]
                out.append((k, f"{step_text(s)}: R and W move only to F (>); F is placed by a search ($)", low))
            elif fs != ps:
                out.append((k, f"{step_text(s)}: F's search looks only on its own strand ({strands[fs]}), and "
                            f"{place_text(s['p'])} is on {strands[ps]}", [dict(kind="toggle", X="F", line=s["line"]), s]))
        elif s["kind"] == "jump" and (s["Y"] != "F" or s["X"] == "F"):
            out.append((k, f"{step_text(s)}: only R and W can be moved to a pointer, and only to F", None))
    return out


def lowered(sg, strands):
    """Lower the magic steps one at a time (each lowering moves F, which can change what is magic later)."""
    cur = dict(sg)
    for _ in range(100):
        m = magic(cur, strands)
        if not m:
            return cur
        k, _, low = m[0]
        if low is None:
            return None
        cur = dict(cur, steps=cur["steps"][:k] + low + cur["steps"][k + 1:])
    return None


# ---------------------------------------------------------------- checking a whole plan
def spec_lines(name, defs, args=None):
    """The specification lines (first stage, first and last SStr lines) of a definition, as canonical lines with
    the definition's strands renamed to `args` and listed in the caller's order."""
    d = defs[name]
    strands = d["params"] or ["A", "B"]
    sg = d["chain"][0]
    if sg["kind"] == "use":
        sub = spec_lines(sg["name"], defs, sg["args"])
        ren = dict(zip(strands, args)) if args else {}
        return [[tuple((ren.get(b, b), i, p) for b, i, p in s) for s in ln] for ln in sub]
    ls = [s for s in sg["steps"] if s["kind"] == "sstr"]
    ren = dict(zip(strands, args)) if args else {}
    return [[tuple((ren.get(b, b), i, p) for b, i, p in s) for s in x["strands"]] for x in (ls[0], ls[-1])]


def order(line, strands, caller):
    """Put the first two strands of `line` (named by `strands` in that order) in the caller's order."""
    if not line:
        return line
    by = {}
    for st in line[:2]:
        by[st[0][0] if st else None] = st
    try:
        return [by[c] for c in caller] + list(line[2:])
    except KeyError:
        return line


def check_chain(chain, strands, defs, where):
    issues, out = [], dict(stages=[])
    spec = None
    prev = None
    for si, sg in enumerate(chain):
        if sg["kind"] == "use":
            if sg["name"] not in defs or defs[sg["name"]]["kind"] != "def":
                return issues, out
            ln = spec_lines(sg["name"], defs, sg["args"] or None)
            ln = [order([tuple(x) for x in l], sg["args"] or strands, strands) for l in ln]
            lines = [[list(x) for x in l] for l in ln]
            out["stages"].append(dict(use=sg["name"], lines=lines))
        else:
            lines, iss, st = run_stage(sg, strands, where)
            for e in iss:
                e.msg = f"{where}, stage {si + 1}: " + e.msg
            issues += iss
            out["stages"].append(dict(lines=lines, derived=st.derived, final=st.line(), ok=not iss))
            if any(e.kind == "dynamic" for e in iss):      # the stage stopped: its lines say nothing about refinement
                if spec is None:
                    spec = (lines[0], None)
                prev = None
                continue
        if spec is None:
            spec = (lines[0], lines[-1])
        else:
            if spec[1] is None:
                spec = (spec[0], lines[-1])
            if lines[0] != spec[0] or lines[-1] != spec[1]:
                issues.append(Issue("refinement", f"{where}, stage {si + 1} goes from {sstr_text(lines[0])} to "
                                    f"{sstr_text(lines[-1])}, but the specification (stage 1) is {sstr_text(spec[0])} to "
                                    f"{sstr_text(spec[1])}", sg["line"]))
            it = iter(lines)
            missing = [x for x in (prev or []) if not any(x == y for y in it)]
            if missing:
                issues.append(Issue("refinement", f"{where}, stage {si + 1} does not keep stage {si}'s line "
                                    f"{sstr_text(missing[0])} (in order)", sg["line"]))
        prev = lines
    last = chain[-1]
    if last["kind"] == "steps":
        # ZP Step 22 (Susan, item 4): a final stage of SStr lines only (a specification or design) that changes the
        # strands is not implementable: there are no actions for ZymeCode to carry out
        acts = [s for s in last["steps"] if s["kind"] not in ("sstr", "sem", "req")]
        ls = [s["strands"] for s in last["steps"] if s["kind"] == "sstr"]
        if not acts and any(l != ls[0] for l in ls):
            issues.append(Issue("implementation", f"{where}, final stage: it has no actions, only schemas (a "
                                "specification or design), so there is nothing for Stringmol to carry out",
                                last["line"], fix="refine it (⊑) to a stage of actions: pointer moves, toggles, "
                                                  "copies and cleaves"))
        for k, why, low in magic(last, strands):
            fix = ("lower it to: " + " ; ".join(step_text(x) for x in low)) if low else None
            issues.append(Issue("implementation", f"{where}, final stage: {why}", last["steps"][k]["line"], fix=fix))
    return issues, out


def check(text):
    """-> (issues, results).  Syntax errors stop the check; the other kinds are all reported."""
    try:
        defs = parse(text)
    except Issue as e:
        return [e], {}
    issues = static(defs)
    by = {d["name"]: d for d in defs}
    res = {}
    if any(e.kind == "static" for e in issues):
        return issues, res
    for d in defs:
        if d["kind"] == "def":
            iss, out = check_chain(d["chain"], d["params"] or ["A", "B"], by, d["name"])
            issues += iss
            res[d["name"]] = out
        else:
            for e in d["entries"]:
                if e["op"] == "⋗":
                    nm = f"{e['x']} ⋗ {e['y']}"
                    iss, out = check_chain(e["chain"], ["A", "B"], by, f"table {d['name']}: {nm}")
                    issues += iss
                    res[nm] = out
    return issues, res


def summary(issues):
    k = {}
    for e in issues:
        k[e.kind] = k.get(e.kind, 0) + 1
    return k


# ---------------------------------------------------------------- the web app's interface (ZP Step 16)
# The web editor (tango-qa/zymeplan-editor) runs this same file in the browser (Pyodide), through these functions,
# so the stand-alone interpreter and the web one cannot drift apart. They return JSON strings.
def add_lowered(text, only=None):
    """The text with a lowered last stage added to each definition (or only the one named `only`) whose final
    stage has magic moves. Returns (new text, names of the definitions changed)."""
    lines = text.split("\n")
    defs = parse(text)
    starts = sorted(d["line"] for d in defs)
    ins, done = {}, []
    for d in defs:
        if d["kind"] != "def" or d["chain"][-1]["kind"] != "steps" or (only and d["name"] != only):
            continue
        low = lowered(d["chain"][-1], d["params"] or ["A", "B"])
        if low and low["steps"] != d["chain"][-1]["steps"]:
            nxt = [s for s in starts if s > d["line"]]
            end = (nxt[0] - 1) if nxt else len(lines)
            while end > d["line"] and (not lines[end - 1].strip() or re.match(r"\s*(%--|--)", lines[end - 1])):
                end -= 1
            ins[end] = "⊑ " + "\n  ".join(step_text(s) for s in low["steps"])
            done.append(d["name"])
    out = []
    for k, ln in enumerate(lines, 1):
        out.append(ln)
        if k in ins:
            out.append(ins[k])
    return "\n".join(out), done


# ---------------------------------------------------------------- pretty printing (ZP Step 17)
# Layout only: the plan means the same before and after (checked for every editor plan by zp16_build_editor.py).
#   definition and table headers, and "end": column 0 (a table's entries at 2, their stages 2 further in)
#   ⊑: on a line by itself, at the definition's margin
#   assertions { ... }: one unit (2 spaces) in; actions (and a use stage): two units (4 spaces) in (ZP Step 19;
#   it was actions 2, assertions 4 at ZP Step 17)
#   comments: kept in their column where the code still fits; comment-only and blank lines are unchanged
IND_ACTION, IND_ASSERT = 4, 2


def _split_comment(raw):
    m = re.search(r"%--|--", raw)
    return (raw, "", None) if not m else (raw[:m.start()], raw[m.start():], m.start())


def format_plan(text, keep=None):
    """The plan laid out as above. Line `keep` (1-based; the editor's caret line) is left as it is. Returns
    (new text, new line number of each old line, 1-based)."""
    out, where, table = [], [], False

    def put(code, cm, col):
        if cm:
            code = code.rstrip()
            code = (code.ljust(col) if col is not None and len(code) < col - 1 else code + "  ") + cm if code else \
                " " * (col or 0) + cm
        out.append(code.rstrip())

    for k, raw in enumerate(text.split("\n"), 1):
        where.append(len(out) + 1)
        code, cm, col = _split_comment(raw)
        s = code.strip()
        if k == keep:
            out.append(raw)
            if s == "end" and table:
                table = False
            elif s.startswith("table"):
                table = True
            continue
        base = 2 if table else 0
        if not s:
            out.append(raw.rstrip())
        elif s == "end" and table:
            table = False
            put("end", cm, col)
        elif re.match(r"table\b", s):
            table = True
            put(s, cm, col)
        elif table and re.match(r"[A-Z][A-Z0-9]*\s*[⋗▶]", s):
            put("  " + s, cm, col)
        elif "≜" in s:
            put(s, cm, col)
        elif s.startswith("⊑"):
            rest = s[1:].strip()
            if rest:
                out.append(" " * base + "⊑")
                where[-1] += 1                           # the line's steps (what issues point at) move down one
                put(" " * (base + (IND_ASSERT if rest.startswith("{") else IND_ACTION)) + rest, cm, col)
            else:
                put(" " * base + "⊑", cm, col)
        else:
            put(" " * (base + (IND_ASSERT if s.startswith("{") else IND_ACTION)) + s, cm, col)
    return "\n".join(out), where


# ---------------------------------------------------------------- LaTeX (ZP Step 18)
# A plan as a LaTeX longtable (code | comment; it breaks across pages), laid out by format_plan. The style is in
# \providecommand macros at the top so it can be changed in the document. Needs amssymb (\sqsubseteq, \triangleq,
# \gtrdot), longtable and array. Checked by compiling every editor plan with pdflatex: zp18_latex_check.py.
LATEX_HEAD = r"""% ZymePlan plan, typeset by zymeplan_zp15.py (latex_plan). Needs \usepackage{amssymb,longtable,array}.
\providecommand{\zpcmwidth}{\zpcmw}             % comment column width (default: the room beside the code; they wrap)
\providecommand{\zpkw}[1]{\textsf{#1}}            % keywords: copy, to, toggle, cleave, skip, sem:, req:, table, on
\providecommand{\zpptr}[1]{\widehat{\mathtt{#1}}} % the pointers R, W, F
\providecommand{\zpatom}[1]{\mathit{#1}}          % atoms (strands and substrands)
\providecommand{\zpplace}[1]{\mathrm{#1}}         % start, end, bind
\providecommand{\zpname}[1]{\textit{#1}}          % definition names
\providecommand{\zpcm}[1]{{\small\itshape #1}}    % comments
\providecommand{\zpind}[1]{\hspace*{#1em}}        % indentation, in units (assertions 1, actions 2)
%-------------------
"""
_LX_SYM = {"≜": r"\triangleq ", "⊑": r"\sqsubseteq ", "⋗": r"\gtrdot ", "▶": r"\blacktriangleright ",
           "->": r"\rightarrow ", "⊥": r"\bot ", "@": r"\mathbin{@}", "+": "+", ",": ",", ";": r";\;",
           "=": "=", ".": ".", "(": "(", ")": ")", ":": ":", "{": r"\{\,", "}": r"\,\}"}
_LX_KW = {"toggle", "copy", "to", "cleave", "skip", "table", "end", "on", "sem", "req"}


def _latex_text(s):
    rep = {"\\": r"\textbackslash{}", "{": r"\{", "}": r"\}", "$": r"\$", "&": r"\&", "#": r"\#", "%": r"\%",
           "_": r"\_", "^": r"\^{}", "~": r"\~{}", "⊑": r"$\sqsubseteq$", "≜": r"$\triangleq$", "⋗": r"$\gtrdot$",
           "→": r"$\rightarrow$", "⊥": r"$\bot$", "≥": r"$\geq$", "≤": r"$\leq$", "≠": r"$\neq$",
           "×": r"$\times$", "–": "--", "—": "---", "…": r"\ldots{}", "|": r"\textbar{}", "<": r"\textless{}",
           ">": r"\textgreater{}", "⋗": r"$\gtrdot$", "▶": r"$\blacktriangleright$"}
    return "".join(rep.get(c, c) for c in s)


def _latex_code(code):
    toks = [(m.lastgroup, m.group()) for m in TOKRE.finditer(code)]
    out, i, word = [], 0, False
    while i < len(toks):
        k, v = toks[i]
        nxt = toks[i + 1][1] if i + 1 < len(toks) else ""
        prev = next((t for t in reversed(toks[:i]) if t[0] != "sp"), ("", ""))
        if k == "sp":
            i += 1
            continue
        isword = k in ("up", "low", "nat")
        if isword and word and toks[i - 1][0] == "sp":
            out.append(r"\ ")
        word = isword
        if k == "up":
            if v in PTRS and nxt not in ("_", "^", "."):
                out.append(r"\zpptr{%s}" % v)
                i += 1
                continue
            a = r"\zpatom{%s}" % v
            i += 1
            if i + 1 < len(toks) and toks[i][1] == "_" and toks[i + 1][0] == "nat":
                a += "_{%s}" % toks[i + 1][1]
                i += 2
            if i + 1 < len(toks) and toks[i][1] == "^":
                if toks[i + 1][1] == "{":
                    j = i + 2
                    while j < len(toks) and toks[j][1] != "}":
                        j += 1
                    a += "^{%s}" % "".join(t[1] for t in toks[i + 2:j])
                    i = j + 1
                else:
                    a += "^{%s}" % toks[i + 1][1]
                    i += 2
            out.append(a)
            continue
        if k == "low":
            if prev[1] == ".":
                out.append(r"\zpplace{%s}" % v)
            elif v in _LX_KW:
                out.append(r"\zpkw{%s%s}" % (v, ":" if nxt == ":" and v in ("sem", "req") else ""))
                if nxt == ":" and v in ("sem", "req"):
                    i += 1
            else:
                out.append(r"\zpname{%s}" % v)
        elif k == "nat":
            out.append(v)
        else:
            out.append(_LX_SYM.get(v, _latex_text(v)))
        i += 1
    return "".join(out)


_CM_TOK = re.compile(r"(?<![A-Za-z0-9])([A-Z][A-Z0-9]*(?:_\d+)?(?:\^(?:\d+|\{[\d,]+\}))?(?:\.(?:start|end|bind))?)"
                     r"(?![A-Za-z0-9_^])")


def _latex_comment(cm):
    """A comment as LaTeX (IDE Step 7): plain text, but strand names, subunits (Y_1, Y^1, Y_1^{1,1}), places
    (Y.end) and single-letter names are set as in the code, and the pointer letters R, W, F as pointers."""
    out, k = [], 0
    for m in _CM_TOK.finditer(cm):
        t = m.group(1)
        base = re.match(r"[A-Z][A-Z0-9]*", t).group()
        if len(base) > 1 and t == base:                 # a word in capitals, or a molecule name like P16
            continue
        out.append(_latex_text(cm[k:m.start()]))
        out.append("$%s$" % (r"\zpptr{%s}" % t if t in PTRS else _latex_code(t)))
        k = m.end()
    out.append(_latex_text(cm[k:]))
    return "".join(out)


def latex_plan(text):
    """The plan (laid out by format_plan) as LaTeX: a two-column longtable, code and comment."""
    rows, cells = [], []
    for raw in format_plan(text)[0].split("\n"):
        code, cm, _ = _split_comment(raw)
        cm = _latex_comment(re.sub(r"^(%--|--)\s?", "", cm)) if cm else ""
        if not code.strip():
            rows.append(r"\multicolumn{2}{@{}>{\raggedright\arraybackslash}p{\linewidth}@{}}{\zpcm{%s}}\\*" % cm
                        if cm else r"\multicolumn{2}{@{}l@{}}{}\\")      # a page may break at a blank line
            continue
        n = len(code) - len(code.lstrip(" "))
        ind = r"\zpind{%g}" % (n / 2) if n else ""          # 2 spaces = one unit = 1em
        cell = f"{ind}${_latex_code(code)}$"
        cells.append((len(code.rstrip()), cell))
        # rows end \\* (no page break after them) so a stage is never split; a page may break after a ⊑ line
        # IDE Step 7: a page may break just before a ⊑ line (not after it), so ⊑ stays with the stage it starts
        if code.strip() == "⊑" and rows and rows[-1].endswith(r"\\*"):
            rows[-1] = rows[-1][:-1]
        rows.append(f"{cell} & " + (r"\zpcm{%s}" % cm if cm else "") + r"\\*")
    while rows and rows[-1] == r"\multicolumn{2}{@{}l@{}}{}\\":
        rows.pop()
    if not cells and not rows:                           # an empty plan: no table (LaTeX has nothing to set)
        return LATEX_HEAD + "\\noindent\\zpcm{(an empty plan)}\\par\n"
    # the comment column gets the width left beside the widest code (LaTeX measures every distinct code cell within
    # 8 characters of the longest, up to 24 of them), but at least a quarter of the line
    top = max((n for n, _ in cells), default=0)
    widest = sorted({c for n, c in cells if n >= top - 8}, key=lambda c: -len(c))[:24]
    measure = ("\\ifdefined\\zpcodew\\else\\newlength{\\zpcodew}\\newlength{\\zpcmw}\\newlength{\\zptmpw}\\fi\n"
               "\\setlength{\\zpcodew}{0pt}%\n"
               + "".join("\\settowidth{\\zptmpw}{%s}\\ifdim\\zptmpw>\\zpcodew\\setlength{\\zpcodew}{\\zptmpw}\\fi%%\n" % c
                         for c in widest)
               + "\\setlength{\\zpcmw}{\\dimexpr\\linewidth-\\zpcodew-2em\\relax}%\n"
               "\\ifdim\\zpcmw<0.25\\linewidth\\setlength{\\zpcmw}{0.25\\linewidth}\\fi\n")
    return (LATEX_HEAD + measure + "\\begin{longtable}[l]{@{}l@{\\qquad}>{\\raggedright\\arraybackslash}p{\\zpcmwidth}@{}}\n"
            + "\n".join(rows) + "\n\\end{longtable}\n")


def web_latex(text):
    return latex_plan(text)


def web_format(text, keep=None):
    import json
    new, where = format_plan(text, keep)
    return json.dumps(dict(text=new, where=where))


def _issue_json(e):
    return dict(kind=e.kind, msg=e.msg, line=e.line, fix=e.fix)


def web_check(text):
    import json
    issues, res = check(text)
    chains = []
    for name, r in res.items():
        st = r.get("stages", [])
        chains.append(dict(name=name, stages=len(st),
                           derived=sorted({d.split("  (")[0] for s in st for d in s.get("derived", [])})))
    return json.dumps(dict(issues=[_issue_json(e) for e in issues], chains=chains, summary=summary(issues)))


def _line_json(line):
    return dict(tex=sstr_text(line), html=sstr_text(line, "html"))


def web_state(text, line):
    """The symbolic state just after the steps up to `line`, in the stage containing it: what the editor offers
    (places, pointers, the possible lines after a copy)."""
    import json
    try:
        defs = parse(text)
    except Issue as e:
        return json.dumps(dict(ok=False, error=_issue_json(e)))
    where = None
    for d in defs:
        chains = [(d["name"], d["params"] or ["A", "B"], d["chain"])] if d["kind"] == "def" else \
            [(f"{e['x']} ⋗ {e['y']}", ["A", "B"], e["chain"]) for e in d["entries"] if e["op"] == "⋗"]
        for name, strands, chain in chains:
            for si, sg in enumerate(chain):
                if sg["line"] <= line:
                    where = (d, name, strands, si, sg)
    if where is None:
        return json.dumps(dict(ok=False, error=dict(kind="none", msg="the cursor is not in a stage", line=line)))
    d, name, strands, si, sg = where
    base = dict(ok=True, definition=name, strands=strands, stage=si + 1, kind=sg["kind"])
    if sg["kind"] == "use":
        return json.dumps(dict(base, use=sg["name"]))
    steps = [s for s in sg["steps"] if s["line"] <= line]
    if not any(s["kind"] == "sstr" for s in steps):
        return json.dumps(dict(base, before_initial=True))
    try:
        _, iss, st = run_stage(dict(sg, steps=steps), strands, name)
    except Issue as e:
        return json.dumps(dict(base, issues=[_issue_json(e)]))
    init = next(s for s in sg["steps"] if s["kind"] == "sstr")
    out = dict(base, line=_line_json(st.line()), initial=_line_json(init["strands"]), ended=st.ended,
               derived=st.derived, issues=[_issue_json(e) for e in iss])
    ptr = {}
    for X in PTRS:
        k = st.side[X]
        v = st.pos[X][k]
        ptr[X] = dict(on=strands[k], at=(f"{strands[k]}.bind" if v == "bind" else None if v is None else
                                         edge_name(st, k, v)))
    out["pointers"] = ptr
    count = {}
    for k in (0, 1):
        for a in st.S[k]:
            count[a] = count.get(a, 0) + 1
    places = []
    for k in (0, 1):
        for a in st.S[k]:
            if count[a] == 1:
                for w in ("start", "end"):
                    places.append(dict(tex=f"{aname(a)}.{w}", html=f"{aname(a, 'html')}.{w}", on=strands[k]))
        places.append(dict(tex=f"{strands[k]}.bind", html=f"{strands[k]}.bind", on=strands[k]))
    out["places"] = places
    if st.pending:
        out["pending"] = [_line_json(ln) for _, ln in copy_options(st, st.pending)]
    return json.dumps(out)


def web_lower(text, name=None):
    import json
    try:
        new, done = add_lowered(text, name)
    except Issue as e:
        return json.dumps(dict(ok=False, error=_issue_json(e)))
    return json.dumps(dict(ok=True, text=new, changed=done))


if __name__ == "__main__":
    src = open(sys.argv[1], encoding="utf-8").read()
    if "--format" in sys.argv:
        print(format_plan(src)[0])
        sys.exit(0)
    if "--latex" in sys.argv:
        print(latex_plan(src), end="")
        sys.exit(0)
    issues, res = check(src)
    for e in issues:
        print(e.text())
    print(f"{len(res)} chains checked; problems: {summary(issues) or 'none'}")
    if "--lower" in sys.argv:
        defs = {d["name"]: d for d in parse(src)}
        for name, d in defs.items():
            if d["kind"] == "def" and d["chain"][-1]["kind"] == "steps":
                low = lowered(d["chain"][-1], d["params"] or ["A", "B"])
                if low and low["steps"] != d["chain"][-1]["steps"]:
                    print(f"{name}, final stage lowered:\n  " + "\n  ".join(step_text(s) for s in low["steps"]))
