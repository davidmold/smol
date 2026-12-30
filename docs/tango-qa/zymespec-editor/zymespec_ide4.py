#!/usr/bin/env python3
"""ZymeSpec with refinement chains (IDE Step 4; Susan Stepney, 30 Dec 2026; exploratory).

The Step 13 language (zymespec_steps.md) extended so that a definition is a chain of stages related by refinement
(⊑), as in ZymePlan, and so that a chain can end in a link to a ZymePlan definition or table. The language is
defined in zymespec_definition_ide4.md.

Checks, with the kind of each problem found:
  syntax      the grammar (line numbers given)
  static      S1-S4 of Step 13; S5 the reactants of a definition's reactions, and the arguments of the properties
              it uses, are its parameters (or quantified); S6 a plan link is the last stage of a chain, after at
              least one other stage, and covers the head's parameters
  refinement  bounded model checking: every stage can hold, and every stage implies the stage before it
              (a later stage resolves some of the non-determinism of the one before)
  link        the linked ZymePlan definition or table exists, and the reaction(s) its specification gives satisfy
              the stage before the link

The model.  A model gives every ordered pair of strings either "no binding" (X ▶ Y) or one outcome [X′, Y′] + L.
The names in a stage are its parameters; a reaction pattern's other names are bound by matching the pattern
against the outcome (as S&H 2021: A′ may equal A, and ⊥ marks a destroyed reactant). A property used in a
formula stands for its first stage (its specification), as a use does in ZymePlan. The checker enumerates
every way the parameters can be equal or distinct, and every outcome built from the parameters, up to 3 new
strings and up to 3 products (more if a pattern names more), so its answers are exact within that bound and are
reported with it. Stages it cannot evaluate (string structure ·, ⊏, |X|, multisets, quantifiers over sets)
are reported as not checked, never as checked.

Usage: zymespec_ide4.py FILE [--lib SPECFILE ...] [--plans PLANFILE ...] [--format] [--latex]
"""
import itertools, json, re, sys

try:
    import zymeplan_zp15 as zp          # for links: ZymePlan's own parser and specification lines
except ImportError:                      # pragma: no cover
    zp = None

VERSION = "zymespec_ide4 (IDE Step 4, 30 Dec 2026)"
NEW_STRINGS = 3                          # new strings in an outcome (besides the parameters)
MIN_PRODUCTS = 3                         # products in an outcome, at least (more if a pattern names more)
MAX_PRODUCTS = 5


class Issue(Exception):
    def __init__(self, kind, msg, line=None, fix=None):
        super().__init__(msg)
        self.kind, self.msg, self.line, self.fix = kind, msg, line, fix

    def text(self):
        s = f"line {self.line}: " if self.line else ""
        return f"{s}[{self.kind}] {self.msg}" + (f"\n      suggestion: {self.fix}" if self.fix else "")


class Unsup(Exception):
    """A stage the bounded checker cannot evaluate (not an error in the spec)."""


# ---------------------------------------------------------------- lexer
ASCII = {"=def": "≜", "[=": "⊑", "->": "→", ".>": "⋗", "|>": "▶", "==": "≡", "=>": "⇒", "!=": "≠", "<=": "≤",
         ">=": "≥", "_|_": "⊥", "∖": "\\"}
WORDS = {"not": "¬", "and": "∧", "or": "∨", "forall": "∀", "exists": "∃"}
KEYWORDS = {"where", "plan", "table", "in"}
TOKRE = re.compile(r"""(?P<sp>[ \t]+)|(?P<ascii>=def|\[=|->|\.>|\|>|==|=>|!=|<=|>=|_\|_|∖)
    |(?P<sym>[≜⊑→⋗▶¬∧∨⇒≡∀∃∈∉≠≤≥<>=()\[\]{},;:+\#\\⊥])|(?P<opq>[·⊏⊂⊆|Σ⟅⟆⊎ε_^∪∩])|(?P<nat>\d+)
    |(?P<up>[A-Z][A-Z0-9]*(?:′|')*)|(?P<low>[a-z][a-z0-9]*(?:-[a-z0-9]+)*)|(?P<bad>.)""", re.X)


def strip_comment(s):
    m = re.search(r"%--|--", s)
    return (s[:m.start()], s[m.start():]) if m else (s, "")


def lex_line(s, ln):
    out, i = [], 0
    while i < len(s):
        m = TOKRE.match(s, i)
        i = m.end()
        k, v = m.lastgroup, m.group()
        if k == "sp":
            continue
        if k == "bad":
            raise Issue("syntax", f"unexpected character {v!r}", ln)
        if k == "ascii":
            k, v = "sym", ASCII[v]
        elif k == "up":
            v = v.replace("'", "′")
            if v == "XOR":
                k = "sym"
        elif k == "low":
            if v in WORDS:
                k, v = "sym", WORDS[v]
            elif v in KEYWORDS:
                k = "kw"
        out.append((k, v, ln))
    return out


def items_of(text):
    """Split the text into items by the layout rule: an item starts on a line that is not indented and does not
    start with ⊑; indented lines, and lines starting with ⊑, continue it; a line ending in \\ continues too."""
    items, cur, cont = [], None, False
    for n, raw in enumerate(text.split("\n"), 1):
        code, _ = strip_comment(raw)
        if not code.strip():
            continue
        starts = not cont and not code[:1].isspace() and not code.lstrip().startswith(("⊑", "[="))
        c = code.rstrip()
        cont = c.endswith("\\")
        if cont:
            c = c[:-1]
        if starts or cur is None:
            cur = dict(line=n, lines=[(n, c)])
            items.append(cur)
        else:
            cur["lines"].append((n, c))
    return items


# ---------------------------------------------------------------- parser
class Parser:
    def __init__(self, toks, line):
        self.t, self.i, self.line0 = toks, 0, line

    def peek(self, k=0):
        j = self.i + k
        return self.t[j] if j < len(self.t) else ("eof", None, self.t[-1][2] if self.t else self.line0)

    def take(self, v=None, kind=None, what=None):
        k, val, ln = self.peek()
        if (v is not None and val != v) or (kind is not None and k != kind):
            raise Issue("syntax", f"expected {what or v or kind}, got {val if val is not None else 'the end'!r}", ln)
        self.i += 1
        return val

    def at(self, v):
        return self.peek()[1] == v

    def name(self, bot=False):
        k, v, ln = self.peek()
        if k == "up" or (bot and v == "⊥"):
            self.i += 1
            return v
        raise Issue("syntax", f"expected a name, got {v if v is not None else 'the end'!r}", ln)

    def names(self, bot=False):
        out = [self.name(bot)]
        while self.at(",") and (self.peek(1)[0] == "up" or (bot and self.peek(1)[1] == "⊥")):
            self.take(",")
            out.append(self.name(bot))
        return out

    def prop(self):
        ln = self.peek()[2]
        nm = self.take(kind="low", what="a property name")
        self.take("(")
        a = self.name()
        if self.peek()[1] in ("⋗", "▶"):
            op = self.take()
            reac = (op, [a, self.name()])
        else:
            ns = [a]
            while self.at(","):
                self.take(",")
                ns.append(self.name())
            reac = ("names", ns)
        extra = []
        if self.at(";"):
            self.take(";")
            extra = self.names()
        self.take(")")
        return ("prop", nm, reac, extra, ln)

    # formula: ≡ < ⇒, XOR < ∨ < ∧ < ¬, quantifier < atom (Step 13 precedence)
    def formula(self):
        f = self.imp()
        while self.at("≡"):
            self.take()
            f = ("≡", f, self.imp())
        return f

    def imp(self):
        f = self.disj()
        while self.peek()[1] in ("⇒", "XOR"):
            op = self.take()
            f = (op, f, self.disj())
        return f

    def disj(self):
        f = self.conj()
        while self.at("∨"):
            self.take()
            f = ("∨", f, self.conj())
        return f

    def conj(self):
        f = self.unary()
        while self.at("∧"):
            self.take()
            f = ("∧", f, self.unary())
        return f

    def unary(self):
        v = self.peek()[1]
        if v == "¬":
            self.take()
            return ("¬", self.unary())
        if v in ("∀", "∃"):
            self.take()
            vs = self.names()
            self.take("∈")
            st = self.name()
            if self.at(":"):
                self.take(":")
            return ("q", v, vs, st, self.formula())
        return self.atom()

    def atom(self):
        k, v, ln = self.peek()
        if v == "(":
            self.take("(")
            f = self.formula()
            self.take(")")
            return f
        if k == "low" and self.peek(1)[1] == "(":
            return self.prop()
        if k == "up":
            a = self.take()
            op = self.peek()[1]
            if op not in ("⋗", "▶"):
                raise Issue("syntax", f"expected ⋗ or ▶ after {a}, got {op if op is not None else 'the end'!r}", ln)
            self.take()
            b = self.name()
            out = None
            if self.at("→"):
                self.take()
                self.take("[")
                first = self.names(bot=True)
                self.take("]")
                prods, lv = list(first[2:]), None
                first = first[:2]
                if self.at("+"):
                    self.take("+")
                    if self.at("["):
                        self.take("[")
                        if not self.at("]"):
                            prods += self.names(bot=True)
                        self.take("]")
                    else:
                        lv = self.name()
                out = (first, prods, lv)
            return ("reaction", op, a, b, out, ln)
        raise Issue("syntax", f"unexpected {v if v is not None else 'end'!r} in a formula", ln)

    # ---- the where-predicate (the part the checker can evaluate; anything else is kept as text)
    def pred(self):
        f = self.pdisj()
        while self.at("⇒"):
            self.take()
            f = ("⇒", f, self.pdisj())
        return f

    def pdisj(self):
        f = self.pconj()
        while self.at("∨"):
            self.take()
            f = ("∨", f, self.pconj())
        return f

    def pconj(self):
        f = self.pun()
        while self.at("∧"):
            self.take()
            f = ("∧", f, self.pun())
        return f

    def pun(self):
        if self.at("¬"):
            self.take()
            return ("¬", self.pun())
        if self.at("("):
            self.take("(")
            f = self.pred()
            self.take(")")
            return f
        lhs = self.sexpr()
        op = self.peek()[1]
        if op not in ("=", "≠", "<", ">", "≤", "≥", "∈", "∉"):
            raise Issue("syntax", f"expected a comparison, got {op!r}", self.peek()[2])
        self.take()
        return ("rel", op, lhs, self.sexpr())

    def sexpr(self):
        k, v, ln = self.peek()
        if v in ("#",) or k == "nat":
            e = self.aterm()
            while self.at("+") and (self.peek(1)[1] == "#" or self.peek(1)[0] == "nat"):
                self.take("+")
                e = ("add", e, self.aterm())
            return e
        if v == "{":
            return self.setlit()
        if v == "⊥":
            self.take()
            return ("bot",)
        return self.lexpr()

    def aterm(self):
        if self.at("#"):
            self.take("#")
            n = self.name(bot=True)
            self.take("in", what="in")
            return ("count", n, self.lexpr())
        return ("nat", int(self.take(kind="nat")))

    def setlit(self):
        self.take("{")
        ns = [] if self.at("}") else self.names(bot=True)
        self.take("}")
        return ("set", ns)

    def lprimary(self):
        if self.at("["):
            self.take("[")
            ns = [] if self.at("]") else self.names(bot=True)
            self.take("]")
            return ("list", ns)
        return ("name", self.name())

    def lexpr(self):
        e = self.lprimary()
        while self.at("+") and (self.peek(1)[1] == "[" or self.peek(1)[0] == "up"):
            self.take("+")
            e = ("cat", e, self.lprimary())
        if self.at("\\"):
            self.take("\\")
            e = ("minus", e, self.setlit())
        return e


def parse_where(toks, ln):
    """-> (predicate tree or None, text). None means the checker cannot evaluate it (string structure etc.)."""
    txt = " ".join(t[1] for t in toks)
    if any(t[0] == "opq" for t in toks) or any(t[1] in ("∀", "∃") for t in toks):
        return None, txt
    p = Parser(toks, ln)
    try:
        w = p.pred()
        if p.peek()[0] != "eof":
            return None, txt
        return w, txt
    except Issue:
        return None, txt


def parse_stage(toks, ln):
    if not toks:
        raise Issue("syntax", "an empty stage", ln)
    ln = toks[0][2]
    if toks[0][1] == "plan":
        p = Parser(toks, ln)
        p.take("plan")
        table = False
        if p.at("table"):
            p.take("table")
            table = True
        nm = p.take(kind="low", what="a ZymePlan definition name")
        args, maps = [], []
        if p.at("("):
            p.take("(")
            if table:
                while True:
                    s = p.name()
                    p.take("=")
                    maps.append((s, p.name()))
                    if not p.at(","):
                        break
                    p.take(",")
            else:
                args = [p.name(), None]
                p.take(",")
                args[1] = p.name()
            p.take(")")
        if p.peek()[0] != "eof":
            raise Issue("syntax", f"unexpected {p.peek()[1]!r} after the plan link", p.peek()[2])
        return dict(kind="plan", name=nm, table=table, args=args, maps=maps, line=ln)
    wi = next((i for i, t in enumerate(toks) if t[1] == "where"), None)
    ftoks = toks if wi is None else toks[:wi]
    p = Parser(ftoks, ln)
    f = p.formula()
    if p.peek()[0] != "eof":
        raise Issue("syntax", f"unexpected {p.peek()[1]!r} after the formula", p.peek()[2])
    where = wtext = wtoks = None
    if wi is not None:
        wtoks = toks[wi + 1:]
        if not wtoks:
            raise Issue("syntax", "where without a predicate", toks[wi][2])
        where, wtext = parse_where(wtoks, toks[wi][2])
    return dict(kind="formula", f=f, where=where, wtext=wtext, wtoks=wtoks, line=ln)


def parse_item(it):
    toks = []
    for n, c in it["lines"]:
        toks += lex_line(c, n)
    if not toks:
        raise Issue("syntax", "an empty item", it["line"])
    text = " ".join(c.strip() for _, c in it["lines"])
    if toks[0][0] == "low" and any(t[1] == "≜" for t in toks):
        p = Parser(toks, it["line"])
        head = p.prop()
        p.take("≜")
        rest = toks[p.i:]
        stages, cur = [], []
        for t in rest:
            if t[1] == "⊑":
                stages.append(cur)
                cur = []
            else:
                cur.append(t)
        stages.append(cur)
        chain = [parse_stage(s, s[0][2] if s else it["line"]) for s in stages]
        return dict(kind="definition", name=head[1], head=head, chain=chain, line=it["line"], text=text,
                    end=it["lines"][-1][0])
    p = Parser(toks, it["line"])
    f = p.formula()
    if p.peek()[0] != "eof":
        raise Issue("syntax", f"unexpected {p.peek()[1]!r} after the formula", p.peek()[2])
    return dict(kind="formula", f=f, line=it["line"], text=text, end=it["lines"][-1][0])


def parse(text):
    """-> (items, syntax issues).  Each item is parsed on its own, so one bad item does not hide the others."""
    out, issues = [], []
    for it in items_of(text):
        try:
            out.append(parse_item(it))
        except Issue as e:
            issues.append(e)
    return out, issues


# ---------------------------------------------------------------- static checks
def walk(f):
    yield f
    if isinstance(f, tuple):
        if f[0] in ("∧", "∨", "⇒", "XOR", "≡"):
            yield from walk(f[1])
            yield from walk(f[2])
        elif f[0] == "¬":
            yield from walk(f[1])
        elif f[0] == "q":
            yield from walk(f[4])


def shape(prop):
    _, _, reac, extra, _ = prop
    return (reac[0] if reac[0] != "names" else len(reac[1]), len(extra))


def shape_text(s):
    r = {"⋗": "a ⋗ pair", "▶": "a ▶ pair"}.get(s[0], f"{s[0]} name{'s' if s[0] != 1 else ''}")
    return r + (f" and {s[1]} extra component{'s' if s[1] != 1 else ''}" if s[1] else "")


def head_params(head):
    out = []
    for n in head[2][1] + head[3]:
        if n not in out:
            out.append(n)
    return out


PARKED = {"carries", "same-outcome"}


def static(items, lib):
    defs = dict(lib)
    issues = []
    seen = {}
    for it in items:
        if it["kind"] == "definition":
            if it["name"] in seen:
                issues.append(Issue("static", f"{it['name']} is defined twice (first on line {seen[it['name']]})",
                                    it["line"]))
            seen[it["name"]] = it["line"]
            defs[it["name"]] = it
    for it in items:
        params = set(head_params(it["head"])) if it["kind"] == "definition" else None
        stages = it["chain"] if it["kind"] == "definition" else [dict(kind="formula", f=it["f"], where=None,
                                                                         wtext=None, line=it["line"])]
        for si, sg in enumerate(stages):
            where = f"{it['name']}, stage {si + 1}" if it["kind"] == "definition" else "formula"
            if sg["kind"] == "plan":
                if si == 0:
                    issues.append(Issue("static", f"{where}: a plan link cannot be the first stage: it refines a "
                                        "ZymeSpec stage", sg["line"]))
                if si != len(stages) - 1:
                    issues.append(Issue("static", f"{where}: a plan link must be the last stage of the chain",
                                        sg["line"]))
                h = it["head"]
                if h[3]:
                    issues.append(Issue("static", f"{where}: a linked chain's property has extra components "
                                        f"({', '.join(h[3])}); a plan gives reactions, not values for them",
                                        sg["line"]))
                if not sg["table"]:
                    if h[2][0] == "▶" or (h[2][0] == "names" and len(h[2][1]) > 2):
                        issues.append(Issue("static", f"{where}: a link to a ZymePlan definition needs a head "
                                            "with one reaction: X ⋗ Y, or one or two names", sg["line"]))
                    for a in sg["args"]:
                        if a not in params:
                            issues.append(Issue("static", f"{where}: {a} in the link is not a parameter of "
                                                f"{it['name']}", sg["line"]))
                else:
                    got = {s for s, _ in sg["maps"]}
                    for s in got - params:
                        issues.append(Issue("static", f"{where}: {s} in the link is not a parameter of "
                                            f"{it['name']}", sg["line"]))
                    if sg["maps"] and params - got:
                        issues.append(Issue("static", f"{where}: the link does not say which strand "
                                            f"{', '.join(sorted(params - got))} is", sg["line"]))
                continue
            bound = set(params or ())
            quant = set()
            for f in walk(sg["f"]):
                if f[0] == "q":
                    quant |= set(f[2]) | {f[3]}
            for f in walk(sg["f"]):
                if f[0] == "reaction":
                    _, op, a, b, out, ln = f
                    if params is not None:
                        for x in (a, b):
                            if x not in params and x not in quant:
                                issues.append(Issue("static", f"{where}: S5 {x} in {a} {op} {b} is not a parameter "
                                                    f"of {it['name']}", ln,
                                                    fix=f"add {x} to the head, or quantify it"))
                    else:
                        bound |= {a, b}
                    if op == "▶" and out:
                        issues.append(Issue("static", f"{where}: S2 a ▶ reaction has no outcome", ln))
                    if out:
                        first, prods, lv = out
                        if "⊥" in prods:
                            issues.append(Issue("static", f"{where}: S1 ⊥ as a product (only the first two names "
                                                "can be ⊥)", ln))
                        bound |= set(first) | set(prods) | ({lv} if lv else set())
                elif f[0] == "prop":
                    _, nm, reac, extra, ln = f
                    if params is not None:
                        for x in reac[1] + extra:
                            if x not in params and x not in quant:
                                issues.append(Issue("static", f"{where}: S5 {x} in {nm}(…) is not a parameter of "
                                                    f"{it['name']}", ln))
                    if nm in PARKED:
                        continue
                    if nm not in defs:
                        issues.append(Issue("static", f"{where}: S3 {nm} is not defined", ln))
                    elif shape(f) != shape(defs[nm]["head"]):
                        issues.append(Issue("static", f"{where}: S3 {nm} is used with {shape_text(shape(f))}, but "
                                            f"defined with {shape_text(shape(defs[nm]['head']))}", ln))
            bound |= quant
            if sg.get("wtext"):
                w = sg["wtext"]
                inner = set(re.findall(r"[∃∀]\s*([A-Za-z][A-Za-z0-9′, ]*?)\s*(?:∈|·|:|⊏)", w))
                inner = {x.strip() for grp in inner for x in grp.split(",")}
                names = set(re.findall(r"(?<![A-Za-z0-9_])([A-Z][A-Z0-9]*′*)(?![A-Za-z0-9_])", w)) - {"XOR"}
                free = names - bound - inner
                if free:
                    issues.append(Issue("static", f"{where}: S4 not bound in the where-predicate: "
                                        f"{', '.join(sorted(free))}", sg["line"]))
    return issues, defs


# ---------------------------------------------------------------- compiling a stage to atoms over reactions
class Compiler:
    """Turns stages into boolean formulas over atoms. An atom is a fact about one ordered pair of parameters:
    no binding, binding, or matching reaction pattern(s) with where-conditions. Property uses are expanded (a use
    stands for the property's first stage)."""

    def __init__(self, defs):
        self.defs, self.atoms, self.uid = defs, [], 0

    def atom(self, a):
        self.atoms.append(a)
        return ("atom", len(self.atoms) - 1)

    def stage(self, sg, params):
        return self.scope(sg["f"], sg.get("where"), sg.get("wtext"), {p: p for p in params}, 0)

    def scope(self, f, where, wtext, sub, depth):
        if depth > 30:
            raise Unsup("properties nested too deeply (a recursive definition?)")
        self.uid += 1
        uid = self.uid
        leaves = []

        def term(n):
            if n == "⊥":
                return ("bot",)
            if n in sub:
                return ("p", sub[n])
            return ("v", f"{n}#{uid}")

        def conv(node, top):
            k = node[0]
            if k in ("∧",):
                return ("and", conv(node[1], top), conv(node[2], top))
            if k == "∨":
                return ("or", conv(node[1], False), conv(node[2], False))
            if k == "⇒":
                return ("imp", conv(node[1], False), conv(node[2], False))
            if k == "XOR":
                return ("xor", conv(node[1], False), conv(node[2], False))
            if k == "≡":
                return ("iff", conv(node[1], False), conv(node[2], False))
            if k == "¬":
                return ("not", conv(node[1], False))
            if k == "q":
                raise Unsup("a quantifier over a set (∀/∃ … ∈ S)")
            if k == "prop":
                _, nm, reac, extra, ln = node
                if nm in PARKED:
                    raise Unsup(f"the parked property {nm}")
                d = self.defs.get(nm)
                if d is None:
                    raise Unsup(f"{nm} is not defined")
                args = reac[1] + extra
                for a in args:
                    if a not in sub:
                        raise Unsup(f"{nm} is applied to {a}, which is not a parameter")
                hp = d["head"][2][1] + d["head"][3]
                s2 = {}
                for x, a in zip(hp, args):
                    s2[x] = sub[a]
                sg = d["chain"][0]
                if sg["kind"] != "formula":
                    raise Unsup(f"{nm}'s first stage is not a formula")
                return self.scope(sg["f"], sg.get("where"), sg.get("wtext"), s2, depth + 1)
            if k == "reaction":
                _, op, a, b, out, ln = node
                if a not in sub or b not in sub:
                    raise Unsup(f"the reaction {a} {op} {b} is not between parameters")
                pat = None
                if out:
                    first, prods, lv = out
                    pat = (term(first[0]), term(first[1]), tuple(term(x) for x in prods),
                           term(lv) if lv else None)
                leaves.append(dict(pair=(sub[a], sub[b]), op=op, pat=pat, top=top, conds=[]))
                return ("leaf", len(leaves) - 1)
            raise Unsup(f"cannot evaluate {k}")

        core = conv(f, True)
        pconds = []
        if wtext is not None:
            if where is None:
                raise Unsup(f"the where-predicate uses strand structure or a quantifier: {wtext}")
            w = rename_pred(where, term)

            def conjuncts(x):
                if x[0] == "∧":
                    return conjuncts(x[1]) + conjuncts(x[2])
                return [x]
            for c in conjuncts(w):
                vs = pred_vars(c)
                if not vs:
                    pconds.append(c)
                    continue
                owners = {i for i, lf in enumerate(leaves) if lf["pat"] and vs & pat_vars(lf["pat"])}
                if not owners or vs - set().union(*(pat_vars(leaves[i]["pat"]) for i in owners)):
                    raise Unsup("a where-condition names something no reaction pattern binds")
                first = min(owners)
                for i in owners:
                    if leaves[i]["pair"] != leaves[first]["pair"]:
                        raise Unsup("a where-condition ties two different reactions together")
                    if len(owners) > 1 and not leaves[i]["top"]:
                        raise Unsup("a where-condition ties two patterns that are not both conjuncts")
                leaves[first]["conds"].append(c)
                for i in owners:
                    if i != first:
                        leaves[i]["merge"] = first
        # patterns that share a variable belong together
        for i, lf in enumerate(leaves):
            for j in range(i):
                if lf["pat"] and leaves[j]["pat"] and pat_vars(lf["pat"]) & pat_vars(leaves[j]["pat"]):
                    if lf["pair"] != leaves[j]["pair"] or not (lf["top"] and leaves[j]["top"]):
                        raise Unsup("two reaction patterns share a name but are not conjuncts on one reaction")
                    lf["merge"] = leaves[j].get("merge", j)
        ids = {}
        for i, lf in enumerate(leaves):
            if "merge" in lf:
                continue
            group = [lf] + [x for x in leaves if x.get("merge") == i]
            if lf["op"] == "▶":
                ids[i] = self.atom(dict(kind="nobind", pair=lf["pair"]))
            elif not any(x["pat"] for x in group):
                ids[i] = self.atom(dict(kind="react", pair=lf["pair"]))
            else:
                pats = [x["pat"] for x in group if x["pat"]]
                conds = [c for x in group for c in x["conds"]]
                ids[i] = self.atom(dict(kind="pat", pair=lf["pair"], pats=pats, conds=conds))

        def place(node):
            if node[0] == "leaf":
                lf = leaves[node[1]]
                return ("T",) if "merge" in lf else ids[node[1]]
            if node[0] in ("and", "or", "imp", "xor", "iff"):
                return (node[0], place(node[1]), place(node[2]))
            if node[0] == "not":
                return ("not", place(node[1]))
            return node
        core = place(core)
        for c in pconds:
            core = ("and", core, self.atom(dict(kind="pc", cond=c)))
        return core


def rename_pred(w, term):
    k = w[0]
    if k in ("∧", "∨", "⇒"):
        return (k, rename_pred(w[1], term), rename_pred(w[2], term))
    if k == "¬":
        return ("¬", rename_pred(w[1], term))
    if k == "rel":
        return ("rel", w[1], rename_expr(w[2], term), rename_expr(w[3], term))
    raise Unsup(f"cannot evaluate {k}")


def rename_expr(e, term):
    k = e[0]
    if k == "name":
        return ("t", term(e[1]))
    if k == "bot":
        return ("t", ("bot",))
    if k in ("list", "set"):
        return (k, [term(n) for n in e[1]])
    if k == "cat":
        return ("cat", rename_expr(e[1], term), rename_expr(e[2], term))
    if k == "minus":
        return ("minus", rename_expr(e[1], term), rename_expr(e[2], term))
    if k == "count":
        return ("count", term(e[1]), rename_expr(e[2], term))
    if k == "nat":
        return e
    if k == "add":
        return ("add", rename_expr(e[1], term), rename_expr(e[2], term))
    raise Unsup(f"cannot evaluate {k}")


def pred_vars(w):
    out = set()

    def t(x):
        if x[0] == "v":
            out.add(x[1])

    def ex(e):
        k = e[0]
        if k == "t":
            t(e[1])
        elif k in ("list", "set"):
            for x in e[1]:
                t(x)
        elif k in ("cat", "minus", "add"):
            ex(e[1]); ex(e[2])
        elif k == "count":
            t(e[1]); ex(e[2])

    def pr(w):
        if w[0] in ("∧", "∨", "⇒"):
            pr(w[1]); pr(w[2])
        elif w[0] == "¬":
            pr(w[1])
        else:
            ex(w[2]); ex(w[3])
    pr(w)
    return out


def pat_vars(p):
    a, b, prods, lv = p
    return {x[1] for x in (a, b) + tuple(prods) + ((lv,) if lv else ()) if x[0] == "v"}


# ---------------------------------------------------------------- evaluation
NOBIND = "nobind"


def tval(t, env, pv):
    if t[0] == "bot":
        return None
    if t[0] == "p":
        return pv[t[1]]
    return env[t[1]]


def eval_expr(e, env, pv):
    k = e[0]
    if k == "t":
        return tval(e[1], env, pv)
    if k == "list":
        return tuple(sorted((tval(x, env, pv) for x in e[1]), key=_k))
    if k == "set":
        return frozenset(tval(x, env, pv) for x in e[1])
    if k == "cat":
        a, b = eval_expr(e[1], env, pv), eval_expr(e[2], env, pv)
        return tuple(sorted(_aslist(a) + _aslist(b), key=_k))
    if k == "minus":
        a, s = eval_expr(e[1], env, pv), eval_expr(e[2], env, pv)
        return tuple(x for x in _aslist(a) if x not in s)
    if k == "count":
        v = tval(e[1], env, pv)
        return sum(1 for x in _aslist(eval_expr(e[2], env, pv)) if x == v and x is not None)
    if k == "nat":
        return e[1]
    if k == "add":
        return eval_expr(e[1], env, pv) + eval_expr(e[2], env, pv)
    raise Unsup(k)


def _k(x):
    return -1 if x is None else x


def _aslist(v):
    if isinstance(v, tuple):
        return list(v)
    if isinstance(v, frozenset):
        return sorted(v, key=_k)
    return [v]


def eval_pred(w, env, pv):
    k = w[0]
    if k == "∧":
        return eval_pred(w[1], env, pv) and eval_pred(w[2], env, pv)
    if k == "∨":
        return eval_pred(w[1], env, pv) or eval_pred(w[2], env, pv)
    if k == "⇒":
        return (not eval_pred(w[1], env, pv)) or eval_pred(w[2], env, pv)
    if k == "¬":
        return not eval_pred(w[1], env, pv)
    op, a, b = w[1], eval_expr(w[2], env, pv), eval_expr(w[3], env, pv)
    if op in ("=", "≠"):
        if isinstance(a, frozenset):
            a = tuple(sorted(a, key=_k))
        if isinstance(b, frozenset):
            b = tuple(sorted(b, key=_k))
        eq = a == b
        return eq if op == "=" else not eq
    if op in ("∈", "∉"):
        inn = a in (b if isinstance(b, (tuple, frozenset)) else (b,))
        return inn if op == "∈" else not inn
    if not isinstance(a, int) or not isinstance(b, int):
        raise Unsup("a comparison of things that are not counts")
    return {"<": a < b, ">": a > b, "≤": a <= b, "≥": a >= b}[op]


def bind(t, v, env, pv):
    if t[0] == "bot":
        return v is None
    if t[0] == "p":
        return pv[t[1]] == v
    n = t[1]
    if n in env:
        return env[n] == v
    env[n] = v
    return True


def matches(pat, out, env, pv):
    """Generate the environments in which `pat` matches `out` (extending env)."""
    a, b, prods, lv = pat
    e0 = dict(env)
    if not bind(a, out[0], e0, pv) or not bind(b, out[1], e0, pv):
        return
    L = out[2]
    n = len(prods)
    if (lv is None and n != len(L)) or n > len(L):
        return
    seen = set()
    for perm in itertools.permutations(range(len(L)), n):
        key = tuple(L[i] for i in perm)
        if key in seen:
            continue
        seen.add(key)
        e = dict(e0)
        if all(bind(t, L[i], e, pv) for t, i in zip(prods, perm)):
            if lv is not None:
                rest = list(L)
                for i in sorted(perm, reverse=True):
                    del rest[i]
                if not bind(lv, tuple(rest), e, pv):
                    continue
            yield e


def eval_atom(a, out, pv):
    if a["kind"] == "nobind":
        return out == NOBIND
    if a["kind"] == "react":
        return out != NOBIND
    if out == NOBIND:
        return False

    def go(i, env):
        if i == len(a["pats"]):
            return all(eval_pred(c, env, pv) for c in a["conds"])
        return any(go(i + 1, e) for e in matches(a["pats"][i], out, env, pv))
    return go(0, {})


def eval_core(c, val):
    k = c[0]
    if k == "atom":
        return val[c[1]]
    if k == "T":
        return True
    if k == "F":
        return False
    if k == "not":
        return not eval_core(c[1], val)
    a = eval_core(c[1], val)
    if k == "and":
        return a and eval_core(c[2], val)
    if k == "or":
        return a or eval_core(c[2], val)
    if k == "imp":
        return (not a) or eval_core(c[2], val)
    b = eval_core(c[2], val)
    return (a != b) if k == "xor" else (a == b)


def partitions(names):
    """Every way the names can be equal or distinct: lists of class numbers (restricted growth)."""
    def rg(i, cur, m):
        if i == len(names):
            yield list(cur)
            return
        for c in range(m + 1):
            yield from rg(i + 1, cur + [c], max(m, c + 1))
    out = list(rg(0, [], 0))
    out.sort(key=lambda c: -len(set(c)))      # the all-distinct case first, so it gives the first counterexample
    return out


_OUTS = {}


def outcomes(ncls, nnew, nprod):
    """Every outcome over ncls parameter classes and nnew new strings, up to renaming the new strings (cached)."""
    k = (ncls, nnew, nprod)
    if k not in _OUTS:
        _OUTS[k] = tuple(_outcomes(ncls, nnew, nprod))
    return _OUTS[k]


def _outcomes(ncls, nnew, nprod):
    vals = list(range(ncls + nnew))
    news = list(range(ncls, ncls + nnew))
    perms = [dict(zip(news, p)) for p in itertools.permutations(news)]
    yield NOBIND
    for a in [None] + vals:
        for b in [None] + vals:
            for k in range(nprod + 1):
                for L in itertools.combinations_with_replacement(vals, k):
                    o = (a, b, L)
                    used = {x for x in (a, b) + L if x is not None and x >= ncls}
                    if used and used != set(range(ncls, ncls + len(used))):
                        continue            # new strings are used in order: N1 before N2
                    best = min((_relabel(o, p) for p in perms), key=_okey)
                    if _okey(best) == _okey(o):
                        yield o


def _relabel(o, p):
    f = lambda x: p.get(x, x) if x is not None else None
    return (f(o[0]), f(o[1]), tuple(sorted((f(x) for x in o[2]), key=_k)))


def _okey(o):
    return (_k(o[0]), _k(o[1]), tuple(_k(x) for x in o[2]))


class Space:
    """The models of a set of atoms: for every way the parameters can be equal or distinct, every outcome of every
    pair the atoms mention (or the outcomes a plan link fixes)."""

    def __init__(self, atoms, params, nprod, fixed=None, part=None, nnew=NEW_STRINGS, use=None):
        self.atoms, self.params, self.nprod, self.nnew = atoms, params, nprod, nnew
        self.fixed, self.part = fixed, part
        self.use = set(range(len(atoms))) if use is None else set(use)

    def worlds(self):
        parts = [self.part] if self.part is not None else list(partitions(self.params))
        for cls in parts:
            pv = dict(zip(self.params, cls))
            ncls = max(cls) + 1 if cls else 0
            pairs = {}
            consts = {}
            for i, a in enumerate(self.atoms):
                if i not in self.use:
                    continue
                if a["kind"] == "pc":
                    consts[i] = eval_pred(a["cond"], {}, pv)
                else:
                    pairs.setdefault((pv[a["pair"][0]], pv[a["pair"][1]]), []).append(i)
            vecs = {}
            for key, ats in pairs.items():
                vm = {}
                outs = self.fixed[key] if self.fixed and key in self.fixed else \
                    outcomes(ncls, self.nnew, self.nprod)
                for o in ([outs] if self.fixed and key in self.fixed else outs):
                    v = tuple(eval_atom(self.atoms[i], o, pv) for i in ats)
                    vm.setdefault(v, []).append(o)
                vecs[key] = (ats, vm)
            keys = list(vecs)
            yield cls, pv, ncls, consts, keys, vecs

    def combos(self, limit=500000):
        for cls, pv, ncls, consts, keys, vecs in self.worlds():
            lists = [list(vecs[k][1].items()) for k in keys]
            n = 1
            for l in lists:
                n *= len(l)
            if n > limit:
                raise Unsup(f"too many combinations of outcomes to check ({n})")
            for combo in itertools.product(*lists):
                val = dict(consts)
                for k, (v, outs) in zip(keys, combo):
                    for i, b in zip(vecs[k][0], v):
                        val[i] = b
                yield dict(cls=cls, ncls=ncls, keys=keys, outs=[os[0] for _, os in combo], val=val)


# ---------------------------------------------------------------- showing models
def class_names(params, cls):
    names = {}
    for p, c in zip(params, cls):
        names.setdefault(c, p)
    return names


def new_names(params, n):
    pool = [x for x in "CDEGHKMNQ" if x not in params]
    return pool[:n] if len(pool) >= n else [f"N{i + 1}" for i in range(n)]


def out_text(key, o, params, cls, ncls):
    cn = class_names(params, cls)
    nn = new_names(params, 8)
    nm = lambda v: "⊥" if v is None else cn.get(v, nn[v - ncls] if v - ncls < len(nn) else f"N{v - ncls + 1}")
    x, y = cn[key[0]], cn[key[1]]
    if o == NOBIND:
        return f"{x} ▶ {y}"
    return f"{x} ⋗ {y} → [{', '.join(nm(v) for v in (o[0], o[1]) + tuple(o[2]))}]"


def part_text(params, cls):
    groups = {}
    for p, c in zip(params, cls):
        groups.setdefault(c, []).append(p)
    eq = [" = ".join(g) for g in groups.values() if len(g) > 1]
    return ("when " + " and ".join(eq)) if eq else ""


def world_text(w, params, only=None):
    s = "; ".join(out_text(k, o, params, w["cls"], w["ncls"]) for k, o in zip(w["keys"], w["outs"])
                  if only is None or k in only)
    p = part_text(params, w["cls"])
    return (s + (f" ({p})" if p else "")) if s else (p or "any outcome")


# ---------------------------------------------------------------- checking chains
def core_atoms(*cores):
    out = set()

    def go(c):
        if c[0] == "atom":
            out.add(c[1])
        elif c[0] == "not":
            go(c[1])
        elif c[0] in ("and", "or", "imp", "xor", "iff"):
            go(c[1]); go(c[2])
    for c in cores:
        go(c)
    return out


def nprod_for(atoms):
    n = MIN_PRODUCTS
    for a in atoms:
        for p in a.get("pats", ()):
            n = max(n, len(p[2]) + (1 if p[3] else 0))
    return min(n, MAX_PRODUCTS)


def admitted(space, core, limit=6):
    """Per pair (in the all-distinct case), the outcomes some model of `core` gives it."""
    res = {}
    for cls, pv, ncls, consts, keys, vecs in space.worlds():
        if len(set(cls)) != len(cls):
            continue
        lists = [list(vecs[k][1].items()) for k in keys]
        ok = {k: set() for k in keys}
        n = 1
        for l in lists:
            n *= len(l)
        if n > 500000:
            raise Unsup("too many combinations")
        for combo in itertools.product(*lists):
            val = dict(consts)
            for k, (v, outs) in zip(keys, combo):
                for i, b in zip(vecs[k][0], v):
                    val[i] = b
            if eval_core(core, val):
                for k, (v, outs) in zip(keys, combo):
                    ok[k].add(v)
        for k in keys:
            outs = [o for v in ok[k] for o in vecs[k][1][v]]
            outs.sort(key=lambda o: (o != NOBIND, len(o[2]) if o != NOBIND else 0, str(o)))
            res[k] = dict(n=len(outs), show=[out_text(k, o, space.params, cls, ncls) for o in outs[:limit]],
                          pair=out_text(k, NOBIND, space.params, cls, ncls).replace(" ▶ ", " ⋗ "))
    return res


def plan_index(plans):
    """[(file, defs by name)] for the ZymePlan texts given, in order (the first match wins)."""
    out = []
    for p in plans or []:
        try:
            defs = zp.parse(p["text"])
        except Exception as e:             # a plan with a syntax error: kept, so a link to it can say so
            out.append((p["name"], None, str(e)))
            continue
        out.append((p["name"], {d["name"]: d for d in defs}, None))
    return out


def plan_spec(chain, strands, by):
    sg = chain[0]
    if sg["kind"] == "use":
        ln = zp.spec_lines(sg["name"], by, sg["args"] or None)
        return [zp.order([tuple(x) for x in l], sg["args"] or strands, strands) for l in ln]
    ls = [s for s in sg["steps"] if s["kind"] == "sstr"]
    return [ls[0]["strands"], ls[-1]["strands"]]


def strip(s):
    return tuple((b, i) for b, i, _ in s)


def link_reactions(sg, it, plans):
    """-> (file, fixed outcomes by (param, param), parameter classes, description lines) for a plan link."""
    if zp is None:
        raise Issue("link", "the ZymePlan interpreter (zymeplan_zp15.py) is not available", sg["line"])
    idx = plan_index(plans)
    want = "table" if sg["table"] else "def"
    hits = [(f, by, err) for f, by, err in idx if by and sg["name"] in by and by[sg["name"]]["kind"] == want]
    if not hits:
        bad = [f for f, by, err in idx if by is None]
        other = [f for f, by, err in idx if by and sg["name"] in by]
        why = (f"; it is a {'table' if want == 'def' else 'definition'} in {other[0]}" if other else "") + \
              (f" (and {len(bad)} plan file{'s' if len(bad) > 1 else ''} could not be read: {', '.join(bad[:3])})"
               if bad else "")
        raise Issue("link", f"no ZymePlan {'table' if sg['table'] else 'definition'} called {sg['name']} in the "
                    f"plans available ({len(idx)} file{'s' if len(idx) != 1 else ''}){why}", sg["line"])
    f, by, _ = hits[0]
    d = by[sg["name"]]
    # IDE Step 5: a name clash. Another file defines a different plan with the same name: the first is used. If the
    # two specifications differ, the link's result depends on which is used, so it is a warning (rename your own
    # plan); if only the later stages differ, the link's result is the same and it is a note. Identical copies are
    # neither.
    clash = []
    for g, b2, _ in hits[1:]:
        d2 = b2[sg["name"]]
        if _shape(d2) == _shape(d):
            continue
        try:
            samespec = _spec_shape(d, by) == _spec_shape(d2, b2)
        except Exception:
            samespec = False
        clash.append((g, samespec))
    params = head_params(it["head"])
    fresh = {}

    def val(s, strands_init, who):
        if not s:
            return None
        k = strip(s)
        for init, p in zip(strands_init, who):
            if k == strip(init):
                return ("p", p)
        return ("n", fresh.setdefault((k, id(strands_init)), len(fresh)))

    if not sg["table"]:
        strands = d["params"] or ["A", "B"]
        rs = it["head"][2][1]
        args = sg["args"] or (rs * 2 if len(rs) == 1 else rs[:2])
        init, fin = plan_spec(d["chain"], strands, by)
        a0 = [val(s, init, args) for s in fin]
        fixed = {(args[0], args[1]): (a0[0], a0[1], a0[2:])}
        same = {args[0]: args[0], args[1]: args[0] if args[1] == args[0] else args[1]}
        desc = [f"{sg['name']} in {f}: {zp.sstr_text(init, 'uni')} → {zp.sstr_text(fin, 'uni')}"]
    else:
        maps = dict(sg["maps"]) if sg["maps"] else {p: p for p in params}
        mol2p = {}
        for s, m in maps.items():
            mol2p.setdefault(m, s)
        fixed, desc = {}, []
        for e in d["entries"]:
            if e["x"] not in mol2p or e["y"] not in mol2p:
                continue
            x, y = mol2p[e["x"]], mol2p[e["y"]]
            if e["op"] == "▶":
                fixed[(x, y)] = NOBIND
                desc.append(f"{e['x']} ▶ {e['y']}")
                continue
            init, fin = plan_spec(e["chain"], ["A", "B"], by)
            a0 = [val(s, init, [x, y]) for s in fin]
            fixed[(x, y)] = (a0[0], a0[1], a0[2:])
            desc.append(f"{e['x']} ⋗ {e['y']}: {zp.sstr_text(init, 'uni')} → {zp.sstr_text(fin, 'uni')}")
        for s in params:
            if s not in maps:
                raise Issue("link", f"the table link does not say which strand {s} is", sg["line"])
            mol = [m for m in [e["x"] for e in d["entries"]] + [e["y"] for e in d["entries"]] if m == maps[s]]
            if not mol:
                raise Issue("link", f"{maps[s]} (for {s}) is not a strand of table {sg['name']} in {f}",
                            sg["line"])
        same = {s: mol2p[maps[s]] for s in params}
    if any(p not in same for p in params):
        missing = [p for p in params if p not in same]
        raise Issue("link", f"the link does not cover {', '.join(missing)}", sg["line"])
    reps = []
    for p in params:
        if same[p] not in reps:
            reps.append(same[p])
    cls = [reps.index(same[p]) for p in params]
    ncls = len(reps)
    pv = dict(zip(params, cls))
    conc = {}
    for (x, y), o in fixed.items():
        if o == NOBIND:
            conc[(pv[x], pv[y])] = NOBIND
            continue
        cv = lambda t: None if t is None else (pv[t[1]] if t[0] == "p" else ncls + t[1])
        conc[(pv[x], pv[y])] = (cv(o[0]), cv(o[1]), tuple(sorted((cv(t) for t in o[2]), key=_k)))
    return f, conc, cls, len(fresh), desc, clash


def _spec_shape(d, by):
    """A plan's specification (its initial and final schemas), or each table entry's, to compare two plans."""
    if d["kind"] == "table":
        return tuple((e["x"], e["op"], e["y"], None if e["op"] == "▶" else _shape(plan_spec(e["chain"], ["A", "B"], by)))
                     for e in d["entries"])
    return (tuple(d["params"] or []), _shape(plan_spec(d["chain"], d["params"] or ["A", "B"], by)))


def _shape(x):
    """A plan definition without its line numbers, to compare two definitions."""
    if isinstance(x, dict):
        return tuple(sorted((k, _shape(v)) for k, v in x.items() if k not in ("line", "lines")))
    if isinstance(x, (list, tuple)):
        return tuple(_shape(v) for v in x)
    return x


def check_chain(it, defs, plans):
    issues, res = [], dict(name=it["name"], stages=[], notes=[])
    params = head_params(it["head"])
    comp = Compiler(defs)
    cores = []
    for si, sg in enumerate(it["chain"]):
        if sg["kind"] == "plan":
            cores.append(("plan", None))
            continue
        try:
            cores.append(("ok", comp.stage(sg, params)))
        except Unsup as u:
            cores.append(("unsup", str(u)))
    atoms = comp.atoms
    nprod = nprod_for(atoms)
    res["bound"] = f"outcomes with up to {nprod} released strands and {NEW_STRINGS} new strands"
    for si, (sg, (st, core)) in enumerate(zip(it["chain"], cores)):
        where = f"{it['name']}, stage {si + 1}"
        r = dict(stage=si + 1, line=sg["line"], kind=sg["kind"])
        res["stages"].append(r)
        if st == "plan":
            r.update(plan=sg["name"], table=sg["table"])
            prev = cores[si - 1] if si else None
            try:
                f, conc, cls, nf, desc, clash = link_reactions(sg, it, plans)
            except Issue as e:
                issues.append(e)
                r["status"] = "bad"
                continue
            r.update(file=f, plan_lines=desc)
            what = "table" if sg["table"] else "plan"
            bad = [g for g, same in clash if not same]
            if bad:
                r["clash"] = bad
                issues.append(Issue("warning", f"name clash: {what} {sg['name']} is defined with a different "
                                    f"specification in {f} and in {', '.join(bad)}; the link uses the one in {f}",
                                    sg["line"], fix=f"rename your own {sg['name']} (and this link) so the name is "
                                    f"unique"))
            alts = [g for g, same in clash if same]
            if alts:
                r["also"] = alts
                r["also_note"] = (
                    f"{what.capitalize()} {sg['name']} is also defined in {', '.join(alts[:2])}"
                    f"{f' and {len(alts) - 2} more file' + ('s' if len(alts) > 3 else '') if len(alts) > 2 else ''}, with the same "
                    f"specification but different stages: the link's result is the same, and the one in {f} is opened.")
            if not prev or prev[0] != "ok":
                r["status"] = "unchecked"
                r["why"] = "the stage before the link cannot be checked" if prev else ""
                continue
            sp = Space(atoms, params, nprod, fixed=conc, part=cls, nnew=max(NEW_STRINGS, nf),
                       use=core_atoms(prev[1]))
            try:
                bad = next((w for w in sp.combos() if not eval_core(prev[1], w["val"])), None)
                good = any(eval_core(prev[1], w["val"]) for w in sp.combos())
            except Unsup as u:
                r["status"], r["why"] = "unchecked", str(u)
                continue
            shown = [out_text(k, o, params, cls, max(cls) + 1) for k, o in conc.items()]
            r["plan_gives"] = shown
            if bad is not None:
                others = [k for k in bad["keys"] if k not in conc]
                extra = f"; with {world_text(bad, params, set(others))}" if others else ""
                issues.append(Issue("link", f"{where}: the plan {sg['name']} (in {f}) gives {'; '.join(shown)}, which does "
                                    f"not satisfy stage {si}{extra}", sg["line"]))
                r["status"] = "bad"
                continue
            r["status"] = "ok"
            try:
                adm = admitted(Space(atoms, params, nprod, part=cls if len(set(cls)) == len(cls) else None,
                                     use=core_atoms(prev[1])), prev[1])
            except Unsup:
                adm = {}
            more = [f"{v['pair']}: {v['n']}" for k, v in adm.items() if k in conc and v["n"] > 1]
            r["exact"] = not more
            r["note"] = ("the plan's specification is exactly stage " + str(si)) if not more else \
                (f"stage {si} allows more than the plan gives (" + "; ".join(more) + " outcomes), so the plan also "
                 "resolves some non-determinism")
            continue
        if st == "unsup":
            r["status"], r["why"] = "unchecked", core
            res["notes"].append(f"stage {si + 1} not checked: {core}")
            continue
        space = Space(atoms, params, nprod, use=core_atoms(core))
        try:
            sat = next((w for w in space.combos() if eval_core(core, w["val"])), None)
        except Unsup as u:
            r["status"], r["why"] = "unchecked", str(u)
            continue
        if sat is None:
            issues.append(Issue("refinement", f"{where} can never hold (no outcome within the bound satisfies it)",
                                sg["line"], fix="check the counts and the names in its where-predicate"))
            r["status"] = "bad"
            continue
        r["status"] = "ok"
        try:
            r["admits"] = list(admitted(space, core).values())
        except Unsup:
            r["admits"] = []
        if si:
            pst, pcore = cores[si - 1]
            if pst != "ok":
                r["refines"] = "unchecked"
                continue
            space = Space(atoms, params, nprod, use=core_atoms(core, pcore))
            try:
                cex = next((w for w in space.combos() if eval_core(core, w["val"]) and
                            not eval_core(pcore, w["val"])), None)
                strict = any(eval_core(pcore, w["val"]) and not eval_core(core, w["val"]) for w in space.combos())
            except Unsup as u:
                r["refines"], r["why"] = "unchecked", str(u)
                continue
            if cex is not None:
                issues.append(Issue("refinement", f"{where} does not refine stage {si}: {world_text(cex, params)} "
                                    f"satisfies stage {si + 1} but not stage {si}", sg["line"]))
                r["refines"], r["status"] = "no", "bad"
            else:
                r["refines"] = "strictly" if strict else "equivalent"
                if not strict:
                    res["notes"].append(f"stage {si + 1} is equivalent to stage {si}: it resolves no "
                                        "non-determinism (within the bound)")
    return issues, res


def check_law(it, defs):
    """A formula item whose top connective is ≡ or ⇒ is a law: is it valid (within the bound)?"""
    f = it["f"]
    if f[0] not in ("≡", "⇒"):
        return None
    params = []
    for g in walk(f):
        if g[0] == "reaction":
            for x in (g[2], g[3]):
                if x not in params:
                    params.append(x)
        elif g[0] == "prop":
            for x in g[2][1] + g[3]:
                if x not in params:
                    params.append(x)
    comp = Compiler(defs)
    try:
        core = comp.stage(dict(f=f, where=None, wtext=None), params)
        space = Space(comp.atoms, params, nprod_for(comp.atoms))
        cex = next((w for w in space.combos() if not eval_core(core, w["val"])), None)
    except Unsup as u:
        return dict(line=it["line"], text=it["text"], status="unchecked", why=str(u))
    if cex is None:
        return dict(line=it["line"], text=it["text"], status="holds")
    return dict(line=it["line"], text=it["text"], status="fails", why=world_text(cex, params))


def check(text, lib=None, plans=None):
    """-> (issues, results). lib: ZymeSpec texts whose definitions this text may use; plans: ZymePlan texts
    (dicts name, text) that plan links may name."""
    items, issues = parse(text)
    libdefs = {}
    for t in lib or []:
        li, _ = parse(t)
        for x in li:
            if x["kind"] == "definition":
                libdefs[x["name"]] = x
    st, defs = static(items, libdefs)
    issues += st
    res = dict(chains=[], laws=[], items=len(items),
               definitions=sum(x["kind"] == "definition" for x in items))
    bad_lines = {e.line for e in st}
    for it in items:
        if it["kind"] == "definition":
            lines = set(range(it["line"], it["end"] + 1))
            if lines & bad_lines:
                res["chains"].append(dict(name=it["name"], stages=[], notes=["not checked: static problems"],
                                          line=it["line"]))
                continue
            iss, r = check_chain(it, defs, plans)
            r["line"] = it["line"]
            issues += iss
            res["chains"].append(r)
        else:
            if it["line"] in bad_lines:
                continue
            lw = check_law(it, defs)
            if lw:
                res["laws"].append(lw)
    issues.sort(key=lambda e: (e.line or 0))
    return issues, res


def summary(issues):
    k = {}
    for e in issues:
        k[e.kind] = k.get(e.kind, 0) + 1
    return k


# ---------------------------------------------------------------- layout
def _uni(code):
    """ASCII forms to their symbols, outside comments (whole tokens only)."""
    out, i = [], 0
    for m in TOKRE.finditer(code):
        k, v = m.lastgroup, m.group()
        if k == "ascii":
            v = ASCII[v] if v != "∖" else "\\"
        elif k == "low" and v in WORDS:
            v = WORDS[v]
        elif k == "up":
            v = v.replace("'", "′")
        out.append(v)
    return "".join(out)


def format_spec(text, keep=None):
    """Lay out a spec: an item's first line at the left, its other lines indented 2, where-lines 4, and ⊑ at the
    left on a line by itself, as in ZymePlan. ASCII forms become symbols. Line `keep` is left alone.
    -> (text, where each old line went)."""
    out, where = [], []
    in_item = False
    cont = False
    for n, raw in enumerate(text.split("\n"), 1):
        code, cm = strip_comment(raw)
        if n == keep:
            out.append(raw)
            where.append(len(out))
            s = code.strip()
            in_item = in_item or bool(s)
            cont = code.rstrip().endswith("\\")
            continue
        c = _uni(code).rstrip()
        s = c.strip()
        if not s:
            out.append(raw.rstrip())
            where.append(len(out))
            continue
        starts = not cont and not code[:1].isspace() and not s.startswith("⊑")
        cont = s.endswith("\\")
        cmt = ("   " + cm.strip()) if cm else ""
        if starts:
            in_item = True
            out.append(s + cmt)
        elif s.startswith("⊑"):
            rest = s[1:].strip()
            out.append("⊑" + ("" if rest else cmt))
            if rest:
                out.append(("    " if rest.startswith("where") else "  ") + rest + cmt)
        else:
            out.append(("    " if s.startswith("where") else "  ") + s + cmt)
        where.append(len(out))
    return "\n".join(out), where


# ---------------------------------------------------------------- LaTeX
TEXSYM = {"≜": r"\triangleq", "⊑": r"\sqsubseteq", "→": r"\rightarrow", "⋗": r"\gtrdot", "▶": r"\blacktriangleright",
          "¬": r"\neg ", "∧": r"\land", "∨": r"\lor", "⇒": r"\Rightarrow", "≡": r"\equiv", "∀": r"\forall ",
          "∃": r"\exists ", "∈": r"\in", "∉": r"\notin", "≠": r"\neq", "≤": r"\leq", "≥": r"\geq", "⊥": r"\bot",
          "#": r"\#", "\\": r"\setminus", "{": r"\{", "}": r"\}", "·": r"\cdot", "⊏": r"\sqsubset",
          "⊂": r"\subset", "⊆": r"\subseteq", "|": r"\mathopen{|}", "Σ": r"\Sigma", "⟅": r"\{\!|",
          "⟆": r"|\!\}", "⊎": r"\uplus", "ε": r"\varepsilon", "_": r"_", "^": r"^", "∪": r"\cup", "∩": r"\cap",
          "∖": r"\setminus", "♦": r"\diamondsuit", "<": "<", ">": ">", "=": "=", "(": "(", ")": ")", "[": "[", "]": "]", ",": ",\\,", ";": ";\\,",
          ":": ":", "+": "+"}


WHERE_TEX = r"\ \ \textbf{where}\ \ "


def _tex_code(code):
    out = []
    toks = lex_line(_uni(code), 0)
    sub = []  # brace depths at which a subscript/superscript group was opened (x_{...}), closed with a real brace
    depth = 0
    for i, (k, v, _) in enumerate(toks):
        if v in ("_", "^") and i + 1 < len(toks) and toks[i + 1][1] == "{":
            out.append(v + "{")
            sub.append(depth + 1)
            continue
        if v == "{" and i > 0 and toks[i - 1][1] in ("_", "^"):
            depth += 1
            continue
        if v == "{":
            depth += 1
        if v == "}":
            if sub and sub[-1] == depth:
                sub.pop()
                depth -= 1
                out.append("}")
                continue
            depth -= 1
        if k == "up":
            out.append(re.sub(r"^([A-Z]+)(\d*)(′*)$", lambda m: m.group(1) + (f"_{{{m.group(2)}}}" if m.group(2)
                                                                              else "") + "'" * len(m.group(3)), v))
        elif k == "low":
            out.append(r"\mathit{" + v.replace("-", r"\text{-}") + "}")
        elif k == "kw":
            out.append({"where": WHERE_TEX, "plan": r"\textbf{plan}\ ",
                        "table": r"\textbf{table}\ ", "in": r"\mathrel{\mathrm{in}}"}[v])
        elif k == "nat":
            out.append(v)
        elif v == "XOR":
            out.append(r"\mathbin{\mathrm{XOR}}")
        else:
            out.append(TEXSYM.get(v, v))
    return " ".join(out)


def _tex_comment(cm):
    t = cm.lstrip("%-").strip()
    t = t.replace("\\", r"\textbackslash{}")
    for a, b in (("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#"), ("{", r"\{"), ("}", r"\}"),
                 ("$", r"\$"), ("^", r"\^{}"), ("~", r"\~{}")):
        t = t.replace(a, b)
    # mathematical symbols and primes in prose: set in math mode
    t = re.sub(r'"([^"]*)"', r"``\1''", t)
    t = t.replace("′", "$'$").replace("…", r"\ldots{}")
    return "".join(f"${TEXSYM[ch]}$" if ch in TEXSYM and not ch.isascii() else ch for ch in t)


def _tex_breaks(tex):
    """Split a typeset formula before each ∧ at bracket depth 0 after the ≜, for lines too long for the page."""
    out, cur, depth, seen = [], [], 0, False
    for t in tex.split(" "):
        if t in ("(", "[", r"\{"):
            depth += 1
        elif t in (")", "]", r"\}"):
            depth -= 1
        if t == r"\triangleq":
            seen = True
        if t == r"\land" and depth == 0 and seen and cur:
            out.append(" ".join(cur))
            cur = []
        cur.append(t)
    out.append(" ".join(cur))
    return out


def latex_spec(text):
    """The spec as a LaTeX longtable (needs amssymb and longtable): a column for ≜ / ⊑, the formula, a comment."""
    lay, _ = format_spec(text)
    rows = []
    for raw in lay.split("\n"):
        code, cm = strip_comment(raw)
        c = code.strip()
        if not c and not cm:
            rows.append(r"\\[0.4ex]")
            continue
        prose = False
        try:
            tex = _tex_code(c) if c else ""
        except Issue:  # text the checker cannot lex: set it as wrapped prose across the full width
            tex, prose = _tex_comment(c), True
        # comments get their own full-width row, so long formulas and long comments never share a line
        if not cm:
            com = ""
        elif c:  # a trailing comment: indented under its own line, after a dash
            com = (r" & \begin{minipage}[t]{\dimexpr\linewidth-3em}\raggedright\textit{\small --- " + _tex_comment(cm)
                   + r"}\end{minipage} \\*")
        else:
            com = r"\multicolumn{2}{@{}p{\linewidth}@{}}{\raggedright\textit{\small " + _tex_comment(cm) + r"}} \\*"
        if prose:
            rows.append(r"\multicolumn{2}{@{}p{\linewidth}@{}}{\raggedright " + tex + r"} \\*")
        elif c == "⊑":
            rows.append(r"$\sqsubseteq$ & \\*")
        elif tex:
            # a where-clause goes on its own row, under the formula, so wide definitions fit the page
            head, wh, rest = tex.partition(WHERE_TEX)
            parts = _tex_breaks(head) if len(c.split(" where ")[0]) > 72 else [head]
            if code[:1].isspace():
                rows.append(f" & ${parts[0]}$ \\\\*" if parts[0].strip() else "")
            else:
                rows.append(f"\\multicolumn{{2}}{{@{{}}l@{{}}}}{{${parts[0]}$}} \\\\*")
            for q in parts[1:]:
                rows.append(f" & $\\quad {q}$ \\\\*")
            if wh:
                rows.append(f" & $\\quad\\textbf{{where}}\\ \\ {rest}$ \\\\*")
        if com:
            rows.append(com)
    body = "\n".join(rows)
    return ("% ZymeSpec (IDE Step 4 form) as a LaTeX longtable; needs \\usepackage{amssymb,longtable}\n"
            "%-------------------\n"
            "\\begin{longtable}{@{}l@{\\quad}l@{}}\n" + body + "\n\\end{longtable}\n")

# ---------------------------------------------------------------- the web app's interface
def _issue_json(e):
    return dict(kind=e.kind, msg=e.msg, line=e.line, fix=e.fix)


def web_check(text, ctx_json="{}"):
    ctx = json.loads(ctx_json or "{}")
    issues, res = check(text, ctx.get("lib"), ctx.get("plans"))
    return json.dumps(dict(issues=[_issue_json(e) for e in issues], results=res, summary=summary(issues)))


def web_format(text, keep=None):
    new, where = format_spec(text, keep)
    return json.dumps(dict(text=new, where=where))


def web_latex(text):
    return latex_spec(text)


def web_outline(text):
    """The definitions and their stages, with lines, for the editor's outline and the IDE."""
    items, _ = parse(text)
    out = []
    for it in items:
        if it["kind"] == "definition":
            out.append(dict(name=it["name"], line=it["line"], end=it["end"], head=it["text"].split("≜")[0].strip(),
                            stages=[dict(line=s["line"], kind=s["kind"], plan=s.get("name") if s["kind"] == "plan"
                                         else None, table=s.get("table")) for s in it["chain"]]))
    return json.dumps(out)


if __name__ == "__main__":
    args = sys.argv[1:]
    src = open(args[0], encoding="utf-8").read()
    if "--format" in args:
        print(format_spec(src)[0])
        sys.exit(0)
    if "--latex" in args:
        print(latex_spec(src), end="")
        sys.exit(0)
    lib, plans, mode = [], [], None
    for a in args[1:]:
        if a in ("--lib", "--plans"):
            mode = a
        elif mode == "--lib":
            lib.append(open(a, encoding="utf-8").read())
        elif mode == "--plans":
            plans.append(dict(name=a.split("/")[-1], text=open(a, encoding="utf-8").read()))
    issues, res = check(src, lib, plans)
    for e in issues:
        print(e.text())
    for c in res["chains"]:
        st = " ⊑ ".join(f"{s['stage']}:{s.get('status')}" + (f"/{s['refines']}" if s.get("refines") else "")
                        for s in c["stages"])
        print(f"  {c['name']}: {st}" + ("".join(f"\n      note: {n}" for n in c["notes"])))
    for lw in res["laws"]:
        print(f"  law line {lw['line']}: {lw['status']}" + (f" ({lw['why']})" if lw.get("why") else ""))
    print(f"{res['items']} items, {res['definitions']} definitions; problems: {summary(issues) or 'none'}")
