#!/usr/bin/env python3
"""ZymeSpec (provisional name) parser and static checks, Step 13 form (Susan Stepney, 26 Dec 2026; exploratory).
Grammar: zymespec_steps.md, Step 13. The where-predicate is kept as text (it is ?predicate over <rname>s?);
connectives and quantifiers in formulas are parsed (the expansion of ?predicate over <formula>s?).

Static checks:
  S1 an outcome's first list has at least two names; ⊥ appears only among its first two names;
  S2 a ▶ reaction has no outcome;
  S3 a property used in a formula is defined somewhere in the file (or is a parked name), with the same shape:
     the same reactant form (a ⋗ pair, a ▶ pair, or n names) and the same number of extra components;
  S4 every capitalised name in a where-predicate is bound: in the head, in the body's reaction patterns, by a
     quantifier in the body, or by a quantifier inside the predicate itself (∃C ∈ ..., ∀x ...).
Usage: zymespec.py FILE   (one item per line; '\\' continues a line; '--' starts a comment)
"""
import re, sys

TOK = re.compile(r"\s*(?:(≜|→|⋗|▶|¬|∧|∨|⇒|≡|∀|∃|∈|[()\[\],;:+])|(XOR|where)\b|([a-z][a-z0-9\-]*)|([A-Z][A-Z0-9]*′*)|(⊥))")


class ZErr(Exception):
    pass


def lex(s):
    out, i = [], 0
    while i < len(s):
        if s[i:].strip() == "":
            break
        m = TOK.match(s, i)
        if not m:
            raise ZErr(f"cannot read {s[i:i + 15]!r}")
        i = m.end()
        if m.group(2) == "where":
            out.append(("where", s[i:].strip()))      # the rest is the predicate, kept as text
            break
        for g, k in ((1, "sym"), (2, "sym"), (3, "pname"), (4, "rname"), (5, "rname")):
            if m.group(g):
                out.append((k, m.group(g)))
                break
    return out


class P:
    def __init__(self, toks):
        self.t, self.i = toks, 0

    def peek(self, k=0):
        j = self.i + k
        return self.t[j] if j < len(self.t) else ("eof", None)

    def take(self, v=None, kind=None):
        tok = self.peek()
        if (v is not None and tok[1] != v) or (kind is not None and tok[0] != kind):
            raise ZErr(f"expected {v or kind}, got {tok[1]!r}")
        self.i += 1
        return tok[1]

    def rnames(self):
        out = [self.take(kind="rname")]
        while self.peek()[1] == "," and self.peek(1)[0] == "rname":
            self.take(",")
            out.append(self.take(kind="rname"))
        return out

    def property(self):
        name = self.take(kind="pname")
        self.take("(")
        a = self.take(kind="rname")
        if self.peek()[1] in ("⋗", "▶"):
            op = self.take()
            reac = (op, [a, self.take(kind="rname")])
        else:
            names = [a]
            while self.peek()[1] == ",":
                self.take(",")
                names.append(self.take(kind="rname"))
            reac = ("names", names)
        extra = []
        if self.peek()[1] == ";":
            self.take(";")
            extra = self.rnames()
        self.take(")")
        return ("prop", name, reac, extra)

    # formula: ≡ < ⇒, XOR < ∨ < ∧ < ¬, quantifier < atom
    def formula(self):
        f = self.imp()
        while self.peek()[1] == "≡":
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
        while self.peek()[1] == "∨":
            self.take()
            f = ("∨", f, self.conj())
        return f

    def conj(self):
        f = self.unary()
        while self.peek()[1] == "∧":
            self.take()
            f = ("∧", f, self.unary())
        return f

    def unary(self):
        k, v = self.peek()
        if v == "¬":
            self.take()
            return ("¬", self.unary())
        if v in ("∀", "∃"):
            self.take()
            vs = self.rnames()
            self.take("∈")
            st = self.take(kind="rname")
            if self.peek()[1] == ":":
                self.take(":")
            return ("q", v, vs, st, self.formula())
        return self.atom()

    def atom(self):
        k, v = self.peek()
        if v == "(":
            self.take("(")
            f = self.formula()
            self.take(")")
            return f
        if k == "pname":
            return self.property()
        if k == "rname":
            a = self.take()
            op = self.take()
            if op not in ("⋗", "▶"):
                raise ZErr(f"expected ⋗ or ▶ after {a}, got {op!r}")
            b = self.take(kind="rname")
            out = None
            if self.peek()[1] == "→":
                self.take()
                self.take("[")
                first = self.rnames()
                self.take("]")
                prods = []
                if self.peek()[1] == "+":
                    self.take("+")
                    if self.peek()[1] == "[":
                        self.take("[")
                        prods = [] if self.peek()[1] == "]" else self.rnames()
                        self.take("]")
                    else:
                        prods = [("list", self.take(kind="rname"))]
                out = (first, prods)
            return ("reaction", op, a, b, out)
        raise ZErr(f"unexpected {v!r}")


def parse_item(line):
    toks = lex(line)
    p = P(toks)
    where = toks[-1][1] if toks and toks[-1][0] == "where" else None
    if where is not None:
        p.t = toks[:-1]
    if p.peek()[0] == "pname" and "≜" in [t[1] for t in p.t]:
        head = p.property()
        p.take("≜")
        body = p.formula()
        kind = "definition"
    else:
        head, body, kind = None, p.formula(), "formula"
    if p.peek()[0] != "eof":
        raise ZErr(f"unexpected {p.peek()[1]!r} after the item")
    return dict(kind=kind, head=head, body=body, where=where, text=line)


def walk(f):
    yield f
    if isinstance(f, tuple):
        if f[0] in ("∧", "∨", "⇒", "XOR", "≡"):
            yield from walk(f[1]); yield from walk(f[2])
        elif f[0] == "¬":
            yield from walk(f[1])
        elif f[0] == "q":
            yield from walk(f[4])


def shape(prop):
    _, _, reac, extra = prop
    return (reac[0] if reac[0] != "names" else len(reac[1]), len(extra))


def check(items, parked=()):
    defs = {it["head"][1]: shape(it["head"]) for it in items if it["kind"] == "definition"}
    errs = []
    for it in items:
        bound = set()
        if it["head"]:
            bound |= set(it["head"][2][1]) | set(it["head"][3])
        for f in walk(it["body"]):
            if f[0] == "reaction":
                _, op, a, b, out = f
                bound |= {a, b}
                if op == "▶" and out:
                    errs.append((it["text"], "S2 a ▶ reaction has an outcome"))
                if out:
                    first, prods = out
                    if len(first) < 2:
                        errs.append((it["text"], "S1 outcome's first list has fewer than 2 names"))
                    if "⊥" in first[2:] or "⊥" in [x if isinstance(x, str) else x[1] for x in prods]:
                        errs.append((it["text"], "S1 ⊥ as a product"))
                    bound |= set(first) | {x if isinstance(x, str) else x[1] for x in prods}
            elif f[0] == "q":
                bound |= set(f[2]) | {f[3]}
            elif f[0] == "prop":
                if f[1] in parked:
                    continue
                if f[1] not in defs:
                    errs.append((it["text"], f"S3 {f[1]} is not defined"))
                elif shape(f) != defs[f[1]]:
                    errs.append((it["text"], f"S3 {f[1]} used with shape {shape(f)}, defined {defs[f[1]]}"))
        if it["where"]:
            w = it["where"]
            inner = set(re.findall(r"[∃∀]\s*([A-Za-z][A-Za-z0-9′, ]*?)\s*(?:∈|·|:|⊏)", w))
            inner = {x.strip() for grp in inner for x in grp.split(",")}
            names = set(re.findall(r"(?<![A-Za-z0-9_])([A-Z][A-Z0-9]*′*)(?![A-Za-z0-9_])", w)) - {"XOR"}
            free = names - bound - inner
            if free:
                errs.append((it["text"], f"S4 unbound in where: {sorted(free)}"))
    return errs


def load(path):
    lines, buf = [], ""
    for ln in open(path, encoding="utf-8"):
        ln = re.sub(r"--.*", "", ln).rstrip()
        if ln.endswith("\\"):
            buf += ln[:-1] + " "
            continue
        buf += ln
        if buf.strip():
            lines.append(buf.strip())
        buf = ""
    return lines


if __name__ == "__main__":
    path = sys.argv[1]
    items, bad = [], []
    for ln in load(path):
        try:
            items.append(parse_item(ln))
        except ZErr as ex:
            bad.append((ln, f"parse: {ex}"))
    parked = {"carries", "same-outcome"}
    errs = bad + check(items, parked)
    nd = sum(it["kind"] == "definition" for it in items)
    print(f"{len(items)} items parsed ({nd} definitions, {len(items) - nd} formulas: examples and laws), "
          f"{len(bad)} parse errors, {len(errs) - len(bad)} static errors")
    for t, m in errs:
        print("  ", m, "|", t[:110])
