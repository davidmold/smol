#!/usr/bin/env python3
"""IDE Step 8 (Susan Stepney, 31 Dec 2026; exploratory). Syntax-directed editing for the ZymeSpec and ZymePlan
editors: the syntactic structure of the text at the cursor, and the operations that make sense there.

The editors stay text editors: the user can always just type. This module gives them, for a cursor or selection:
  * the nested syntactic items around it (for "zoom out" and "zoom in": select a larger or smaller item);
  * list operations at the end of an item of a list (add an item after it; delete it);
  * choices ("change ⋗ to ▶", "change repl2 to repl1", "change F to R", ...);
  * at the end of a ZymeSpec stage: a new blank stage, a copy of the stage, and refinements that the ZymeSpec
    checker has verified (expand a definition; remove a disjunct; #a > #b to #a = #b + 1; explicit outcomes).

It parses for structure only, independently of the checkers (which stay the reference for what is well formed),
so it also works on text that does not check yet. Offsets are character indexes into the editor's text.

Web interface (Pyodide): web_spans(lang, text), web_context(lang, text, start, end, ctx_json),
web_refinements(text, pos, ctx_json). Each returns JSON.
Usage: zyme_struct.py zs|zp FILE OFFSET      (prints the items around OFFSET and the operations there)
"""
import json, re, sys

# ---------------------------------------------------------------- tokens (with character offsets)
_ASCII = {"=def": "≜", "[=": "⊑", "->": "→", ".>": "⋗", "|>": "▶", "==": "≡", "=>": "⇒", "!=": "≠", "<=": "≤",
          ">=": "≥", "_|_": "⊥"}
_TOK = re.compile(r"""(?P<cm>%--[^\n]*|--[^\n]*)|(?P<nl>\n)|(?P<sp>[ \t\\]+)
  |(?P<asc>=def|\[=|->|\.>|\|>|==|=>|!=|<=|>=|_\|_)
  |(?P<up>[A-Z][A-Z0-9]*(?:_\d+)?(?:\^(?:\{[\d,]*\}|\d+))?(?:′|')*)
  |(?P<low>[a-z][a-z0-9]*(?:-[a-z0-9]+)*:?)|(?P<nat>\d+)|(?P<sym>.)""", re.X)
OPEN, CLOSE = {"(": ")", "[": "]", "{": "}"}, {")", "]", "}"}


class T:
    __slots__ = ("k", "v", "s", "e")

    def __init__(self, k, v, s, e):
        self.k, self.v, self.s, self.e = k, v, s, e

    def __repr__(self):
        return f"{self.v}@{self.s}"


def tokens(text):
    out = []
    for m in _TOK.finditer(text):
        k, v = m.lastgroup, m.group()
        if k in ("sp",):
            continue
        if k == "asc":
            k, v = "sym", _ASCII[v]
        elif k == "low" and v in ("not", "and", "or", "forall", "exists"):
            k, v = "sym", {"not": "¬", "and": "∧", "or": "∨", "forall": "∀", "exists": "∃"}[v]
        out.append(T(k, v, m.start(), m.end()))
    return out


# ---------------------------------------------------------------- the node tree
class N:
    """A syntactic item: kind, span [s, e), children, and (for lists) the separator."""
    __slots__ = ("k", "s", "e", "ch", "sep", "tok", "info")

    def __init__(self, k, s, e, ch=None, sep=None, tok=None, info=None):
        self.k, self.s, self.e, self.ch, self.sep, self.tok, self.info = k, s, e, ch or [], sep, tok, info or {}


def _span(ts):
    return ts[0].s, ts[-1].e


def _match(ts, i):
    """Index of the bracket closing ts[i] (or len(ts)-1 if unbalanced)."""
    d = 0
    for j in range(i, len(ts)):
        if ts[j].v in OPEN:
            d += 1
        elif ts[j].v in CLOSE:
            d -= 1
            if d == 0:
                return j
    return len(ts) - 1


def _top(ts, pred):
    """Indexes of the top-level (bracket depth 0) tokens satisfying pred."""
    out, d = [], 0
    for i, t in enumerate(ts):
        if t.v in OPEN:
            d += 1
        elif t.v in CLOSE:
            d -= 1
        elif d == 0 and pred(t):
            out.append(i)
    return out


def _split(ts, idx):
    parts, a = [], 0
    for i in idx:
        parts.append(ts[a:i])
        a = i + 1
    parts.append(ts[a:])
    return parts


def _nary(kind, ts, idx, sub, sep=None):
    parts = _split(ts, idx)
    if any(not p for p in parts):
        return None
    s, e = _span(ts)
    return N(kind, s, e, [sub(p) for p in parts], sep=sep or ts[idx[0]].v)


# ---------------------------------------------------------------- ZymeSpec: formulas
CMP = ("=", "≠", "<", ">", "≤", "≥", "∈", "∉")


def zs_expr(ts, commas=True):
    """A ZymeSpec formula or where-predicate as a node, by splitting at the top-level operator of lowest
    precedence (≡; ⇒, XOR; ∨; ∧; ¬; quantifiers; comparisons; name lists; →; ⋗, ▶; counts; + and \\)."""
    if not ts:
        return None
    s, e = _span(ts)
    if len(ts) == 1:
        return N("tok", s, e, tok=ts[0])
    if ts[0].v in OPEN and _match(ts, 0) == len(ts) - 1:
        inner = ts[1:-1]
        kind = {"(": "group", "[": "list", "{": "set"}[ts[0].v]
        if kind == "group":
            return N("group", s, e, [zs_expr(inner)] if inner else [])
        idx = _top(inner, lambda t: t.v == ",")
        items = [zs_expr(p, False) for p in _split(inner, idx)] if inner else []
        return N(kind, s, e, [x for x in items if x], sep=",")
    if ts[0].v in ("∀", "∃"):
        c = _top(ts, lambda t: t.v == ":")
        if c:
            return N("quant", s, e, [N("binder", *_span(ts[:c[0]])), zs_expr(ts[c[0] + 1:])])
    for ops, kind in ((("≡",), "equiv"), (("⇒", "XOR"), "imp")):
        idx = _top(ts, lambda t: t.v in ops)
        if idx:
            n = _nary(kind, ts, idx[:1] if kind == "imp" else idx, zs_expr)
            if n:
                return n
    for op, kind in (("∨", "or"), ("∧", "and")):
        idx = _top(ts, lambda t, op=op: t.v == op)
        if idx:
            n = _nary(kind, ts, idx, zs_expr)
            if n:
                return n
    if ts[0].v == "¬":
        return N("not", s, e, [zs_expr(ts[1:])])
    idx = _top(ts, lambda t: t.v in CMP)
    if idx:
        a, b = ts[:idx[0]], ts[idx[0] + 1:]
        if a and b:
            return N("cmp", s, e, [zs_expr(a), N("op", ts[idx[0]].s, ts[idx[0]].e, tok=ts[idx[0]]), zs_expr(b)])
    if commas:
        idx = _top(ts, lambda t: t.v == ",")
        if idx:
            n = _nary("names", ts, idx, lambda p: zs_expr(p, False), ",")
            if n:
                return n
    idx = _top(ts, lambda t: t.v == "→")
    if idx:
        a, b = ts[:idx[0]], ts[idx[0] + 1:]
        if a and b:
            return N("reaction", s, e, [zs_expr(a), N("op", ts[idx[0]].s, ts[idx[0]].e, tok=ts[idx[0]]),
                                         N("outcome", *_span(b), [zs_expr(b)])])
    idx = _top(ts, lambda t: t.v in ("⋗", "▶"))
    if idx:
        a, b = ts[:idx[0]], ts[idx[0] + 1:]
        if a and b:
            return N("pair", s, e, [zs_expr(a), N("op", ts[idx[0]].s, ts[idx[0]].e, tok=ts[idx[0]]), zs_expr(b)])
    if ts[0].v == "#":
        if len(ts) > 3 and ts[-2].v == "+" and ts[-1].k == "nat":        # #X in L + n
            return N("sum", s, e, [zs_expr(ts[:-2]), N("tok", ts[-1].s, ts[-1].e, tok=ts[-1])], sep="+")
        inn = _top(ts, lambda t: t.v == "in")
        if inn:
            return N("count", s, e, [zs_expr(ts[1:inn[0]]), zs_expr(ts[inn[0] + 1:])])
    idx = _top(ts, lambda t: t.v in ("+", "\\"))
    if idx:
        n = _nary("sum", ts, idx, zs_expr)
        if n:
            return n
    if ts[0].v == "|" and ts[-1].v == "|":
        return N("length", s, e, [zs_expr(ts[1:-1])])
    if ts[0].k == "low" and len(ts) > 1 and ts[1].v == "(" and _match(ts, 1) == len(ts) - 1:
        inner = ts[2:-1]
        idx = _top(inner, lambda t: t.v in (",", ";"))
        args = [zs_expr(p, False) for p in _split(inner, idx)] if inner else []
        a = N("args", ts[1].s, ts[-1].e, [x for x in args if x], sep=",")
        return N("call", s, e, [N("name", ts[0].s, ts[0].e, tok=ts[0]), a], info=dict(name=ts[0].v))
    return N("seq", s, e, [N("tok", t.s, t.e, tok=t) for t in ts])


def zs_stage(ts):
    s, e = _span(ts)
    if ts[0].v == "plan":
        return N("link", s, e, [zs_expr(ts[1:])] if len(ts) > 1 else [])
    w = _top(ts, lambda t: t.v == "where")
    if w:
        f, p = ts[:w[0]], ts[w[0] + 1:]
        ch = [N("formula", *_span(f), [zs_expr(f)])] if f else []
        if p:
            ch.append(N("where", *_span(p), [zs_expr(p)]))
        return N("stage", s, e, ch)
    return N("stage", s, e, [N("formula", s, e, [zs_expr(ts)])])


def zs_items(text):
    """The items of a ZymeSpec text (layout rule: an item starts on a line that is not indented and does not start
    with ⊑), each as a node: a definition (head ≜ chain of stages) or a formula."""
    ts = [t for t in tokens(text) if t.k != "cm"]
    items, cur, line_start, cont = [], [], True, False
    for t in ts:
        if t.k == "nl":
            line_start = True
            continue
        if line_start:
            col = t.s - (text.rfind("\n", 0, t.s) + 1)
            if col == 0 and t.v != "⊑" and cur and not cont:
                items.append(cur)
                cur = []
            line_start = False
        cur.append(t)
        cont = False
    if cur:
        items.append(cur)
    # a backslash at a line end continues the item: tokens() drops it (it is whitespace), and continuation lines are
    # indented anyway, so only an unindented continuation would be split; good enough for structure.
    return [zs_item(it) for it in items if it]


def zs_item(ts):
    s, e = _span(ts)
    d = _top(ts, lambda t: t.v == "≜")
    if not d:
        return N("item", s, e, [N("stage", s, e, [N("formula", s, e, [zs_expr(ts)])])], info=dict(kind="formula"))
    head, body = ts[:d[0]], ts[d[0] + 1:]
    ch = [N("head", *_span(head), [zs_expr(head)])] if head else []
    if body:
        idx = _top(body, lambda t: t.v == "⊑")
        stages = [zs_stage(p) for p in _split(body, idx) if p]
        ch.append(N("chain", *_span(body), stages, sep="⊑"))
    name = head[0].v if head and head[0].k == "low" else ""
    return N("item", s, e, ch, info=dict(kind="definition", name=name))


# ---------------------------------------------------------------- ZymePlan
def zp_items(text):
    """The items of a ZymePlan text: definitions (head ≜ chain) and tables (entries), with stages made of steps.
    A step is a schema { strand , strand , … } (each strand subunits joined by +), a fact, or an action."""
    ts = tokens(text)
    lines, cur = [], []
    for t in ts:
        if t.k == "nl":
            if cur:
                lines.append(cur)
            cur = []
        elif t.k != "cm":
            cur.append(t)
    if cur:
        lines.append(cur)
    items, it = [], None
    for ln in lines:
        col = ln[0].s - (text.rfind("\n", 0, ln[0].s) + 1)
        starts = col == 0 and ln[0].v not in ("⊑", "end") and (any(t.v == "≜" for t in ln) or ln[0].v == "table")
        if starts or it is None:
            it = [ln]
            items.append(it)
        else:
            it.append(ln)
    return [zp_item(it) for it in items]


def zp_item(lines):
    s, e = lines[0][0].s, lines[-1][-1].e
    if lines[0][0].v == "table":
        ents = [zp_entry(ln) for ln in lines[1:] if ln[0].v != "end"]
        return N("item", s, e, [N("table-head", *_span(lines[0]))] + ([N("entries", ents[0].s, ents[-1].e, ents,
                                                                          sep="\n")] if ents else []),
                 info=dict(kind="table"))
    flat = [t for ln in lines for t in ln]
    d = next((i for i, t in enumerate(flat) if t.v == "≜"), None)
    if d is None:
        return N("item", s, e, [zp_steps(lines)], info=dict(kind="text"))
    head = flat[:d]
    ch = [N("head", *_span(head), [zs_expr(head)])] if head else []
    # stages: split the lines at ⊑ (which starts a line, and may be followed by the stage's first step)
    body = []
    first = [t for t in lines[0] if t.s > flat[d].s]
    if first:
        body.append(first)
    body += lines[1:]
    stages, cur = [], []
    for ln in body:
        if ln[0].v == "⊑":
            if cur:
                stages.append(cur)
            cur = [ln[1:]] if len(ln) > 1 else []
        else:
            cur.append(ln)
    if cur:
        stages.append(cur)
    st = [zp_steps(sg) for sg in stages if sg]
    if st:
        ch.append(N("chain", st[0].s, st[-1].e, st, sep="⊑"))
    return N("item", s, e, ch, info=dict(kind="definition", name=head[0].v if head else ""))


def zp_entry(ln):
    s, e = _span(ln)
    d = next((i for i, t in enumerate(ln) if t.v == "≜"), None)
    if d is None:
        return N("entry", s, e, [zs_expr(ln)])
    return N("entry", s, e, [zs_expr(ln[:d]), N("use", *_span(ln[d + 1:]), [zs_expr(ln[d + 1:])])
                             if ln[d + 1:] else None][: 2 if ln[d + 1:] else 1])


def zp_steps(lines):
    steps = []
    for ln in lines:
        idx = [i for i, t in enumerate(ln) if t.v == ";"]
        steps += [zp_step(p) for p in _split(ln, idx) if p]
    return N("stage", steps[0].s, steps[-1].e, steps, sep="\n")


def zp_step(ts):
    s, e = _span(ts)
    if ts[0].v == "{" and _match(ts, 0) == len(ts) - 1:
        inner = ts[1:-1]
        if inner and inner[0].v in ("sem:", "req:"):
            return N("fact", s, e, [N("tok", inner[0].s, inner[0].e, tok=inner[0])] +
                     ([zp_fact(inner[1:])] if len(inner) > 1 else []))
        idx = _top(inner, lambda t: t.v == ",")
        strands = [zp_strand(p) for p in _split(inner, idx) if p] if inner else []
        return N("schema", s, e, strands, sep=",")
    if ts[0].k == "low" and len(ts) > 1 and ts[1].v == "(":
        return N("use", s, e, [zs_expr(ts)])
    return N("action", s, e, zp_places(ts))


def zp_places(ts):
    """Tokens, with a place such as X.end or Y^1.start (strand, '.', start/end/bind) as one item."""
    out, i = [], 0
    while i < len(ts):
        if ts[i].k == "up" and i + 2 < len(ts) and ts[i + 1].v == "." and ts[i + 2].v in ("start", "end", "bind"):
            out.append(N("place", ts[i].s, ts[i + 2].e, [zp_part(ts[i]), zp_part(ts[i + 2])]))
            i += 3
        else:
            out.append(zp_part(ts[i]))
            i += 1
    return out


def zp_fact(ts):
    s, e = _span(ts)
    return N("expr", s, e, zp_places(ts))


def zp_strand(ts):
    s, e = _span(ts)
    idx = [i for i, t in enumerate(ts) if t.v == "+"]
    if idx:
        return N("strand", s, e, [zp_part(t) for t in ts if t.v != "+"], sep="+")
    return N("strand", s, e, [zp_part(t) for t in ts])


def zp_part(t):
    return N("tok", t.s, t.e, tok=t)


# ---------------------------------------------------------------- spans, choices, list operations
def tree(lang, text):
    items = zs_items(text) if lang == "zs" else zp_items(text)
    return N("text", 0, len(text), items)


def flat(node, out=None, depth=0, parent=None):
    """[(node, depth, parent)] in document order, with nodes of identical spans collapsed (the outermost kept)."""
    if out is None:
        out = []
    if node is None:
        return out
    if parent is not None and (node.s, node.e) == (parent.s, parent.e):
        for c in node.ch:
            flat(c, out, depth, parent)
        return out
    out.append((node, depth, parent))
    for c in node.ch:
        flat(c, out, depth + 1, node)
    return out


def web_spans(lang, text):
    """Every syntactic item as [start, end, kind, parent index], for zooming (spans are unique)."""
    rows, index = [], {}
    for n, d, p in flat(tree(lang, text)):
        key = (n.s, n.e)
        if key in index:
            continue
        index[key] = len(rows)
        rows.append([n.s, n.e, n.k, index.get((p.s, p.e), -1) if p is not None else -1])
    return json.dumps(rows)


ALT = [("⋗", "▶"), ("∧", "∨"), ("⇒", "≡"), ("∈", "∉"), ("∀", "∃"), ("=", "≠", "<", ">", "≤", "≥")]


def _path(root, s, e):
    """The nodes containing [s, e], outermost first."""
    out, n = [], root
    while True:
        out.append(n)
        nxt = next((c for c in n.ch if c is not None and c.s <= s and e <= c.e), None)
        if nxt is None:
            return out
        n = nxt


def _shapes(texts):
    """Property heads in ZymeSpec texts: name -> (shape, n params, k extras)."""
    out = {}
    for t in texts:
        for it in zs_items(t):
            if it.info.get("kind") != "definition" or not it.ch or it.ch[0].k != "head":
                continue
            h = it.ch[0].ch[0] if it.ch[0].ch else None
            if h is None or h.k != "call":
                continue
            out.setdefault(it.info["name"], _shape(h))
    return out


def _shape(call):
    args = call.ch[1].ch
    pair = next((a.ch[1].tok.v for a in args[:1] if a.k == "pair"), None)
    return (pair or "names", 1 if pair else len([a for a in args]), len(args) - 1 if pair else 0) if pair else \
        ("names", len(args), 0)


def _choice_ops(lang, text, path, pos, ctx):
    ops = []
    tok = next((n for n in reversed(path) if n.tok is not None), None)
    if tok is None:
        # the caret just after a token counts as on it
        for n in reversed(path):
            for c in n.ch:
                if c is not None and c.tok is not None and c.e == pos:
                    tok = c
                    break
            if tok:
                break
    if tok is None:
        return ops
    v = tok.tok.v
    for grp in ALT:
        if v in grp:
            for w in grp:
                if w != v:
                    ops.append(dict(group="change", label=f"change {v} to {w}", edit=[tok.s, tok.e, w]))
    if lang == "zp":
        for grp in (("R", "W", "F"), ("start", "end"), ("sem:", "req:")):
            if v in grp:
                for w in grp:
                    if w != v:
                        ops.append(dict(group="change", label=f"change {v} to {w}", edit=[tok.s, tok.e, w]))
        m = re.match(r"^([A-Z][A-Z0-9]*)\.(start|end)$", text[tok.s:tok.e + 6].split()[0] if False else "")
    if lang == "zs" and tok.tok.k == "low":
        shapes = _shapes([text] + [t for t in ctx.get("lib", [])])
        mine = shapes.get(v)
        if mine:
            def near(n):                 # the most similar names first (repl2: repl1, repl2-conv, ...)
                k = 0
                while k < min(len(n), len(v)) and n[k] == v[k]:
                    k += 1
                return (-k, abs(len(n) - len(v)), n)
            alts = sorted((n for n, sh in shapes.items() if sh == mine and n != v), key=near)
            for w in alts[:12]:
                ops.append(dict(group="change", label=f"change {v} to {w}", edit=[tok.s, tok.e, w]))
    return ops


def _list_ops(lang, text, path, pos, start=None):
    """At the end of an item of a list: add an item after it, or delete it."""
    ops = []
    seps = {",": ", ", "∧": " ∧ ", "∨": " ∨ ", "+": "+" if lang == "zp" else " + "}
    names = {"list": "list item", "set": "set item", "args": "argument", "names": "name", "and": "conjunct",
             "or": "disjunct", "sum": "term", "schema": "strand", "strand": "subunit"}
    for n in reversed(path):
        if n.sep not in seps or n.k not in names or not n.ch:
            continue
        kids = [c for c in n.ch if c is not None]
        for i, c in enumerate(kids):
            nxt = kids[i + 1].s if i + 1 < len(kids) else n.e
            gap = text[c.e:nxt]
            if start not in (None, pos) and start != c.s:
                continue                # a selection: only the item it selects
            if c.e <= pos and pos <= c.e + len(gap) - len(gap.lstrip()) + (0 if i + 1 < len(kids) else 0) and \
                    pos <= nxt:
                what = names[n.k]
                ins = seps[n.sep]
                ops.append(dict(group="list", label=f"add a {what} after this one ({n.sep.strip() or 'list'})",
                                edit=[c.e, c.e, ins], caret=c.e + len(ins)))
                if len(kids) > 1:
                    a, b = (kids[i - 1].e, c.e) if i else (c.s, kids[1].s)
                    ops.append(dict(group="list", label=f"delete this {what}", edit=[a, b, ""]))
                return ops
    return ops


def _stage_at(root, pos):
    """(item, chain, stage index) when pos is at the end of a stage (on its last line, after its text)."""
    for it in root.ch:
        ch = next((c for c in it.ch if c.k == "chain"), None)
        if ch is None:
            continue
        for k, sg in enumerate(ch.ch):
            if sg.e <= pos and (k + 1 == len(ch.ch) or pos < ch.ch[k + 1].s) and pos <= it.e + 200:
                return it, ch, k
    return None


def _line_end(text, p):
    q = text.find("\n", p)
    return len(text) if q < 0 else q


def stage_sel(root, text, start, end):
    """(item, chain, stage index) when the whole stage is selected, or the caret is at its end (IDE Step 9)."""
    for it in root.ch:
        ch = next((c for c in it.ch if c.k == "chain"), None)
        for k, sg in enumerate(ch.ch if ch is not None else []):
            if (start, end) == (sg.s, sg.e) or (start == end and sg.e <= end <= _line_end(text, sg.e)):
                return it, ch, k
    return None


def _stage_ops(lang, text, root, start, end):
    """New stage: a copy of the stage refined ("copy previous stage") and a blank one. The refinements come from
    web_refinements (they are checked, so they take a second or two)."""
    at = stage_sel(root, text, start, end)
    if not at:
        return [], None
    it, ch, k = at
    sg = ch.ch[k]
    e = _line_end(text, sg.e)
    body = text[sg.s:sg.e]
    if lang == "zp":
        first = ch.ch[0].ch[0] if ch.ch[0].ch else None
        init = text[first.s:first.e] if first is not None and first.k == "schema" else ""
        ops = [dict(group="stage", label="copy previous stage", edit=[e, e, "\n⊑ " + body], sel=[e + 3, e + 3 + len(body)]),
               dict(group="stage", label=f"start from the initial line ⊑ {init}" if init else "blank",
                    edit=[e, e, "\n⊑ " + init], sel=[e + 3, e + 3 + len(init)], blank=not init)]
        return ops, (it, ch, k)
    ind = "  "
    cp = "\n⊑\n" + ind + body.replace("\n", "\n" + ind)
    ops = [dict(group="stage", label="copy previous stage", edit=[e, e, cp], sel=[e + 3 + len(ind), e + len(cp)]),
           dict(group="stage", label="blank", edit=[e, e, "\n⊑\n" + ind], caret=e + 3 + len(ind), blank=True)]
    return ops, (it, ch, k)


def web_context(lang, text, start, end, ctx_json="{}"):
    """The operations at a cursor (start == end) or selection: zoom, list, change, stage."""
    ctx = json.loads(ctx_json or "{}")
    root = tree(lang, text)
    path = [n for n in _path(root, start, end) if n is not None]
    ops = []
    if start == end or any((n.s, n.e) == (start, end) and n.k not in ("stage", "formula", "chain", "item")
                           for n in path):
        ops += _list_ops(lang, text, path, end, start)
        ops += _choice_ops(lang, text, path, end, ctx)
    if lang == "zp":
        st = next((n for n in reversed(path) if n.k in ("schema", "action", "fact", "use")), None)
        if st is not None and st.e == end and start in (end, st.s):
            a, b = text.rfind("\n", 0, st.s) + 1, _line_end(text, st.e)
            rest = text[st.e:b].strip()
            alone = text[a:st.s].strip() == "" and (rest == "" or rest.startswith(("%--", "--")))
            ops.append(dict(group="list", label="delete this step",
                            edit=[a, min(b + 1, len(text)), ""] if alone else [st.s, st.e, ""]))
    sops, where = _stage_ops(lang, text, root, start, end)
    # IDE Step 9: only operations that leave the text grammatical (a blank new item is the exception)
    ops = [o for o in ops if o.get("blank") or "add a" in o["label"] or valid(lang, text, [o["edit"]])]
    sel_stage = bool(where) and (start, end) == (where[1].ch[where[2]].s, where[1].ch[where[2]].e)
    return json.dumps(dict(path=kinds_of(path), ops=ops, stage_ops=sops, stage_end=bool(where) and lang == "zs",
                           stage_selected=sel_stage, stage=(where[2] + 1) if where else None))


def kinds_of(path):
    return [n.k for n in path[1:]]


def _syntax_errors(lang, src):
    """The syntax errors in a text, by the checker's own parser (so the structure editor agrees with the checker)."""
    if lang == "zs":
        import zymespec_ide4 as Z
        items, issues = Z.parse(src)
        # the checker leaves a where-predicate it cannot read unchecked (not a syntax error); here it counts as one,
        # unless it is a kind the checker never evaluates (quantifiers, string structure)
        bad = 0
        for it in items:
            for sg in it.get("chain", []) if it.get("kind") == "definition" else []:
                if sg.get("kind") == "formula" and sg.get("wtoks") and sg.get("where") is None and not any(
                        t[0] == "opq" or t[1] in ("∀", "∃") for t in sg["wtoks"]):
                    bad += 1
        return len(issues) + bad
    import zymeplan_zp15 as P
    try:
        P.parse(src)
        return 0
    except P.Issue:
        return 1
    except Exception:
        return 1


def valid(lang, text, edits):
    """Whether applying the edits ([start, end, replacement], in order) keeps the text grammatical: the items they
    touch parse after the edit at least as well as before it (so an error elsewhere does not hide every operation)."""
    t = text
    for s, e, r in edits:
        t = t[:s] + r + t[e:]
    before = _syntax_errors(lang, text)
    if before == 0:
        return _syntax_errors(lang, t) == 0
    return _syntax_errors(lang, t) <= before


def web_valid(lang, text, edits_json):
    """For the editors' inserts: [true/false] per edit list (IDE Step 9)."""
    return json.dumps([valid(lang, text, ed) for ed in json.loads(edits_json)])


# ---------------------------------------------------------------- ZymeSpec refinements, checked
def _defs_text(texts):
    """name -> (head node, first-stage text, has-where) for the definitions in ZymeSpec texts."""
    out = {}
    for t in texts:
        for it in zs_items(t):
            if it.info.get("kind") != "definition" or len(it.ch) < 2:
                continue
            h = it.ch[0].ch[0] if it.ch[0].ch else None
            st = it.ch[1].ch[0] if it.ch[1].ch else None
            if h is None or h.k != "call" or st is None or st.k != "stage":
                continue
            out.setdefault(it.info["name"], (h, t, st))
    return out


def _params(t, call):
    """Parameter names of a head (in order), as texts."""
    out = []
    for a in call.ch[1].ch:
        if a.k == "pair":
            out += [t[a.ch[0].s:a.ch[0].e], t[a.ch[2].s:a.ch[2].e]]
        elif a.k == "names":
            out += [t[x.s:x.e] for x in a.ch]
        else:
            out.append(t[a.s:a.e])
    return out


def _rename(src, ren):
    """Rename whole names in src (with their primes and subunit indexes), all at once."""
    def f(m):
        base, rest = m.group(1), m.group(2)
        return ren.get(base, base) + rest
    return re.sub(r"(?<![A-Za-z0-9_])([A-Z][A-Z0-9]*)((?:_\d+)?(?:′|')*)(?![A-Za-z0-9])", f, src)


def _walk(n, neg=False, out=None):
    """(node, under a negation or implication/equivalence) for every node."""
    if out is None:
        out = []
    if n is None:
        return out
    out.append((n, neg))
    for i, c in enumerate(n.ch):
        _walk(c, neg or n.k in ("not", "equiv") or (n.k == "imp" and i == 0), out)
    return out


def _candidates(text, it, ch, k, ctx):
    sg = ch.ch[k]
    st = text[sg.s:sg.e]
    cands = []
    form = next((c for c in sg.ch if c.k == "formula"), None)
    where = next((c for c in sg.ch if c.k == "where"), None)
    lib = ctx.get("lib", [])
    defs = _defs_text([text] + lib)
    rel = lambda a, b, rep: st[:a - sg.s] + rep + st[b - sg.s:]
    if form is not None:
        nodes = _walk(form)
        # expand a definition (its first stage, with its parameters renamed to the arguments)
        for n, neg in nodes:
            if n.k != "call" or n.info.get("name") not in defs:
                continue
            h, src, dst = defs[n.info["name"]]
            ps = _params(src, h)
            args = _params(text, n)
            if len(ps) != len(args) or not all(re.fullmatch(r"[A-Z][A-Z0-9]*", a) for a in args):
                continue
            dform = next((c for c in dst.ch if c.k == "formula"), None)
            dwhere = next((c for c in dst.ch if c.k == "where"), None)
            if dform is None:
                continue
            ren = dict(zip(ps, args))
            ftxt = _rename(src[dform.s:dform.e], ren)
            if dwhere is not None:
                # carry its where-predicate over (joined to the stage's own); the checker decides whether the result
                # still means the same (a primed name such as A′ belongs to one reaction, so this can fail)
                wtxt = _rename(src[dwhere.s:dwhere.e], ren)
                if (n.s, n.e) == (form.s, form.e) and where is None:
                    new = ftxt + " where " + wtxt
                elif not all(x.k in ("formula", "and", "group") for x in _path(form, n.s, n.e)[:-1]):
                    continue        # only inside conjunctions: (R where W) ∨ Y is not R ∨ Y where W
                else:
                    ftx = st[:form.s - sg.s] + text[form.s:n.s] + ftxt + text[n.e:form.e]
                    w = (text[where.s:where.e] + " ∧ ") if where is not None else ""
                    new = ftx.rstrip() + " where " + w + (f"({wtxt})" if ("∨" in wtxt or "∧" in wtxt) else wtxt)
                cands.append(("expand", f"expand {n.info['name']}", new))
                continue
            wrap = f"({ftxt})" if (("∨" in ftxt or "∧" in ftxt) and (n.s, n.e) != (form.s, form.e)) else ftxt
            cands.append(("expand", f"expand {n.info['name']}", rel(n.s, n.e, wrap)))
        # remove a disjunct (only where it strengthens: not under ¬, ⇒'s left side or ≡)
        for n, neg in nodes:
            if n.k != "or" or neg:
                continue
            kids = n.ch
            for i, c in enumerate(kids):
                a, b = (kids[i - 1].e, c.e) if i else (c.s, kids[1].s)
                label = c.info["name"] if c.k == "call" else text[c.s:c.e]
                cands.append(("disjunct", f"drop {label} disjunct", rel(a, b, "")))
    if where is not None:
        for n, neg in _walk(where):
            if n.k != "cmp" or neg or len(n.ch) != 3 or n.ch[1].tok.v not in ("<", ">"):
                continue
            a, op, b = (text[x.s:x.e] for x in n.ch)
            if "#" not in a + b:
                continue
            rep = f"{a} = {b} + 1" if op == ">" else f"{a} + 1 = {b}"
            cands.append(("count", f"set {a} {op} {b} to {rep}", rel(n.s, n.e, rep)))
    return st, cands


def _check_stage(text, it, ch, k, new, ctx, Z):
    """Check the chain up to stage k followed by `new`: (ok, refines, admits)."""
    head = text[it.s:ch.ch[0].s]
    stages = [text[s.s:s.e] for s in ch.ch[:k + 1]] + [new]
    body = head.rstrip() + "\n  " + "\n⊑\n  ".join(x.replace("\n", "\n  ") for x in stages) + "\n"
    others = [text[:it.s], text[it.e:]]
    issues, res = Z.check(body, ctx.get("lib", []) + others, ctx.get("plans"))
    bad = [e for e in issues if e.kind not in ("warning", "note")]
    sts = res["chains"][0]["stages"] if res.get("chains") else []
    last = sts[-1] if len(sts) == k + 2 else None
    ok = not bad and last is not None and last.get("status") == "ok"
    return ok, (last or {}).get("refines"), (sts[k] if len(sts) > k else {}).get("admits")


def web_refinements(text, pos, ctx_json="{}", limit=8, start=None):
    """Checked refinements for the stage that ends at pos: [(kind, label, new stage text, refines)]."""
    import zymespec_ide4 as Z
    ctx = json.loads(ctx_json or "{}")
    root = tree("zs", text)
    at = stage_sel(root, text, pos if start is None else start, pos)
    if not at:
        return json.dumps(dict(ops=[], note="select a stage, or put the cursor at its end"))
    it, ch, k = at
    if ch.ch[k].k == "link":
        return json.dumps(dict(ops=[], note="a link is the last stage"))
    st, cands = _candidates(text, it, ch, k, ctx)
    out, tried = [], 0
    for kind, label, new in cands:
        if tried >= limit:
            break
        tried += 1
        ok, ref, _ = _check_stage(text, it, ch, k, new, ctx, Z)
        if ok:
            out.append(dict(kind=kind, label=label, stage=new, refines=ref))
    # explicit outcomes (like S&H 2021's examples), from the outcomes the stage admits, when it has no uses left
    form = next((c for c in ch.ch[k].ch if c.k == "formula"), None)
    wh = next((c for c in ch.ch[k].ch if c.k == "where"), None)
    counts_left = wh is not None and any(n.k == "cmp" and n.ch[1].tok is not None and n.ch[1].tok.v in ("<", ">")
                                         for n, _ in _walk(wh))
    if form is not None and not counts_left and not any(n.k in ("call", "or", "not", "quant") for n, _ in _walk(form)):
        old = Z.ADMIT_LIMIT
        Z.ADMIT_LIMIT = 400
        try:
            _, _, admits = _check_stage(text, it, ch, k, st, ctx, Z)
        finally:
            Z.ADMIT_LIMIT = old
        params = set(_params(text, it.ch[0].ch[0])) if it.ch and it.ch[0].ch and it.ch[0].ch[0].k == "call" else set()
        per = []
        for a in admits or []:
            good = []
            for o in a.get("show", []):
                if "(" in o or "′" in o:
                    continue
                names = set(re.findall(r"[A-Z][A-Z0-9]*", o.split("→")[-1])) if "→" in o else set()
                if names <= params:
                    good.append(o)
            per.append(good)

        def rank(o):
            if "→" not in o:
                return (9, o)
            items = [x.strip() for x in o.split("→")[1].strip(" []").split(",")]
            changed = sum(1 for x, y in zip(items[:2], o.split("→")[0].replace("⋗", ",").split(",")) if x != y.strip())
            return (changed + items.count("⊥"), len(items), o)
        if per and all(per):
            import itertools
            top = 14 if len(per) == 1 else 5
            combos = list(itertools.islice(itertools.product(*[sorted(g, key=rank)[:top] for g in per]), 30))
            combos.sort(key=lambda c: sum(rank(o)[0] for o in c))
            n = 0
            for c in combos[:18]:       # each is checked in every case of equal parameters (A = B too)
                if n >= 6:
                    break
                new = " ∧ ".join(c)
                ok, ref, _ = _check_stage(text, it, ch, k, new, ctx, Z)
                if ok:
                    out.append(dict(kind="explicit", label=f"explicit outcome {new}", stage=new, refines=ref))
                    n += 1
    return json.dumps(dict(ops=out, stage=k + 1, end=_line_end(text, ch.ch[k].e)))


if __name__ == "__main__":
    lang, f, off = sys.argv[1], sys.argv[2], int(sys.argv[3])
    t = open(f, encoding="utf-8").read()
    r = json.loads(web_context(lang, t, off, off))
    print("path:", " > ".join(r["path"]))
    for o in r["ops"]:
        print(" ", o["group"], "|", o["label"])
    if lang == "zs":
        sys.path.insert(0, ".")
        lib = [open("zymespec_defs.txt", encoding="utf-8").read()]
        for o in json.loads(web_refinements(t, off, json.dumps(dict(lib=lib))))["ops"]:
            print("  refine |", o["label"], "->", o["stage"], f"({o['refines']})", "*" if o.get("suggested") else "")
