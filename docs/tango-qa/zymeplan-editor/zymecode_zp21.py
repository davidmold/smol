#!/usr/bin/env python3
"""ZymePlan -> ZymeCode compiler (ZP Step 21, Susan Stepney, 28 Dec 2026; exploratory).

The final (implementable) stage of a ZymePlan definition, or a reaction table, is compiled to concrete Stringmol
strands: binding sites, the executing molecule's code, and the search tags the code needs. The result is checked by
running it in a Python port of smol's reaction (below, classic chemistry, mutation off), and zp21_test.py runs the same
strands in the real smol-react.

Pure Python (no numpy), so the web editor runs this same file under Pyodide, next to zymeplan_zp15.py.

How a stage is compiled (goal-directed, not a literal translation):
- The copies and cleaves of the stage are kept, in order; they are what the SStr lines describe.
- Before each one, R, W (for a copy) and F (for a cleave) are put where the stage says, by the cheapest opcodes:
  nothing if the pointer is already there; a toggle (^) if its remembered place on the other strand is right; else F
  is put there by a search ($ + template, after a toggle of F if needed) and R or W moved to it (>B, >C). So a pointer
  is never moved, or switched between strands, unless the next copy or cleave needs it.
- A copy to the end of R's strand (W not writing onto that strand) is the loop $=?>A: exact for any length.
  A copy that stops inside a strand is unrolled (= repeated): exact, for these atom lengths.
  A copy whose span includes the code (a molecule copying itself) can be neither, so it is a tag-stop loop
  $=?template>A followed by the tag copied by unrolled =, as Simon's replicase does. Its stop test can pass a few
  symbols early (smol's ? test is probabilistic near its tag), so its chance of copying exactly is reported.
- A search lands one past its tag, so an atom edge is found by a tag at the end of the atom before it. A strand's
  start is reached by a binding site there (the compiler puts each binding site at its strand's start unless a
  req: says otherwise), or, failing that, by a search whose template matches nothing on the strand (smol's search rule
  then gives P = 1 and F = 0: an empty alignment).
- Both binding sites start at the same index, so binding ties and the initiator executes, as X ⋗ Y says.
"""
import json
import re
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import zymeplan_zp15 as Z

VERSION = "zymecode_zp21.py (ZP Step 21)"

# ---------------------------------------------------------------- a port of smol's reaction (src/reaction.rs, align.rs)
KEY = "ABC$DEF%GH^IJK?LMN}OPQ>RST=UVWXYZ"
IDX = {c: i for i, c in enumerate(KEY)}
NS = len(KEY)
GAP = -1.333


def _score(i, j):
    d = abs(i - j)
    d = min(d, NS - d)
    if d == 0:
        return 1.0 if KEY[i].isalpha() else 0.5
    return -round(0.12133 * d * 1000) / 1000


SCORE = [[_score(i, j) for j in range(NS)] for i in range(NS)]


def complement(c):
    return chr((ord(c) - 65 + 13) % 26 + 65) if "A" <= c <= "Z" else c


def comp(s):
    return "".join(complement(c) for c in s)


def align(s1, s2):
    """smol's Smith-Waterman (Aligner::align): (score, s1, e1, s2, e2), end exclusive."""
    l1, l2 = len(s1), len(s2)
    if not l1 or not l2:
        return (0.0, 0, 0, 0, 0)
    w = l2 + 1
    h = [0.0] * ((l1 + 1) * w)
    t = [0] * ((l1 + 1) * w)
    emax, ei, ej = 0.0, 0, 0
    i2 = [IDX[c] for c in s2]
    for i in range(1, l1 + 1):
        row = SCORE[IDX[s1[i - 1]]]
        base, up = i * w, (i - 1) * w
        left = 0.0
        for j in range(1, l2 + 1):
            hv, tv = 0.0, 0
            m = h[up + j - 1] + row[i2[j - 1]]
            if m > hv:
                hv, tv = m, 1
            m = h[up + j] + GAP
            if m > hv:
                hv, tv = m, 2
            m = left + GAP
            if m > hv:
                hv, tv = m, 3
            h[base + j] = hv
            t[base + j] = tv
            left = hv
            if hv > emax:
                emax, ei, ej = hv, i, j
    i, j = ei, ej
    while True:
        tv = t[i * w + j]
        if tv == 1:
            i, j = i - 1, j - 1
        elif tv == 2:
            i -= 1
        elif tv == 3:
            j -= 1
        else:
            break
    return (emax, i, ei, j, ej)


def _alen(a):
    return min(a[2] - a[1], a[4] - a[3])


def search_prob(a):
    lb = _alen(a) - 1.124
    s = a[0] if a[0] < lb else lb
    return s / lb


def bind_prob(a):
    if _alen(a) <= 2:
        return 0.0
    lb = _alen(a) - 1.124
    s = a[0] if a[0] < lb else lb
    return s / lb


def label_prob(a, n):
    return (a[0] / n) ** n


TARGET = 0.999       # a self-copy's stop test is repeated until the reaction is exact with at least this chance
MAX_REPS = 8
SURE = 0.9999        # a probability this close to 1 is treated as 1 (smol draws in f32; see EXACT_P1)


class _Branch(Exception):
    def __init__(self, p):
        self.p = p


class Run:
    """One reaction, smol-react style: x initiates with y. Mutation off. A test with 0 < P < 1 (a ? stop test near
    its tag, or an inexact search) takes its failure branch (a copy loop carrying on), and the chance of that branch
    is multiplied up in `prob`; exact_prob() follows every branch instead."""

    def __init__(self, x, y, maxsteps=20000, maxl=2000, explore=False, trace=False):
        self.explore, self.pending, self.taken = explore, None, []
        self.ev = [] if trace else None           # ZP Step 26: what each instruction did, for the decompiler
        al = align(comp(x), y)
        self.bind = bind_prob(al)
        self.align = al
        s1, s2 = al[1], al[3]
        self.x_active = s1 >= s2
        own, partner, os_, ps = (x, y, s1, s2) if self.x_active else (y, x, s2, s1)
        self.S = {1: list(own), 0: list(partner)}
        self.pos = [[ps, os_] for _ in range(4)]       # [partner, own] for I R W F
        self.side = [1, 1, 1, 1]
        self.products, self.prob, self.steps, self.end = [], 1.0, 0, "ran out of steps"
        self.maxl, self.maxsteps, self.events = maxl, maxsteps, []
        if not explore:
            self._go(maxsteps)

    def clone(self, pending):
        r = Run.__new__(Run)
        r.__dict__.update(self.__dict__)
        r.S = {0: list(self.S[0]), 1: list(self.S[1])}
        r.pos = [list(p) for p in self.pos]
        r.side = list(self.side)
        r.products = list(self.products)
        r.taken = list(self.taken)
        r.pending = pending
        return r

    def key(self):
        return (tuple(self.S[0]), tuple(self.S[1]), tuple(map(tuple, self.pos)), tuple(self.side),
                tuple(self.products), self.pending)

    def draw(self, p):
        """A test with 0 < p < 1: the outcome exact_prob chose, else the likelier branch."""
        if self.pending is not None:
            out, self.pending = self.pending, None
        elif self.explore:
            raise _Branch(p)
        else:
            out = p >= 0.5                       # the likelier branch (ZP Step 26; a loop's early stop is unlikely)
        self.taken.append((p, out))
        self.prob *= p if out else 1 - p
        return out

    def get(self, p):
        return self.pos[p][self.side[p]]

    def set(self, p, v):
        self.pos[p][self.side[p]] = v

    def at(self, k, i):
        s = self.S[k]
        return s[i] if 0 <= i < len(s) else ""

    def _go(self, maxsteps):
        I, R, W, F = 0, 1, 2, 3
        try:
            self._loop(maxsteps)
        except _Branch:
            self.steps -= 1                     # the instruction runs again when resumed with its outcome chosen
            raise

    def _loop(self, maxsteps):
        I, R, W, F = 0, 1, 2, 3
        while self.steps < maxsteps:
            self.steps += 1
            ip = self.get(I)
            c = self.at(self.side[I], ip)
            src = self.S[self.side[I]]
            if c == "$":
                n = 0
                while self.at(self.side[I], ip + 1 + n).isalpha():
                    n += 1
                if n == 0:
                    self.side[F] = self.side[I]
                    self.set(F, ip)
                else:
                    lab = comp("".join(src[ip + 1:ip + 1 + n]))
                    a = align(lab, "".join(self.S[self.side[F]]))
                    p = search_prob(a)
                    if p >= SURE or (p > 0 and self.draw(p)):
                        self.set(F, a[4])
                    else:
                        if p < SURE:
                            self.events.append(("search failed", ip, p))
                        self.side[F] = self.side[I]
                        self.set(F, ip + n)
                if self.ev is not None:
                    self.ev.append(("F", self.side[F], self.get(F), ip, self.side[I], n))
                self.pos[I][self.side[I]] += 1
            elif c == ">":
                m = self.at(self.side[I], ip + 1)
                tgt = R if m == "B" else W if m == "C" else I
                fs, fp = self.side[F], self.get(F)
                self.side[tgt] = fs
                self.pos[tgt][fs] = fp
                if self.ev is not None:
                    self.ev.append(("jump", tgt, fs, fp, ip, self.side[I] if tgt != I else None))
                self.pos[I][self.side[I]] += 1
            elif c == "^":
                m = self.at(self.side[I], ip + 1)
                tgt = {"A": I, "B": R, "C": W}.get(m, F)
                self.side[tgt] ^= 1
                if self.ev is not None:
                    self.ev.append(("toggle", tgt, ip))
                self.pos[I][self.side[I]] += 1
            elif c == "?":
                n = 0
                while self.at(self.side[I], ip + 1 + n).isalpha():
                    n += 1
                rp, rs = self.get(R), self.side[R]
                at_end = self.at(rs, rp) == ""
                nxt = ip + 1
                if n <= 1:
                    newip = nxt + n + 1 if at_end else nxt + n
                else:
                    lab = comp("".join(src[nxt:nxt + n]))
                    other = "".join(self.S[rs][rp:rp + n])
                    a = align(lab, other)
                    p = label_prob(a, n)
                    if p >= SURE or (p > 0 and self.draw(p)):
                        newip = nxt + n + 1
                    else:
                        newip = nxt + n
                self.set(I, newip)
            elif c == "=":
                if self.get(W) >= self.maxl or self.get(R) >= self.maxl:
                    self.end = "unbound normally (length limit)"
                    return
                ch = self.at(self.side[R], self.get(R))
                if ch:
                    ws, wp = self.side[W], self.get(W)
                    if self.ev is not None:
                        self.ev.append(("copy1", self.side[R], self.get(R), ws, wp))
                    s = self.S[ws]
                    if wp < len(s):
                        s[wp] = ch
                    elif wp == len(s):
                        s.append(ch)
                    else:
                        self.end = "a write past the end (a gap)"
                        return
                    self.pos[W][ws] += 1
                    self.pos[R][self.side[R]] += 1
                self.pos[I][self.side[I]] += 1
            elif c == "%":
                fs, fp = self.side[F], self.get(F)
                s = self.S[fs]
                if fp < len(s):
                    if self.ev is not None:
                        self.ev.append(("cleave", fs, fp))
                    self.products.append("".join(s[fp:]))
                    del s[fp:]
                    plen, alen = len(self.S[0]), len(self.S[1])
                    for k in range(4):
                        self.pos[k][0] = min(self.pos[k][0], plen) if plen else 0
                        if not plen:
                            self.side[k] = 1
                        self.pos[k][1] = min(self.pos[k][1], alen) if alen else 0
                    if not alen:
                        self.end = "active destroyed"
                        return
                    if not plen:
                        self.end = "passive destroyed"
                        return
                self.pos[I][self.side[I]] += 1
            elif c in ("", "}"):
                self.end = "unbound normally"
                return
            else:
                self.pos[I][self.side[I]] += 1

    def final(self):
        a = "-" if self.end == "active destroyed" else "".join(self.S[1])
        p = "-" if self.end == "passive destroyed" else "".join(self.S[0])
        return a, p


# ---------------------------------------------------------------- alphabets
# Code letters: A B C D (the arguments of > and ^). Binding sites use E F (executor) and their complements R S.
# Tags use G H I J K; templates (what searches look for) are their complements T U V W X. Fillers use L M. The complements of fillers (Y Z),
# of code letters (N O P Q) and of tags never appear elsewhere, so no unintended stretch of one strand is
# complementary to the other (no stray binding) and no tag occurs where it should not.
BIND = "EEFFEEFF"
TAGL = "GHIJK"
SELF_BIND = "EEEEEERRRRRR"
SELF_SAME = "????????"       # ZP Step 26: X ⋗ X bound at the same index on both: opcodes are self-complementary, and a
                             # bare ? only skips when R is at the end, so as code it does nothing   # binds a copy of itself: its E half pairs with the other's R half, at an offset of 6
NULL_LABEL = "L"            # its complement Y is nowhere: a search for it matches nothing, so F goes to 0
FILL = "LM"


def tags(n, L):
    out, k = [], 0
    import itertools
    for t in itertools.permutations(TAGL, L):
        out.append("".join(t))
        if len(out) == n:
            break
    if len(out) < n:
        raise ValueError(f"needs {n} tags of length {L}; only {len(out)} available")
    return out


def filler(k, n):
    pats = ["LM", "ML", "LL", "MM"]
    s = (pats[k % 4] * (n // 2 + 1))[:n]
    return s


# ---------------------------------------------------------------- the compiler
class CompileError(Exception):
    pass


def akey(a):
    """An atom's base (copies are the same string as their original)."""
    return (a[0], a[1])


def aname_base(k):
    return Z.aname((k[0], k[1], ()))


class Stage:
    """Compile one final stage: returns ops (with symbolic parts), tag needs, the binding edges and notes."""

    def __init__(self, sg, strands, where, tag_len=3, self_pair=False):
        """self_pair: X ⋗ X, the two strands are the same molecule (as when a Tango founder copies another
        founder): one self-complementary binding site, which binds at an offset, so the executor's own binding
        place is inside its site (no atom edge) and only the partner's is at its start."""
        self.sg, self.strands, self.where, self.tag_len = sg, strands, where, tag_len
        self.self_pair = self_pair
        lines, iss, st = Z.run_stage(sg, strands, where)
        bad = [e for e in iss if e.kind in ("dynamic", "static", "syntax")]
        if bad:
            raise CompileError(f"{where}: the stage does not execute: {bad[0].msg}")
        acts = [x for x in sg["steps"] if x["kind"] not in ("sstr", "sem", "req")]
        ls = [x["strands"] for x in sg["steps"] if x["kind"] == "sstr"]
        if not acts and any(l != ls[0] for l in ls):
            raise CompileError(f"{where}: the final stage has no actions (it is a specification or a design of schemas "
                               "); refine it to a stage of actions first")
        if Z.magic(sg, strands):
            raise CompileError(f"{where}: the final stage still has magic moves; lower it first (Add lowered stage)")
        self.ops = []           # (text or ("unroll", [atom keys]) or ("tagloop", atom key), comment)
        self.tagneed = {}       # atom key -> set of uses
        self.notes = []
        self.derived_eq = []    # (lhs atom keys, rhs atom keys, "=" or ">=") from the copies
        self.spans = []
        self._compile()

    # -- small state helpers
    @staticmethod
    def is_at(st, X, k, e):
        v = st.pos[X][k]
        return v == e or (v == "bind" and st.bind[k] == e)

    def emit(self, op, why):
        self.ops.append((op, why))

    def tag_at(self, st, k, e, use):
        """A search to edge e of strand k: the tag at the end of the atom before e; check it is found first."""
        S = st.S[k]
        t = S[e - 1]
        base = self.canon(akey(t))
        first = next(j for j, a in enumerate(S) if self.canon(akey(a)) == base)
        if first != e - 1:
            raise CompileError(f"{self.where}: a search for {Z.edge_name(st, k, e)} would stop first at "
                               f"{Z.aname(S[first])}.end (the same tag, copied); no tag can tell them apart")
        self.tagneed.setdefault(base, set()).add(use)
        return base

    def canon(self, key):
        """In an X ⋗ X pair both strands are the same string, so their atoms are the same text: one key."""
        if self.self_pair and key[0] == self.strands[1]:
            return (self.strands[0], key[1])
        return key

    def place_F(self, st, k, e, why):
        if st.side["F"] == k and self.is_at(st, "F", k, e):
            return
        if st.side["F"] != k and self.is_at(st, "F", k, e):
            self.emit("^D", f"toggle F (it is already at {Z.edge_name(st, k, e)} on {st.names[k]}): {why}")
            st.side["F"] ^= 1
            return
        if st.side["F"] != k:
            self.emit("^D", f"toggle F to {st.names[k]}: {why}")
            st.side["F"] = k
        if e == 0:
            self.emit(("null", k), f"F to {Z.edge_name(st, k, e)} (search for {complement(NULL_LABEL)}, which "
                                   f"is nowhere; a search that matches nothing goes to the strand's start): {why}")
        else:
            base = self.tag_at(st, k, e, "search")
            self.emit(("search", base), f"F to {Z.edge_name(st, k, e)} (search for {aname_base(base)}'s end "
                                        f"tag): {why}")
        st.pos["F"][k] = e

    def place(self, st, X, k, e, why):
        if st.side[X] == k and self.is_at(st, X, k, e):
            return
        arg = {"R": "B", "W": "C"}[X]
        if st.side[X] != k and self.is_at(st, X, k, e):
            self.emit("^" + arg, f"toggle {X} (it is already at {Z.edge_name(st, k, e)} on {st.names[k]}): {why}")
            st.side[X] ^= 1
            return
        self.place_F(st, k, e, f"for {X}")
        self.emit(">" + arg, f"{X} to F: {why}")
        st.side[X] = k
        st.pos[X][k] = e

    def cost(self, st, X, k, e):
        return 0 if (st.side[X] == k and self.is_at(st, X, k, e)) else 1

    # -- the walk
    def _compile(self):
        sg, strands = self.sg, self.strands
        steps = sg["steps"]
        first = next(j for j, s in enumerate(steps) if s["kind"] == "sstr")
        pst = Z.Sym(steps[first], strands)        # the plan's state
        ast = Z.Sym(steps[first], strands)        # the state of the code being written
        for s in steps[:first] + [x for x in steps if x["kind"] == "req"]:
            if s["kind"] == "req":
                Z.req(pst, s, [])
        self.req_bind = dict(pst.bind)
        # the binding sites: where a req: puts them, else at each strand's start
        for k in (0, 1):
            ast.bind[k] = pst.bind[k] if pst.bind[k] is not None else 0
        if self.self_pair:
            # the self-complementary site's two halves: the partner binds at the E half, the executor at the R half
            # (ZP Step 26: they need not be next to each other). With no req: on the executor's binding place, the
            # R half follows the E half and the executor's place is inside the site, not an atom edge.
            eB = pst.bind[1] if pst.bind[1] is not None else 0
            if pst.bind[0] is not None:
                if pst.bind[0] < eB:
                    raise CompileError(f"{self.where}: a molecule binding itself: the executor's binding place "
                                       f"({strands[0]}.bind) must come after the partner's ({strands[1]}.bind), "
                                       "since smol makes the molecule whose alignment starts later the executor")
                ast.bind[0] = pst.bind[0]
            else:
                ast.bind[0] = None
            ast.bind[1] = eB
        self.bind_edge = dict(ast.bind)
        if self.bind_edge[1] != 0 and self.bind_edge[0] == 0 and not self.self_pair:
            # B binds inside: A's site must start at the same index, so it moves inside A's first atom
            self.notes.append(f"{strands[1]}'s binding site is inside it ({Z.edge_name(ast, 1, self.bind_edge[1])}), "
                              f"so {strands[0]}'s site is moved in by as much (binding must tie)")
            ast.bind[0] = None
            self.bind_edge[0] = None
        pending = None
        for s in steps[first + 1:]:
            kd = s["kind"]
            if kd == "move":
                kk, v = pst.place(s["p"], "move")
                pst.side[s["X"]] = kk
                pst.pos[s["X"]][kk] = v
            elif kd == "jump":
                Y = s["Y"]
                pst.side[s["X"]] = pst.side[Y]
                pst.pos[s["X"]][pst.side[Y]] = pst.pos[Y][pst.side[Y]]
            elif kd == "toggle":
                pst.side[s["X"]] ^= 1
            elif kd == "copy":
                c = Z.copy_start(pst, s)
                rs, r, ws, w, b = c["rs"], c["r"], c["ws"], c["w"], c["b"]
                why = "copy " + " + ".join(Z.aname(t) for t in c["C"])
                # R and W in the order that moves F least
                order = [("R", rs, r), ("W", ws, w)]
                if st_F_at(ast, ws, w) and not st_F_at(ast, rs, r):
                    order.reverse()
                for X, k, e in order:
                    self.place(ast, X, k, e, why)
                ac = Z.copy_start(ast, s)
                code_atom = getattr(self, "code_key", None)
                span_keys = [akey(t) for t in c["C"]]
                self_copy = (rs == 0 or self.self_pair) and \
                    any(self.canon(k_) == self.canon(self.code_atom_key(ast)) for k_ in span_keys)
                if b == len(pst.S[rs]) and not (ws == rs and w >= r):
                    kind = "loop"
                    self.emit("$=?>A", f"{why}: loop to the end of {strands[rs]}")
                elif self_copy:
                    kind = "tagloop"
                    last = c["C"][-1]
                    base = akey(last)
                    self.tagneed.setdefault(self.canon(base), set()).add("stop")
                    self.emit(("tagloop", self.canon(base)), f"{why}: loop until R reaches {aname_base(base)}'s end tag, "
                                                 f"then copy the tag (the span includes this code, so no fixed count)")
                else:
                    kind = "unroll"
                    self.emit(("unroll", span_keys), f"{why}: {'=' } repeated, once per symbol")
                pending = (c, ac, kind, s)
            elif kd == "sstr":
                if pending:
                    c, ac, kind, cs = pending
                    want = [list(map(tuple, x)) for x in s["strands"]]
                    T = pst.S[c["ws"]][c["w"]:]
                    j = next(j for j, ln in Z.copy_options(pst, c) if ln == want)
                    if 0 < j < len(T):
                        self.derived_eq.append(([akey(t) for t in c["C"]], [akey(t) for t in T[:j]], "="))
                    elif T and j == len(T):
                        self.derived_eq.append(([akey(t) for t in c["C"]], [akey(t) for t in T], ">="))
                    Z.copy_finish(pst, c, want, s)
                    fsave = (ast.side["F"], dict(ast.pos["F"]))
                    remap = remap_fn(ast, ac, j)
                    Z.copy_finish(ast, ac, want, s)
                    side, pos = fsave
                    ast.pos["F"] = {k: (remap(v) if k == ac["ws"] and isinstance(v, int) else v) for k, v in pos.items()}
                    ast.side["F"] = side
                    if kind in ("loop", "tagloop"):
                        ast.side["F"] = 0
                        ast.pos["F"][0] = "code"
                    pending = None
            elif kd == "cleave":
                fs = pst.side["F"]
                f = pst.resolve(fs, pst.pos["F"][fs], "F", s["line"])
                self.place_F(ast, fs, f, "cleave")
                self.emit("%", f"cleave {strands[fs]} at {Z.edge_name(pst, fs, f)}")
                Z.cleave(pst, s, [])
                Z.cleave(ast, s, [])
            elif kd == "skip":
                pass
        self.emit("}", "end of the reaction")
        self.final_line = pst.line()
        self.init_line = [list(map(tuple, x)) for x in steps[first]["strands"]]

    def code_atom_key(self, st):
        """The atom the code is in: the one starting at A's binding site (or A's first atom)."""
        e = self.bind_edge.get(0) or 0
        if self.self_pair and self.bind_edge.get(0) is None:
            e = self.bind_edge.get(1) or 0           # X ⋗ X: the code follows the site's two halves
        S = self.init_atoms(0)
        return akey(S[min(e, len(S) - 1)])

    def init_atoms(self, k):
        steps = self.sg["steps"]
        first = next(j for j, s in enumerate(steps) if s["kind"] == "sstr")
        return [tuple(a) for a in steps[first]["strands"][k]]


def st_F_at(st, k, e):
    return st.side["F"] == k and Stage.is_at(st, "F", k, e)


def remap_fn(st, c, j):
    ws, w, Cn = c["ws"], c["w"], c["Cn"]
    T = st.S[ws][w:]
    old_end = w + j

    def f(v):
        if v <= w:
            return v
        if v >= old_end and (j < len(T) or v > old_end):
            return v - j + len(Cn)
        return None
    return f


def with_tag(why, tag):
    """ZP Step 25 (Susan): a search's explanation names its target, the complement of its template."""
    return why.replace("'s end tag", f"'s end tag {tag}", 1)


# ---------------------------------------------------------------- layout: atoms -> strings, code -> text
class Layout:
    def __init__(self, stage, tag_len=3, fill=3, reps=1):
        self.st, self.tag_len, self.reps = stage, tag_len, reps
        self.atoms = {k: stage.init_atoms(k) for k in (0, 1)}
        keys = [akey(a) for k in (0, 1) for a in self.atoms[k]]
        tl = tags(len(stage.tagneed), tag_len)
        self.tag = {b: tl[i] for i, b in enumerate(sorted(stage.tagneed, key=keys.index))}
        self.fill = {akey(a): fill for k in (0, 1) for a in self.atoms[k]}
        self.code_key = stage.code_atom_key(None)
        self.pad = 0
        self._solve()

    def bind_atom(self, k):
        e = self.st.bind_edge[k]
        if e is None:
            return None
        return akey(self.atoms[k][e]) if e < len(self.atoms[k]) else None

    def atom_text(self, key):
        parts = []
        k_of = {akey(a): k for k in (0, 1) for a in self.atoms[k]}
        k = k_of[key]
        if key == self.code_key and self.st.bind_edge[0] is None:
            parts.append(("fill", filler(7, self.pad)))
        if self.bind_atom(k) == key or (k == 0 and key == self.code_key and self.st.bind_edge[0] is None):
            parts.append(("bind", BIND) if k == 0 else ("bindc", comp(BIND)))
        if key == self.code_key:
            parts.append(("code", self.code))
        parts.append(("fill", filler(list(self.fill).index(key), self.fill[key])))
        if key in self.tag:
            parts.append(("tag", self.tag[key]))
        return parts

    def length(self, key):
        return sum(len(p[1]) for p in self.atom_text(key))

    def render_code(self):
        out = []
        for op, why in self.st.ops:
            if isinstance(op, str):
                txt = op
            elif op[0] == "search":
                txt = "$" + comp(self.tag[op[1]])
                why = with_tag(why, self.tag[op[1]])
            elif op[0] == "null":
                txt = "$" + NULL_LABEL
            elif op[0] == "unroll":
                txt = "=" * sum(self.length(k) for k in op[1])
            elif op[0] == "tagloop":
                t = self.tag[op[1]]
                txt = "$=" + ("?" + comp(t) + ">A") * self.reps + "=" * len(t)
                why = with_tag(why, t)
            out.append((txt, why))
        return out

    def _solve(self):
        self.code = ""
        for _ in range(200):
            ops = self.render_code()
            code = "".join(t for t, _ in ops)
            changed = code != self.code
            self.code = code
            # binding must tie: A's site index = B's
            if self.st.bind_edge[0] is None:
                e = self.st.bind_edge[1]
                ib = sum(self.length(akey(a)) for a in self.atoms[1][:e])
                self.pad = ib
            bad = False
            for lhs, rhs, rel in self.st.derived_eq:
                L = sum(self.length(k) for k in lhs)
                R = sum(self.length(k) for k in rhs)
                if (rel == "=" and L != R) or (rel == ">=" and L < R):
                    bad = True
                    small, big = (lhs, rhs) if L < R else (rhs, lhs)
                    if rel == ">=" and L < R:
                        small = lhs
                    cand = [k for k in small if k != self.code_key] or small
                    self.fill[cand[-1]] += abs(L - R)
                    break
            if not changed and not bad:
                self.ops = ops
                return
        raise CompileError("the subunit lengths could not be made to satisfy the copies' length conditions "
                           "(they depend on the code's own length)")

    def strand(self, atoms):
        return "".join(p[1] for a in atoms for p in self.atom_text(akey(a)))

    def strands(self):
        return {self.st.strands[k]: self.strand(self.atoms[k]) for k in (0, 1)}

    def expected(self):
        fl = self.st.final_line
        return [self.strand(x) for x in fl]


class SelfLayout(Layout):
    """ZP Step 26: the layout of an X ⋗ X stage. Both strands are the same string, so atoms (X, i) and (X', i) have
    one text. The self-complementary site: the partner binds at its E half (at X'.bind) and the executor at its
    R half (at X.bind, after it); with no req: on X.bind the halves are together; if the two places are the same
    atom edge, the strands bind at the same index and the site is SELF_SAME."""

    def __init__(self, stage, tag_len=3, fill=3, reps=1):
        self.st, self.tag_len, self.reps = stage, tag_len, reps
        self.atoms = {k: stage.init_atoms(k) for k in (0, 1)}
        self.keys0 = [akey(a) for a in self.atoms[0]]
        if [a[1] for a in self.atoms[0]] != [a[1] for a in self.atoms[1]]:
            raise CompileError(f"{stage.where}: the two strands are the same molecule, so they must be divided into "
                               "the same subunits")
        tl = tags(len(stage.tagneed), tag_len)
        self.tag = {b: tl[i] for i, b in enumerate(sorted(stage.tagneed, key=self.keys0.index))}
        self.fill = {k: fill for k in self.keys0}
        self.code_key = stage.canon(stage.code_atom_key(None))
        self.eB, self.eA = stage.bind_edge[1] or 0, stage.bind_edge[0]
        self.pad = 0
        self._solve()

    def atom_text(self, key):
        ck = self.st.canon(key)
        j = self.keys0.index(ck)
        h = len(SELF_BIND) // 2
        parts = []
        if self.eA is None and j == self.eB:
            parts += [("bind", SELF_BIND[:h]), ("bindc", SELF_BIND[h:])]
        elif self.eA == self.eB and j == self.eB:
            parts.append(("bind", SELF_SAME))
        else:
            if j == self.eB:
                parts.append(("bind", SELF_BIND[:h]))
            if j == self.eA:
                parts.append(("bindc", SELF_BIND[h:]))
        if ck == self.code_key:
            parts.append(("code", self.code))
        parts.append(("fill", filler(j, self.fill[ck])))
        if ck in self.tag:
            parts.append(("tag", self.tag[ck]))
        return parts

    def _solve(self):
        fill = self.fill

        class _Canon(dict):
            pass
        self.fill = _Canon(fill)
        canon = self.st.canon
        orig_set = dict.__setitem__
        orig_get = dict.__getitem__
        self.fill.__class__.__getitem__ = lambda d, k: orig_get(d, canon(k))
        self.fill.__class__.__setitem__ = lambda d, k, v: orig_set(d, canon(k), v)
        Layout._solve(self)


def compile_self(defs, name, e, tag_len=3):
    """A table whose only entry is X ⋗ X: compiled like a definition, with both strands the same molecule."""
    x = e["x"]
    ch = e["chain"][-1]
    if ch["kind"] == "use":
        sg, params = _stage_of(ch["name"], defs)
        sg = rename_stage(sg, dict(zip(params, [x, x + "'"])))
    else:
        sg = rename_stage(ch, {"A": x, "B": x + "'"})
    st = Stage(sg, [x, x + "'"], f"{x} ⋗ {x}", tag_len, self_pair=True)
    loops = any(not isinstance(op, str) and op[0] == "tagloop" for op, _ in st.ops)
    for reps in range(1, MAX_REPS + 1 if loops else 2):
        lay = SelfLayout(st, tag_len, reps=reps)
        m = lay.strand(lay.atoms[0])
        chk = check_run(m, m, lay.expected(), same=True)
        if chk["prob"] >= TARGET:
            break
    notes = [f"{x} ⋗ {x}: in the code's explanations, {x}' is the partner, the other copy of {x}; "
             + ("the strands bind at the same index (the site ???????? is self-complementary opcodes), so the "
                "initiator executes" if lay.eA == lay.eB else
                f"{x}'s self-complementary site binds it at an offset, so either one may execute")]
    if loops:
        notes.append(f"a copy includes the code, so it stops at a tag, with the test repeated {reps} times; the "
                     f"chance of an exact result is {chk['prob']:.4f}")
    return dict(name=name, kind="table", molecules={x: m},
                parts={x: [dict(atom=Z.aname(a), parts=lay.atom_text(akey(a))) for a in lay.atoms[0]]},
                code={x: [dict(text=t, why=w) for t, w in lay.ops]},
                tags={f"{x}:{aname_base(k)}": v for k, v in lay.tag.items()},
                checks={f"{x} ⋗ {x}": chk}, notes=notes, reps=reps if loops else 0)


# ---------------------------------------------------------------- one definition or a table
def _stage_of(name, defs, strands=None):
    d = defs[name]
    if d["kind"] != "def":
        raise CompileError(f"{name} is a table, not a definition")
    sg = d["chain"][-1]
    params = d["params"] or ["A", "B"]
    if sg["kind"] == "use":
        sub = defs.get(sg["name"])
        if not sub:
            raise CompileError(f"{name} uses {sg['name']}, which is not defined")
        args = sg["args"] or (sub["params"] or ["A", "B"])
        inner, inner_params = _stage_of(sg["name"], defs)
        # rename the used definition's strands to the arguments
        ren = dict(zip(inner_params, args))
        return rename_stage(inner, ren), [ren.get(p, p) for p in inner_params]
    return sg, params


def rename_stage(sg, ren):
    def ra(a):
        return (ren.get(a[0], a[0]), a[1], a[2])

    def rp(p):
        return dict(p, atom=ra(p["atom"]))

    def rs(s):
        s = dict(s)
        if s["kind"] == "sstr":
            s["strands"] = [[ra(tuple(a)) for a in x] for x in s["strands"]]
        if "p" in s and s["p"]:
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


def compile_def(text, name, tag_len=3):
    defs = {d["name"]: d for d in Z.parse(text)}
    if name not in defs:
        raise CompileError(f"no definition {name}")
    if defs[name]["kind"] == "table":
        return compile_table(defs, name, tag_len)
    sg, strands = _stage_of(name, defs)
    st = Stage(sg, strands, name, tag_len)
    loops = any(not isinstance(op, str) and op[0] == "tagloop" for op, _ in st.ops)
    for reps in range(1, MAX_REPS + 1 if loops else 2):
        lay = Layout(st, tag_len, reps=reps)
        chk = check_run(lay.strand(lay.atoms[0]), lay.strand(lay.atoms[1]), lay.expected())
        if chk["prob"] >= TARGET:
            break
    res = dict(name=name, kind="definition", strands=strands, molecules=lay.strands(),
               code=[dict(text=t, why=w) for t, w in lay.ops], codetext=lay.code,
               parts={st.strands[k]: [dict(atom=Z.aname(a), parts=lay.atom_text(akey(a))) for a in lay.atoms[k]]
                      for k in (0, 1)},
               tags={aname_base(k): v for k, v in lay.tag.items()}, notes=st.notes,
               expected=lay.expected(), executor=strands[0])
    res["check"] = chk
    res["reps"] = reps if loops else 0
    if loops:
        res["notes"].append(f"a copy includes this code, so it stops at a tag; smol's ? test can pass a few symbols "
                            f"early, so the code repeats it {reps} times; the chance the whole reaction copies exactly "
                            f"is {chk['prob']:.4f}")
    return res


def outcome(r):
    act, pas = r.final()
    return (r.x_active, act, pas, tuple(r.products))


def exact_prob(x, y, want, prune=1e-12, cap=50000):
    """The chance the reaction gives `want` (an outcome()): every branch of its stochastic tests is followed, and
    branches that reach the same machine state are merged (a loop's test failing, or passing and then a repeat
    failing, both go back round the loop). Branches below `prune` are dropped. -> (p, mass dropped, states run)."""
    states = {None: [1.0, Run(x, y, explore=True)]}
    states = {states[None][1].key(): states[None]}
    good, lost, runs = 0.0, 0.0, 0
    while states:
        k = min(states, key=lambda q: states[q][1].steps)
        w, r = states.pop(k)
        runs += 1
        if runs > cap:
            lost += w + sum(v[0] for v in states.values())
            break
        try:
            r._go(r.maxsteps)
        except _Branch as b:
            for out, q in ((True, b.p), (False, 1 - b.p)):
                wq = w * q
                if wq < prune:
                    lost += wq
                    continue
                c = r.clone(out)
                kk = c.key()
                if kk in states:
                    states[kk][0] += wq
                else:
                    states[kk] = [wq, c]
            continue
        if outcome(r) == want:
            good += w
    return good, lost, runs


def check_run(x, y, expected, same=False):
    """Run x initiating with y in the Python port and compare with the plan's final line. same: x and y are the
    same molecule, so it does not matter which of them executes."""
    r = Run(x, y)
    act, pas = r.final()
    want_a = expected[0] or "-"
    want_p = expected[1] or "-"
    got = dict(active="x" if r.x_active else "y", final=[act, pas], products=r.products, end=r.end,
               steps=r.steps, prob=r.prob, bind=r.bind, align=list(r.align[1:]), events=r.events[:20])
    ok = (r.x_active or same) and act == want_a and pas == want_p and r.products == expected[2:]
    if r.taken:                           # stochastic: the exact chance of the planned outcome
        good, lost, runs = exact_prob(x, y, (r.x_active if same else True, want_a, want_p, tuple(expected[2:])))
        got.update(prob=good, unexplored=lost, branches=runs)
    got.update(ok=ok, want=dict(final=[want_a, want_p], products=expected[2:]))
    return got


def compile_table(defs, name, tag_len=3):
    """A table: each X ⋗ Y entry is compiled with X executing. A molecule may execute in only one entry (one
    binding site and one code block per molecule), and at most one of its roles may divide it into atoms."""
    t = defs[name]
    entries = [e for e in t["entries"] if e["op"] == "⋗"]
    if len(entries) == 1 and entries[0]["x"] == entries[0]["y"]:
        return compile_self(defs, name, entries[0], tag_len)
    execs = {}
    for e in entries:
        if e["x"] in execs:
            raise CompileError(f"table {name}: {e['x']} executes in two entries; one code block per molecule is "
                               "all this compiler supports")
        execs[e["x"]] = e
    mols = sorted({m for e in entries for m in (e["x"], e["y"])})
    # compile each entry's stage with the entry's molecules as strand names
    stages = {}
    for e in entries:
        ch = e["chain"][-1]
        same = e["x"] == e["y"]
        y2 = e["y"] + "'" if same else e["y"]       # X ⋗ X: the partner strand is named X' inside the compiler
        if ch["kind"] == "use":
            sg, params = _stage_of(ch["name"], defs)
            sg = rename_stage(sg, dict(zip(params, [e["x"], y2])))
        else:
            sg = rename_stage(ch, {"A": e["x"], "B": y2})
        stages[(e["x"], e["y"])] = Stage(sg, [e["x"], y2], f"{e['x']} ⋗ {e['y']}", tag_len, self_pair=same)
    # each molecule's atoms: the role that divides it (if any)
    roles = {m: [] for m in mols}
    for (x, y), st in stages.items():
        roles[x].append((st, 0))
        roles[y].append((st, 1))
    if any(x == y for x, y in stages) and len(stages) > 1:
        raise CompileError(f"table {name}: a molecule that reacts with itself must be the table's only entry "
                           "(its binding site binds itself); not supported with other entries yet")
    master = {}
    for m in mols:
        divided = [(st, k) for st, k in roles[m] if len(st.init_atoms(k)) > 1]
        if len(divided) == 2 and divided[0][0] is divided[1][0] and divided[0][0].self_pair and \
                [a[1] for a in divided[0][0].init_atoms(0)] == [a[1] for a in divided[0][0].init_atoms(1)]:
            divided = divided[:1]                # X ⋗ X with the same division of both strands
        if len(divided) > 1:
            raise CompileError(f"table {name}: {m} is divided into subunits in two roles; not supported")
        st, k = divided[0] if divided else roles[m][0]
        master[m] = [a for a in st.init_atoms(k)]
    # assemble: binding site at each molecule's start (sites tie), code after it, tags at the atom ends the roles
    # need (an undivided role's strand end is the molecule's end)
    tag_need = []
    for (x, y), st in stages.items():
        for base in st.tagneed:
            m = base[0]
            whole = len(st.init_atoms(0 if m == x else 1)) == 1
            m = m.rstrip("'")
            tag_need.append((m, ("END",) if whole else (m, base[1])))
    tl = tags(len(set(tag_need)), tag_len)
    tagstr = {}
    for i, key in enumerate(sorted(set(tag_need), key=str)):
        tagstr[key] = tl[i]
    for st in stages.values():
        for (m_, key_) in []:
            pass
    codes = {}
    selfsite = {}
    for (x, y), st in stages.items():
        if x == y:
            selfsite[x] = (st.bind_edge[1], st.bind_edge[0])       # (E half's atom, R half's atom or None)
            continue
        if any(v is not None and v != 0 for v in st.bind_edge.values()):
            raise CompileError(f"table {name}: {x} ⋗ {y} needs a binding site inside a molecule; not supported")
    pairs = BIND
    sites = {}
    for i, m in enumerate(mols):
        pass
    # the sites: every executor's site is BIND and every other molecule's its complement; a molecule that both
    # executes and is executed on must tie with its partners, so the table's molecules alternate E/R sites
    side = {}
    for (x, y) in stages:
        side.setdefault(x, 0)
        if x == y:
            continue
        side.setdefault(y, 1 - side[x])
        if side[y] == side[x]:
            raise CompileError(f"table {name}: {x} and {y} would need the same binding site; not supported")
    for m in mols:
        sites[m] = BIND if side[m] == 0 else comp(BIND)
    for (x, y) in stages:
        if x == y:
            sites[x] = SELF_BIND

    def mol_parts(m, code):
        atoms = master[m]
        out = []
        for j, a in enumerate(atoms):
            p = []
            h = len(SELF_BIND) // 2
            if m in selfsite:
                eB, eA = selfsite[m]
                if j == eB:                       # ZP Step 25: the site and its complement in their own colours
                    p.append(("bind", SELF_BIND[:h]))
                    if eA is None:
                        p.append(("bindc", SELF_BIND[h:]))
                        if code:
                            p.append(("code", code))
                if eA is not None and j == eA:
                    p.append(("bindc", SELF_BIND[h:]))
                    if code:
                        p.append(("code", code))
            elif j == 0:
                if False:
                    pass
                else:
                    p.append(("bind", sites[m]) if sites[m] == BIND else ("bindc", sites[m]))
                if code:
                    p.append(("code", code))
            p.append(("fill", filler(j + 3 * mols.index(m), 3)))
            last = j == len(atoms) - 1
            for (mm, key), tg in tagstr.items():
                if mm == m and ((key == ("END",) and last) or (key != ("END",) and key == akey(a))):
                    p.append(("tag", tg))
            out.append((a, p))
        return out

    def label_for(st, base):
        m = base[0]
        whole = len(st.init_atoms(0 if m == st.strands[0] else 1)) == 1
        return comp(tagstr[(m.rstrip("'"), ("END",) if whole else base)])

    for (x, y), st in stages.items():
        txt = []
        for op, why in st.ops:
            if isinstance(op, str):
                txt.append((op, why))
            elif op[0] == "search":
                lab = label_for(st, op[1])
                txt.append(("$" + lab, with_tag(why, comp(lab))))
            elif op[0] == "null":
                txt.append(("$" + NULL_LABEL, why))
            else:
                raise CompileError(f"table {name}: {x} ⋗ {y} needs a copy that is not a loop to a strand's end; "
                                   "not supported in tables yet")
        codes[x] = txt
    molecules, parts = {}, {}
    for m in mols:
        code = "".join(t for t, _ in codes.get(m, []))
        mp = mol_parts(m, code)
        parts[m] = [dict(atom=Z.aname(a), parts=p) for a, p in mp]
        molecules[m] = "".join(s for _, p in mp for _, s in p)
    checks = {}
    for (x, y), st in stages.items():
        # the expected final line, from the plan, with each atom's text from the molecules
        atext = {}
        for m in dict.fromkeys((x, y)):
            for a, p in mol_parts(m, "".join(t for t, _ in codes.get(m, []))):
                atext[akey(a)] = "".join(s for _, s in p)
            atext[(m, None)] = molecules[m]
            atext[(m + "'", None)] = molecules[m]
            for a, p in mol_parts(m, "".join(t for t, _ in codes.get(m, []))):
                atext.setdefault((m + "'", a[1]), "".join(s for _, s in p))
        exp = ["".join(atext.get(akey(a), atext.get((a[0], None), "")) for a in ln) for ln in st.final_line]
        checks[f"{x} ⋗ {y}"] = check_run(molecules[x], molecules[y], exp, same=x == y)
    return dict(name=name, kind="table", molecules=molecules, parts=parts,
                code={m: [dict(text=t, why=w) for t, w in c] for m, c in codes.items()},
                tags={f"{m}:{'end' if k == ('END',) else aname_base(k)}": v for (m, k), v in tagstr.items()},
                checks=checks, notes=[f"{x} ⋗ {x}: in the code's explanations, {x}' is the partner, the other copy of "
                                      f"{x}; {x}'s self-complementary site binds it at an offset, so either one may "
                                      "execute" for (x, y) in stages if x == y])


def smol_pairs(molecules):
    """The strands as a smol-react PAIRS file."""
    return "".join(f"R {m} {s}\n" for m, s in molecules.items())


# ---------------------------------------------------------------- the web app's interface
def web_compile(text, name):
    """For the web editor's ZymeCode tab: the compiled strands of definition or table `name`, as JSON, with the
    same shape for both: molecules, parts, codes (molecule -> ops), entries (one per X ⋗ Y, with the check)."""
    try:
        r = compile_def(text, name)
        r["ok"] = True
        r["pairs"] = smol_pairs(r["molecules"])
        if r["kind"] == "definition":
            x, y = r["strands"]
            r["codes"] = {x: r["code"]}
            r["entries"] = [dict(r["check"], entry=f"{x} ⋗ {y}")]
        else:
            r["codes"] = r["code"]
            r["entries"] = [dict(v, entry=k) for k, v in r["checks"].items()]
    except CompileError as e:
        r = dict(ok=False, error=str(e))
    except Z.Issue as e:
        r = dict(ok=False, error="the plan does not check: " + e.msg)
    except Exception as e:                       # a plan the compiler does not handle: say so, do not stop the page
        r = dict(ok=False, error=f"the compiler cannot handle this plan ({type(e).__name__}: {e})")
    r["version"] = VERSION
    return json.dumps(r, ensure_ascii=False)


if __name__ == "__main__":
    src = open(sys.argv[1], encoding="utf-8").read()
    r = compile_def(src, sys.argv[2])
    print(json.dumps(r, indent=1, ensure_ascii=False))
