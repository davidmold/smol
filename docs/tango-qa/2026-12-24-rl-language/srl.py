#!/usr/bin/env python3
"""Step 5 (Susan Stepney, 24 Dec 2026; exploratory). SRL, a small reaction language for Stringmol, built on the
step 4 primitives wr and cut. This module has the parser, an interpreter (run a program from the binding state)
and a matcher (check a program against a smol-react --steptrace trace). Language definition: the step 5 page
(smol-pages/docs/tango-qa/2026-12-24-rl-language/) and srl_programs.txt.

ASCII syntax (W is the pointer, $W$ the string written):
  prog  ::= stmt (';' stmt)*                      comments: '--' to end of line; 'def name(p, ...) = prog' macros
  stmt  ::= 'wr(' cons ')' | 'cut(' cons ')' | '{' move (';' move)* '}' | name '(' args ')'
  cons  ::= [con (',' con)*]
  con   ::= 'S_'X '=' k            X in {R, W, F}, k in {A, B}: X is on strand k (identity, not content)
          | X rel pos              rel in {=, <, <=, >, >=};  'X = _': X where the previous statement left it
          | '$W$' '=' str          the symbols written (in vitro = the symbols read)
  move  ::= 'toggle' X | X ':=' Y | 'F' ':=' 'I' | X ':=' pos
  pos   ::= term (('+'|'-') term)*
  term  ::= NUM | '|' str '|' | X | '_' | VAR | 'after(' TAG ')'
  str   ::= atom+ ;  atom ::= (k | 'S_'X) [ '[' [pos] '..' [pos] ')' ]
Strands: A is strand 1 (the executing molecule's own), B strand 0 (the partner's); as strings A and B are their
contents before the reaction. S_X is X's strand (current content); X is X's position on it.
"""
import re

MAXLEN = 2000
PTRS = "RWF"
SIDE = {"A": 1, "B": 0}


class RLError(Exception):
    pass


# ----------------------------------------------------------------------------------------------- parsing
TOK = re.compile(r"\s*(?:(--[^\n]*)|(\$W\$)|(S_[RWF])|(:=|<=|>=|\.\.|[(){}\[\];,=<>+\-|_])|(\d+)|([A-Za-z][A-Za-z0-9_]*))")


def tokens(src):
    out, i = [], 0
    while i < len(src):
        m = TOK.match(src, i)
        if not m or m.end() == i:
            if src[i:].strip() == "":
                break
            raise RLError(f"cannot read {src[i:i + 20]!r}")
        i = m.end()
        if m.group(1):
            continue
        for g, kind in ((2, "WS"), (3, "SX"), (4, "op"), (5, "num"), (6, "id")):
            if m.group(g):
                out.append((kind, m.group(g)))
                break
    return out


class Parser:
    def __init__(self, src, macros=None):
        self.t = tokens(src)
        self.i = 0
        self.macros = macros if macros is not None else {}

    def peek(self, k=0):
        return self.t[self.i + k] if self.i + k < len(self.t) else (None, None)

    def take(self, val=None):
        tok = self.peek()
        if val is not None and tok[1] != val:
            raise RLError(f"expected {val!r}, got {tok[1]!r}")
        self.i += 1
        return tok

    def program(self):
        st = [self.stmt()]
        while self.peek()[1] == ";":
            self.take(";")
            st.append(self.stmt())
        return [s for s in st if s is not None]

    def stmt(self):
        k, v = self.peek()
        if v in ("wr", "cut"):
            self.take()
            self.take("(")
            cons = []
            if self.peek()[1] != ")":
                cons.append(self.con())
                while self.peek()[1] == ",":
                    self.take(",")
                    cons.append(self.con())
            self.take(")")
            return (v, cons)
        if v == "{":
            self.take("{")
            mv = []
            if self.peek()[1] != "}":
                mv.append(self.move())
                while self.peek()[1] == ";":
                    self.take(";")
                    mv.append(self.move())
            self.take("}")
            return ("moves", mv)
        if k == "id" and v in self.macros:
            self.take()
            args = []
            if self.peek()[1] == "(":
                self.take("(")
                while self.peek()[1] != ")":
                    args.append(self.take()[1])
                    if self.peek()[1] == ",":
                        self.take(",")
                self.take(")")
            params, body = self.macros[v]
            if len(args) != len(params):
                raise RLError(f"{v} takes {len(params)} arguments")
            text = body
            for p, a in zip(params, args):
                text = re.sub(rf"\b{p}\b", a, text)
            sub = Parser(text, self.macros).program()
            return ("seq", sub)
        raise RLError(f"unexpected {v!r}")

    def con(self):
        k, v = self.peek()
        if k == "SX":
            self.take()
            self.take("=")
            s = self.take()[1]
            if s not in SIDE:
                raise RLError("S_X = A or B")
            return ("side", v[2], s)
        if k == "WS":
            self.take()
            self.take("=")
            return ("str", self.strexp())
        if v in PTRS:
            self.take()
            rel = self.take()[1]
            if rel not in ("=", "<", "<=", ">", ">="):
                raise RLError(f"bad relation {rel}")
            if self.peek()[1] == "_":
                self.take()
                return ("same", v)
            if rel == "=" and self.peek()[0] == "id" and self.peek()[1] not in PTRS + "AB" \
                    and self.peek()[1] != "after" and self.peek(1)[1] in (",", ")"):
                return ("bind", v, self.take()[1])
            return ("rel", v, rel, self.pos())
        raise RLError(f"bad constraint at {v!r}")

    def move(self):
        k, v = self.peek()
        if v == "toggle":
            self.take()
            x = self.take()[1]
            return ("toggle", x)
        if v in PTRS:
            self.take()
            self.take(":=")
            k2, v2 = self.peek()
            if v2 == "I":
                self.take()
                return ("toI", v)
            if v2 in PTRS and self.peek(1)[1] in (";", "}"):
                self.take()
                return ("to", v, v2)
            return ("set", v, self.pos())
        raise RLError(f"bad move at {v!r}")

    def pos(self):
        terms = [(1, self.term())]
        while self.peek()[1] in ("+", "-"):
            sg = 1 if self.take()[1] == "+" else -1
            terms.append((sg, self.term()))
        return ("sum", terms)

    def term(self):
        k, v = self.peek()
        if k == "num":
            self.take()
            return ("num", int(v))
        if v == "|":
            self.take()
            s = self.strexp()
            self.take("|")
            return ("len", s)
        if v == "_":
            self.take()
            return ("prev",)
        if v == "after":
            self.take()
            self.take("(")
            tag = self.take()[1]
            self.take(")")
            return ("after", tag)
        if v in PTRS:
            self.take()
            return ("ptr", v)
        if k == "id":
            self.take()
            return ("var", v)
        raise RLError(f"bad position term {v!r}")

    def strexp(self):
        atoms = []
        while True:
            k, v = self.peek()
            if k == "SX":
                self.take()
                base = ("S", v[2])
            elif k == "id" and re.fullmatch(r"[AB]+", v):
                self.take()
                bases = [("strand", c) for c in v]
                for b in bases[:-1]:
                    atoms.append((b, None, None))
                base = bases[-1]
            else:
                break
            lo = hi = None
            if self.peek()[1] == "[":
                self.take("[")
                if self.peek()[1] != "..":
                    lo = self.pos()
                self.take("..")
                if self.peek()[1] != ")":
                    hi = self.pos()
                self.take(")")
            atoms.append((base, lo, hi))
        if not atoms:
            raise RLError("empty string expression")
        return atoms


def load(text):
    """Parse a programs file: 'def name(params) = body' macros and 'name: program' entries (lines ending in
    '\\' continue). Returns (macros, {name: (source, ast)})."""
    macros, progs, buf = {}, {}, ""
    lines = []
    for ln in text.splitlines():
        ln = re.sub(r"--.*", "", ln).rstrip()
        if buf:
            buf += " " + ln.strip()
        else:
            buf = ln
        if buf.endswith("\\"):
            buf = buf[:-1]
            continue
        if buf.strip():
            lines.append(buf.strip())
        buf = ""
    for ln in lines:
        m = re.match(r"def\s+(\w+)\s*(?:\(([^)]*)\))?\s*=\s*(.*)", ln)
        if m:
            params = [p.strip() for p in (m.group(2) or "").split(",") if p.strip()]
            macros[m.group(1)] = (params, m.group(3))
            continue
        m = re.match(r"([\w.\-]+)\s*:\s*(.*)", ln)
        if not m:
            raise RLError(f"cannot read line {ln!r}")
        progs[m.group(1)] = (m.group(2), flatten(Parser(m.group(2), macros).program()))
    return macros, progs


def flatten(st):
    out = []
    for s in st:
        if s[0] == "seq":
            out.extend(flatten(s[1]))
        else:
            out.append(s)
    # adjacent move blocks compose
    res = []
    for s in out:
        if res and s[0] == "moves" and res[-1][0] == "moves":
            res[-1] = ("moves", res[-1][1] + s[1])
        else:
            res.append(s)
    return res


# ----------------------------------------------------------------------------------------------- state
class State:
    """Strands S[1], S[0]; per pointer X in R W F: side[X] and pos[X][side]; I's side (I's position is not
    modelled: the language abstracts control); pins from POINTERS (None = toggleable)."""

    def __init__(self, A, B, a, b, pins, s_I):
        self.S = {1: A, 0: B}
        self.init = {1: A, 0: B}
        self.pos = {X: {1: a, 0: b} for X in PTRS}
        self.side = {X: (pins[X] if pins[X] is not None else 1) for X in PTRS}
        self.pins, self.s_I = pins, s_I
        self.L = []
        self.dead = False

    def copy(self):
        s = State.__new__(State)
        s.S, s.init = dict(self.S), self.init
        s.pos = {X: dict(v) for X, v in self.pos.items()}
        s.side = dict(self.side)
        s.pins, s.s_I, s.L, s.dead = self.pins, self.s_I, list(self.L), self.dead
        return s

    def at(self, X):
        return self.pos[X][self.side[X]]

    def key(self, X):
        return (self.side[X], self.at(X))


def after(tag, s, start=0):
    """The position just after the first occurrence of tag in s at or after start."""
    i = s.find(tag, start)
    if i < 0:
        raise RLError(f"after({tag}): not found")
    return i + len(tag)


def eval_pos(e, st, env, prev, ctx_strand=None, ctx_ptr=None, ctx_from=0):
    tot = 0
    for sg, t in e[1]:
        k = t[0]
        if k == "num":
            v = t[1]
        elif k == "len":
            v = len(eval_str(t[1], st, env, prev))
        elif k == "ptr":
            v = st.at(t[1])
            if v is None:
                raise RLError(f"{t[1]} has no known position")
        elif k == "var":
            if t[1] not in env:
                raise RLError(f"variable {t[1]} unbound")
            v = env[t[1]]
        elif k == "after":
            side = ctx_strand if ctx_strand is not None else st.side[ctx_ptr or "F"]
            v = after(t[1], st.S[side], ctx_from)
        elif k == "prev":
            raise RLError("'_' only as 'X = _'")
        tot += sg * v
    return tot


def atom_side(base, st):
    return SIDE[base[1]] if base[0] == "strand" else st.side[base[1]]


def eval_str(atoms, st, env, prev):
    out = ""
    for base, lo, hi in atoms:
        sd = atom_side(base, st)
        src = st.init[sd] if base[0] == "strand" else st.S[sd]
        a = 0 if lo is None else eval_pos(lo, st, env, prev, ctx_strand=sd)
        b = len(src) if hi is None else eval_pos(hi, st, env, prev, ctx_strand=sd, ctx_from=a)
        if not (0 <= a <= b <= len(src)):
            raise RLError(f"slice [{a}..{b}) outside a string of length {len(src)}")
        out += src[a:b]
    return out


def read_spec(atoms, st, env, prev):
    """A single-atom $W$ = k[lo..hi) also says where R reads: strand k from lo. Returns (side, lo, hi) or None."""
    if len(atoms) != 1:
        return None
    base, lo, hi = atoms[0]
    sd = atom_side(base, st)
    src = st.init[sd] if base[0] == "strand" else st.S[sd]
    a = 0 if lo is None else eval_pos(lo, st, env, prev, ctx_strand=sd)
    b = None if hi is None else eval_pos(hi, st, env, prev, ctx_strand=sd, ctx_from=a)
    if b is None and base[0] == "strand":
        b = len(src)
    return sd, a, b                               # b None: S_X[lo..), read until R reaches its strand's end


def apply_moves(st, moves, env):
    """The pointer moves of a {...} block, in order, with smol's POINTERS rules (docs/two_to_tango.md s.2):
    toggle of a fixed pointer does nothing; X := Y moves a fixed X only if Y is on X's strand; F := I (an empty
    search) leaves a fixed F on the other strand where it is."""
    st = st.copy()
    for m in moves:
        if m[0] == "toggle":
            X = m[1]
            if X in PTRS and st.pins[X] is None:
                st.side[X] ^= 1
        elif m[0] == "to":
            X, Y = m[1], m[2]
            if st.pins[X] is None or st.pins[X] == st.side[Y]:
                st.side[X] = st.side[Y]
                st.pos[X][st.side[X]] = st.at(Y)
        elif m[0] == "toI":
            X = m[1]
            if st.pins[X] is None or st.pins[X] == st.s_I:
                st.side[X] = st.s_I
                st.pos[X][st.s_I] = None          # I's position is not modelled
            else:
                # an empty search that cannot move a fixed F: the code's loop address is lost, and with it the
                # control flow SRL abstracts away (rule 4 of POINTERS); the program no longer describes the run
                raise RLError("control: F := I blocked by a fixed F (loop address lost)")
        elif m[0] == "set":
            X = m[1]
            st.pos[X][st.side[X]] = eval_pos(m[2], st, env, None, ctx_ptr=X)
    return st


def do_wr(st, n):
    """Copy n symbols (n None: until R reaches the end of its strand), one at a time as smol does, so an
    overlapping read sees symbols just written. A copy with R or W at MAXLEN ends the reaction. In vitro."""
    rs, ws = st.side["R"], st.side["W"]
    out = ""
    k = 0
    while (k < n) if n is not None else (st.at("R") < len(st.S[rs])):
        k += 1
        r, w = st.at("R"), st.at("W")
        if r >= MAXLEN or w >= MAXLEN:
            st.dead = "maxlen"
            break
        x = st.S[rs][r]
        s = st.S[ws]
        if w > len(s):
            raise RLError("write beyond the end")
        st.S[ws] = s[:w] + x + s[w + 1:]
        out += x
        st.pos["W"][ws] += 1
        st.pos["R"][rs] += 1
    return out


def do_cut(st):
    fs, f = st.side["F"], st.at("F")
    s = st.S[fs]
    if f is None:
        raise RLError("cut: F has no known position")
    if f >= len(s):
        return False
    st.L.append(s[f:])
    st.S[fs] = s[:f]
    for sd in (0, 1):
        n = len(st.S[sd])
        for X in PTRS:
            if st.pos[X][sd] is not None and st.pos[X][sd] > n:
                st.pos[X][sd] = n
    if not st.S[fs]:
        st.dead = True
    return True


def str_ok(atoms, pre, post, env, prev, written):
    """$W$ = t for a wr that wrote `written`. t is evaluated on the state at the wr's start, except a single S_R
    slice when W writes ahead of R on R's own strand (W > R): then R reads symbols this wr has itself written, and
    the slice is taken on the state after the wr (each position is written before it is read, and only once)."""
    if len(atoms) == 1 and atoms[0][0][0] == "S" and atoms[0][2] is None:
        # S_X[lo..): copy until R reaches the end of its strand (checked as the copy goes, like smol's '?' test),
        # or until MAXLEN ends the reaction
        sd = pre.side[atoms[0][0][1]]
        lo = 0 if atoms[0][1] is None else eval_pos(atoms[0][1], pre, env, prev, ctx_strand=sd)
        n = len(written)
        fin = post.S[sd]
        return fin[lo:lo + n] == written and (lo + n == len(fin) or lo + n >= MAXLEN or pre.at("W") + n >= MAXLEN)
    if len(atoms) == 1 and atoms[0][0][0] == "S" and pre.side["W"] == pre.side[atoms[0][0][1]] \
            and pre.at("W") > pre.at("R"):
        return eval_str(atoms, post_view(pre, post), env, prev) == written
    return eval_str(atoms, pre, env, prev) == written


def post_view(pre, post):
    """Post-write strands with the pre-write pointers (slice bounds refer to the start of the wr)."""
    v = pre.copy()
    v.S = dict(post.S)
    return v


def check_cons(cons, st, env, prev, kind, written=None, rstart=None, post=None):
    """Check an action's constraints on its start state st. prev: state at the end of the previous statement.
    written: for a wr, the symbols it wrote; rstart: (side, pos) of R at its start. Returns list of failures."""
    bad = []
    for c in cons:
        try:
            if c[0] == "side":
                if st.side[c[1]] != SIDE[c[2]]:
                    bad.append(f"S_{c[1]} = {c[2]}")
            elif c[0] == "same":
                if prev is None or st.key(c[1]) != prev.key(c[1]):
                    bad.append(f"{c[1]} = _")
            elif c[0] == "bind":
                v = st.at(c[1])
                if c[2] in env and env[c[2]] != v:
                    bad.append(f"{c[1]} = {c[2]}")
                env[c[2]] = v
            elif c[0] == "rel":
                v, e = st.at(c[1]), eval_pos(c[3], st, env, prev, ctx_ptr=c[1])
                ok = {"=": v == e, "<": v < e, "<=": v <= e, ">": v > e, ">=": v >= e}[c[2]]
                if not ok:
                    bad.append(f"{c[1]} {c[2]} {e} (is {v})")
            elif c[0] == "str":
                if kind != "wr":
                    bad.append("$W$ in a cut")
                    continue
                if written is not None and not str_ok(c[1], st, post or st, env, prev, written):
                    bad.append(f"$W$ differs from the {len(written)} symbols written")
                elif written is None:
                    eval_str(c[1], st, env, prev)
                rsp = read_spec(c[1], st, env, prev)
                if rsp and rstart is not None and (rsp[0], rsp[1]) != rstart:
                    bad.append(f"program reads from {rsp[0]}:{rsp[1]}, trace from {rstart[0]}:{rstart[1]}")
        except RLError as ex:
            bad.append(str(ex))
    return bad


# ----------------------------------------------------------------------------------------------- interpreter
def run(prog, A, B, a, b, pins, s_I):
    """Execute a program from the binding state. A constraint X = e (or S_X = k, or the read position given by
    $W$) sets the pointer when no {...} block comes before the action (the move is left unspecified); after a
    block it must agree with where the block put the pointer. Returns (final state, log of action start states)."""
    st = State(A, B, a, b, pins, s_I)
    env, prev, moved, log = {}, None, False, []
    for s in prog:
        if st.dead:
            raise RLError("statement after the reaction ended")
        if s[0] == "moves":
            st = apply_moves(st, s[1], env)
            moved = True
            continue
        kind, cons = s
        # placement from constraints
        for c in cons:
            if c[0] == "side":
                X, k = c[1], SIDE[c[2]]
                if st.side[X] != k:
                    if moved:
                        raise RLError(f"S_{X} = {c[2]} disagrees with the moves")
                    st.side[X] = k
            elif c[0] == "rel" and c[2] == "=":
                X = c[1]
                v = eval_pos(c[3], st, env, prev, ctx_ptr=X)
                if st.at(X) != v:
                    if moved and st.at(X) is not None:
                        raise RLError(f"{X} = {v} disagrees with the moves ({st.at(X)})")
                    st.pos[X][st.side[X]] = v
            elif c[0] == "bind" and c[2] in env:
                st.pos[c[1]][st.side[c[1]]] = env[c[2]]
        n = None
        if kind == "wr":
            for c in cons:
                if c[0] == "str":
                    rsp = read_spec(c[1], st, env, prev)
                    if rsp:
                        sd, lo, hi = rsp
                        if (st.side["R"], st.at("R")) != (sd, lo):
                            if moved:
                                raise RLError(f"R placement {sd}:{lo} disagrees with the moves")
                            st.side["R"] = sd
                            st.pos["R"][sd] = lo
                        n = None if hi is None else hi - lo
                    else:
                        n = len(eval_str(c[1], st, env, prev))
                    break
            else:
                raise RLError("wr without $W$ cannot be run")
        bad = check_cons([c for c in cons if c[0] != "str"], st, env, prev, kind)
        if bad:
            raise RLError(f"{kind}: " + "; ".join(bad))
        log.append((kind, {X: st.key(X) for X in PTRS}))
        if kind == "wr":
            pre = st.copy()
            w = do_wr(st, n)
            bad = check_cons([c for c in cons if c[0] == "str"], pre, env, prev, kind, written=w, post=st)
            if bad:
                raise RLError("wr: " + "; ".join(bad))
            if st.dead == "maxlen":
                log.append(("maxlen", {}))
                return st, log
        else:
            if not do_cut(st):
                log[-1] = ("nocut", log[-1][1])   # F at or past the end: smol does nothing (not an action)
        prev, moved = st.copy(), False
    return st, log


# ----------------------------------------------------------------------------------------------- traces
def trace_actions(A, B, rows, a, b):
    """Split a steptrace (rows: [step, op, Is, Ip, Rs, Rp, Ws, Wp, Fs, Fp, len1, len0], the state before each op)
    into actions with the step 4 rule: one wr = a maximal run of copies with W on one strand advancing by one
    and R on one strand advancing by one (copies that read nothing are skipped); cuts that change nothing are not
    actions. Each action carries a State at its start; strands are replayed from the copies and cuts."""
    S = {1: A, 0: B}
    mem = {X: {1: a, 0: b} for X in PTRS}
    acts = []
    cur = None
    for r in rows:
        op = r[1]
        sides = {"R": r[4], "W": r[6], "F": r[8]}
        posn = {"R": r[5], "W": r[7], "F": r[9]}
        for X in PTRS:
            mem[X][sides[X]] = posn[X]

        def snap():
            st = State.__new__(State)
            st.S, st.init = dict(S), {1: A, 0: B}
            st.pos = {X: dict(mem[X]) for X in PTRS}
            st.side = dict(sides)
            st.L, st.dead, st.pins, st.s_I = [], False, None, r[2]
            return st
        if op == "=":
            rs, rp, ws, wp = r[4], r[5], r[6], r[7]
            if rp >= MAXLEN or wp >= MAXLEN:
                acts.append(dict(kind="maxlen"))
                cur = None
                continue
            if rp >= len(S[rs]):
                continue                      # reads nothing
            x = S[rs][rp]
            if cur and cur["ws"] == ws and cur["wp"] + len(cur["w"]) == wp and cur["rs"] == rs \
                    and cur["rp"] + len(cur["w"]) == rp:
                cur["w"] += x
            else:
                cur = dict(kind="wr", ws=ws, wp=wp, rs=rs, rp=rp, w=x, start=snap())
                acts.append(cur)
            s = S[ws]
            S[ws] = s[:wp] + x + s[wp + 1:]
        elif op == "%":
            fs, fp = r[8], r[9]
            if fp < len(S[fs]):
                acts.append(dict(kind="cut", fs=fs, fp=fp, start=snap(), prod=S[fs][fp:]))
                S[fs] = S[fs][:fp]
                for sd in (0, 1):
                    for X in PTRS:
                        if mem[X][sd] > len(S[sd]):
                            mem[X][sd] = len(S[sd])
            cur = None
        else:
            if cur is not None and op not in "=":
                pass                          # other ops do not end a run; pointer jumps are caught above
    return acts, S


def end_state(act):
    """The state right after an action, by its semantics (in vitro)."""
    st = act["start"].copy()
    if act["kind"] == "wr":
        n = len(act["w"])
        ws, rs = act["ws"], act["rs"]
        s = st.S[ws]
        st.S[ws] = s[:act["wp"]] + act["w"] + s[act["wp"] + n:]
        st.pos["W"][ws] += n
        st.pos["R"][rs] += n
    else:
        fs, f = act["fs"], act["fp"]
        st.S[fs] = st.S[fs][:f]
        for sd in (0, 1):
            for X in PTRS:
                if st.pos[X][sd] is not None and st.pos[X][sd] > len(st.S[sd]):
                    st.pos[X][sd] = len(st.S[sd])
    return st


def match(prog, A, B, rows, a, b, pins):
    """Check a program against a trace. Returns (ok, list of problems). Rules: actions pair one to one with the
    trace's actions; an action's constraints hold on the trace's state at its start ('_' = the state the trace
    left at the end of the previous statement); a {...} block, applied to the trace's state after the previous
    action (binding state at the start), must give the next action's R and W (strand and position) exactly, and
    F as well when the next action is a cut (F's other moves are not checked: the code also uses F as a loop
    address)."""
    acts, _ = trace_actions(A, B, rows, a, b)
    if any(x["kind"] == "maxlen" for x in acts):
        return False, ["trace hits MAXLEN"]
    bind = State(A, B, a, b, pins, rows[0][2])
    prev_end, pending, env, probs = bind, None, {}, []
    k = 0
    for s in prog:
        if s[0] == "moves":
            try:
                pending = apply_moves(pending if pending is not None else prev_end, s[1], env)
            except RLError as ex:
                probs.append(f"moves: {ex}")
                pending = None
            continue
        if k >= len(acts):
            probs.append(f"program has more actions than the trace ({len(acts)})")
            break
        act = acts[k]
        k += 1
        if act["kind"] != s[0]:
            probs.append(f"action {k}: program {s[0]}, trace {act['kind']}")
            break
        st = act["start"]
        st.pins = pins
        if pending is not None:
            for X in ("R", "W") + (("F",) if s[0] == "cut" else ()):
                if pending.key(X) != st.key(X):
                    probs.append(f"action {k} ({s[0]}): moves give {X} at {pending.key(X)}, trace {st.key(X)}")
        rstart = (act["rs"], act["rp"]) if act["kind"] == "wr" else None
        if act["kind"] == "wr":
            # the trace state at a wr start: R and W are where the first copy read and wrote
            st.side["R"], st.side["W"] = act["rs"], act["ws"]
        probs += [f"action {k} ({s[0]}): {p}" for p in
                  check_cons(s[1], st, env, prev_end, s[0], written=act.get("w"), rstart=rstart,
                             post=end_state(act))]
        prev_end, pending = end_state(act), None
    if k < len(acts):
        probs.append(f"trace has {len(acts) - k} more action(s)")
    return not probs, probs
