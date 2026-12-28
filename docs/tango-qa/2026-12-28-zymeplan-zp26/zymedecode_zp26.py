#!/usr/bin/env python3
"""ZymeCode -> ZymePlan decompiler (ZP Step 26, Susan Stepney, 28 Dec 2026; exploratory).

Given two Stringmol strands (x initiates with y), run the reaction in zymecode_zp21's Python copy of smol (classic
chemistry, mutation off), trace what each instruction did, and write a ZymePlan definition for it:
  stage 1  the specification: the initial line and the final line;
  stage 2  (if it differs from stage 3) the optimised stage: stage 3 with redundant moves and toggles removed;
  stage 3  the final stage: every move, toggle, copy and cleave the reaction made, in order.
The atoms are as coarse as the plan allows: a strand is divided only where some place in the plan must be an
atom edge (where a copy starts or stops, where W starts, where F is put, where a cleave cuts, a binding site that
is used). Atoms are traced through copies, so a copy of part of an atom divides the original.

What is left out of stage 3 as code mechanics, not plan steps: the instruction pointer (jumps of I, toggles of I),
the `?` tests, and F when it is used only as a loop's anchor (`$` then `>A`); the `=` of one copy (a loop, or an
unrolled run, or both) become one `copy`. After a copy ZymePlan says F is unknown; if the code then uses F where
the copy loop left it, the plan says where that is (an F move, with a comment).

Limits (reported, not hidden): a reaction with probabilistic tests is decompiled along its most likely path, and
the chance of that path is given (ZymePlan has no choice); a reaction that does not end (or hits the length limit),
a copy that reads what it is writing, or a place that cannot be named uniquely, cannot be decompiled.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import zymeplan_zp15 as Z      # noqa: E402
import zymecode_zp21 as C      # noqa: E402

VERSION = "zymedecode_zp26.py (ZP Step 26)"
NAMES = ("A", "B")             # slot 0 = the executor (smol's side 1, own); slot 1 = its partner


class DecompileError(Exception):
    pass


def _slot(side):
    return 1 - side


def _instr(src, ip):
    """The instruction at ip, with its label or argument, for comments."""
    c = src[ip] if 0 <= ip < len(src) else ""
    j = ip + 1
    if c in "$?":
        while j < len(src) and src[j].isalpha():
            j += 1
    elif c in ">^":
        j = ip + 2
    return "".join(src[ip:j])


# ---------------------------------------------------------------- pass 0: the trace, as plan-level events
def trace(x, y, maxsteps=20000):
    r = C.Run(x, y, maxsteps=maxsteps, trace=True)
    if r.end not in ("unbound normally", "active destroyed", "passive destroyed"):
        raise DecompileError(f"the reaction does not end normally ({r.end}, after {r.steps} steps): a plan describes "
                             "a reaction that ends")
    al = r.align
    own, part = (x, y) if r.x_active else (y, x)
    os_, ps = (al[1], al[3]) if r.x_active else (al[3], al[1])
    return r, own, part, {0: os_, 1: ps}


def events(r, own, part, bind):
    """Replay the trace concretely, with the origin of every symbol, and turn it into plan steps (with concrete
    positions). Returns (steps, cuts, final strands, notes)."""
    S = {0: list(own), 1: list(part)}
    prov = {k: [(k, i) for i in range(len(S[k]))] for k in (0, 1)}
    side = {X: 0 for X in "IRWF"}
    pos = {X: {0: bind[0], 1: bind[1]} for X in "IRWF"}
    val = {X: {0: "bind", 1: "bind"} for X in "RWF"}           # does a pointer's place on a side come from binding?
    zpF = {0: bind[0], 1: bind[1]}                             # where the plan thinks F is (None: unknown)
    used_bind = set()
    cuts = {0: {0, len(own)}, 1: {0, len(part)}}
    steps, notes = [], []
    ev = r.ev
    # which F settings are a loop's anchor (used by a jump of I): code mechanics, not plan steps
    anchor = set()
    for i, e in enumerate(ev):
        if e[0] != "F":
            continue
        fs = _slot(e[1])
        cur_side = fs
        for e2 in ev[i + 1:]:
            if e2[0] == "F" and _slot(e2[1]) == fs:
                break
            if e2[0] == "toggle" and e2[1] == 3:
                cur_side ^= 1
            if e2[0] == "jump" and _slot(e2[2]) == fs and cur_side == fs:
                if e2[1] == 0:
                    anchor.add(i)
                    break
                break
            if e2[0] == "cleave" and _slot(e2[1]) == fs and cur_side == fs:
                break

    def edge(k, p):
        """Position p on strand k (now) must be an atom edge: cut the originals there."""
        if p < 0 or p > len(S[k]):
            raise DecompileError(f"a place outside strand {NAMES[k]}")
        if p < len(S[k]):
            o, off = prov[k][p]
            cuts[o].add(off)
        if p > 0:
            o, off = prov[k][p - 1]
            cuts[o].add(off + 1)

    def code_at(e_ip, e_side):
        return _instr(S[_slot(e_side)], e_ip) if e_ip is not None else ""

    def use(X, k):
        if val[X][k] == "bind":
            used_bind.add(k)

    def restate_F(why):
        k = side["F"]
        if zpF.get(k) != pos["F"][k]:
            steps.append(dict(kind="Fset", k=k, p=pos["F"][k], cm=f"(F is still where {why})", restate=True))
            edge(k, pos["F"][k])
            zpF[k] = pos["F"][k]
            if val["F"][k] == "bind":
                used_bind.add(k)

    i = 0
    while i < len(ev):
        e = ev[i]
        kind = e[0]
        if kind == "F":
            _, sd, p, ip, iside, n = e
            k = _slot(sd)
            side["F"], pos["F"][k] = k, p
            val["F"][k] = "set"
            if i in anchor:
                i += 1
                continue                                    # a loop's anchor: mechanics
            cm = code_at(ip, iside) + ("  (F to the $ itself)" if n == 0 else "")
            if side.get("Fz", side["F"]) != k:
                pass
            steps.append(dict(kind="Fset", k=k, p=p, cm=cm))
            edge(k, p)
            zpF[k] = p
        elif kind == "toggle":
            _, tgt, ip = e
            if tgt == 0:
                side["I"] ^= 1
            else:
                X = "IRWF"[tgt]
                side[X] ^= 1
                steps.append(dict(kind="toggle", X=X, cm=_instr(S[0] if True else S[1], 0) and None))
                steps[-1]["cm"] = None
        elif kind == "jump":
            _, tgt, fsd, fp, ip, _isd = e
            fk = _slot(fsd)
            if tgt == 0:
                side["I"], pos["I"][fk] = fk, fp
            else:
                X = "IRWF"[tgt]
                if zpF.get(fk) != fp:
                    restate_F("the copy loop left it" if zpF.get(fk) is None else "the code left it")
                use("F", fk)
                side[X], pos[X][fk] = fk, fp
                val[X][fk] = val["F"][fk]
                steps.append(dict(kind="jump", X=X, cm=None))
        elif kind == "copy1":
            # a run of contiguous one-symbol copies, with only F settings and I mechanics between them
            _, rsd, rp, wsd, wp = e
            rs, ws = _slot(rsd), _slot(wsd)
            if rs == ws and rp <= wp < len(S[rs]):
                pass
            r0, w0 = rp, wp
            n = 0
            j = i
            fl = []
            rlim = len(S[rs])
            if rs == ws and r0 < w0 < rlim:
                rlim = w0                        # R reaching where this copy started writing reads its output
            while j < len(ev):
                e2 = ev[j]
                if e2[0] == "copy1":
                    if (_slot(e2[1]), _slot(e2[3])) != (rs, ws) or e2[2] != r0 + n or e2[4] != w0 + n:
                        break
                    if rs == ws and r0 + n >= rlim and n > 0:
                        break                    # R has reached what this copy wrote: ZymePlan starts a new copy
                    n += 1
                elif e2[0] in ("F",) or (e2[0] == "jump" and e2[1] == 0) or (e2[0] == "toggle" and e2[1] in (0, 3)):
                    fl.append(e2)
                else:
                    break
                j += 1
            # trailing F/I events after the last copy1 belong after the copy
            last = max(t for t in range(i, j) if ev[t][0] == "copy1")
            if rs == ws and r0 == w0:
                # the copy writes every symbol onto itself: nothing changes but R and W move on (a code-first
                # molecule's first loop). ZymePlan's copy cannot have W inside what it reads, so the plan says what
                # it amounts to: R and W to the place where they stop (magic moves, lowered later)
                for t in range(i, last + 1):
                    e2 = ev[t]
                    if e2[0] == "F":
                        k2 = _slot(e2[1])
                        side["F"], pos["F"][k2] = k2, e2[2]
                    elif e2[0] == "toggle" and e2[1] == 3:
                        side["F"] ^= 1
                    elif e2[0] == "toggle" and e2[1] == 0:
                        side["I"] ^= 1
                use("R", rs)
                use("W", ws)
                edge(rs, r0 + n)
                pos["R"][rs] = pos["W"][ws] = r0 + n
                val["R"][rs] = val["W"][ws] = "set"
                zpF = {0: None, 1: None}
                steps.append(dict(kind="advance", k=rs, p=r0 + n, n=n))
                i = last + 1
                continue
            if rs == ws and r0 <= w0 < r0 + n:
                raise DecompileError("a copy reads what it is writing (W is inside the part R reads); ZymePlan's "
                                     "copy cannot say this")
            use("R", rs)
            use("W", ws)
            edge(rs, r0)
            edge(ws, w0)
            pre_len_w = len(S[ws])
            if w0 + n < pre_len_w:
                edge(ws, w0 + n)
            # stop: after the copy has been made, R is at r0+n on rs; the stop edge must be an edge before the copy
            rs_len_before = len(S[rs])
            if r0 + n > rs_len_before:
                raise DecompileError("a copy reads beyond the end of its strand as it was when the copy started "
                                     "(it reads its own output); ZymePlan's copy cannot say this")
            edge(rs, r0 + n)
            stop_end = r0 + n == rs_len_before
            # apply the copies concretely, with the F/toggle mechanics inside the loop
            for t in range(i, last + 1):
                e2 = ev[t]
                if e2[0] == "copy1":
                    _, a, b_, c_, d_ = e2
                    sk, dk = _slot(a), _slot(c_)
                    ch, pv = S[sk][b_], prov[sk][b_]
                    if d_ < len(S[dk]):
                        S[dk][d_], prov[dk][d_] = ch, pv
                    else:
                        S[dk].append(ch)
                        prov[dk].append(pv)
                elif e2[0] == "F":
                    k2 = _slot(e2[1])
                    side["F"], pos["F"][k2] = k2, e2[2]
                    val["F"][k2] = "set"
                elif e2[0] == "toggle" and e2[1] == 3:
                    side["F"] ^= 1
                elif e2[0] == "toggle" and e2[1] == 0:
                    side["I"] ^= 1
            pos["R"][rs] = r0 + n
            pos["W"][ws] = w0 + n
            val["R"][rs] = val["W"][ws] = "set"
            zpF = {0: None, 1: None}
            steps.append(dict(kind="copy", rs=rs, r0=r0, n=n, ws=ws, w0=w0, end=stop_end,
                              cm="the " + str(n) + " = of a copy" + (" loop" if any(f[0] == "jump" for f in fl) else
                                                                      "")))
            i = last + 1
            continue
        elif kind == "cleave":
            _, fsd, fp = e
            k = _slot(fsd)
            if zpF.get(k) != fp:
                restate_F("the copy loop left it" if zpF.get(k) is None else "the code left it")
            use("F", k)
            edge(k, fp)
            del S[k][fp:]
            del prov[k][fp:]
            for X in "IRWF":
                if isinstance(pos[X][k], int):
                    pos[X][k] = min(pos[X][k], fp)
            if zpF.get(k) is not None:
                zpF[k] = min(zpF[k], fp)
            steps.append(dict(kind="cleave", k=k, p=fp, cm=None))
        i += 1
    for k in used_bind:
        edge_orig(cuts, k, bind[k])
    if own == part:
        # the same molecule twice: the same atoms in both (so a compiled M ⋗ M can lay out one strand)
        u = cuts[0] | cuts[1]
        cuts[0], cuts[1] = set(u), set(u)
    return steps, cuts, S, used_bind, notes


def edge_orig(cuts, k, p):
    cuts[k].add(p)


# ---------------------------------------------------------------- pass 1: the plan text
def atoms_of(cuts, k, n):
    cs = sorted(c for c in cuts[k] if 0 <= c <= n)
    segs = list(zip(cs, cs[1:]))
    if len(segs) == 1:
        return [((NAMES[k], None, ()), segs[0])]
    return [((NAMES[k], j + 1, ()), s) for j, s in enumerate(segs)]


class Plan:
    def __init__(self, x, y, name="decomp"):
        self.x, self.y, self.name = x, y, name
        r, own, part, bind = trace(x, y)
        self.run, self.own, self.part, self.bind = r, own, part, bind
        self.x_executes = r.x_active
        steps, cuts, S, used_bind, notes = events(r, own, part, bind)
        self.notes = notes
        self.used_bind = used_bind
        self.atoms = {k: atoms_of(cuts, k, len((own, part)[k])) for k in (0, 1)}
        self.text_of = {}
        for k in (0, 1):
            src = (own, part)[k]
            for a, (s0, s1) in self.atoms[k]:
                self.text_of[(a[0], a[1])] = src[s0:s1]
        self.identity = False
        self.stage_steps = self._emit(steps)
        if r.taken:
            want = (r.x_active,) + tuple(r.final()) + (tuple(r.products),)
            good, lost, n = C.exact_prob(own, part, want)
            self.path_prob = good
            self.notes.append(f"the reaction has {len(r.taken)} probabilistic test(s); this plan follows the most "
                              f"likely path, which gives this result with chance {good:.4f}. ZymePlan has no choice, "
                              "so the other paths are not in the plan")
        else:
            self.path_prob = 1.0
        if not self.x_executes:
            self.notes.append("the partner executes: smol makes the molecule whose binding alignment starts later the "
                              "executor, so in the plan A is the second molecule given")

    # strands of the Sym as concrete text
    def concrete(self, st, k):
        return "".join(self.text_of[(a[0], a[1])] for a in st.S[k])

    def place_name(self, st, k, p):
        """The name of the edge at concrete position p of strand k: X.start of the atom starting there, else the
        .end of the atom ending there (whichever is unique)."""
        S = st.S[k]
        off, starts = 0, []
        for a in S:
            starts.append(off)
            off += len(self.text_of[(a[0], a[1])])
        cands = []
        if p in starts:
            cands.append((S[starts.index(p)], "start"))
        ends = [s + len(self.text_of[(a[0], a[1])]) for s, a in zip(starts, S)]
        if p in ends:
            cands.append((S[ends.index(p)], "end"))
        if not S:
            raise DecompileError(f"a place on {NAMES[k]}, which is empty")
        for a, w in cands:
            n = sum(1 for kk in (0, 1) for t in st.S[kk] if t == a)
            if n == 1:
                return dict(atom=a, w=w, line=0)
        raise DecompileError(f"the place at symbol {p} of {NAMES[k]} cannot be named uniquely "
                             f"({', '.join(Z.aname(a) + '.' + w for a, w in cands) or 'not an atom edge'})")

    def _emit(self, steps):
        init = [[a for a, _ in self.atoms[k]] for k in (0, 1)]
        st = Z.Sym(dict(strands=init), list(NAMES))
        out = []
        # binding sites the plan uses
        for k in sorted(self.used_bind):
            p = self.place_name(st, k, self.bind[k])
            f = dict(kind="eq", p=dict(atom=(NAMES[k], None, ()), w="bind", line=0), q=p, line=0)
            s = dict(kind="req", fact=f, line=0)
            Z.req(st, s, [])
            out.append((s, "where the binding puts the pointers on " + NAMES[k]))
        out.append((dict(kind="sstr", strands=[list(x) for x in init], line=0), None))
        for s in steps:
            if s["kind"] == "Fset":
                k = s["k"]
                if st.side["F"] != k:
                    out.append((dict(kind="toggle", X="F", line=0), "F changes strand"))
                    st.side["F"] = k
                p = self.place_name(st, k, s["p"])
                step = dict(kind="move", X="F", p=p, line=0)
                kk, v = st.place(p, "F")
                st.pos["F"][kk] = v
                out.append((step, s["cm"]))
            elif s["kind"] == "advance":
                k = s["k"]
                p = self.place_name(st, k, s["p"])
                for X in "RW":
                    step = dict(kind="move", X=X, p=p, line=0)
                    st.side[X] = k
                    st.pos[X][k] = st.place(p, X)[1]
                    out.append((step, f"the {s['n']} = of a copy of {NAMES[k]} onto itself: nothing changes, R and W "
                                      "move on" if X == "R" else None))
                st.pos["F"] = {0: None, 1: None}
                self.identity = True
            elif s["kind"] == "toggle":
                st.side[s["X"]] ^= 1
                out.append((dict(kind="toggle", X=s["X"], line=0), None))
            elif s["kind"] == "jump":
                Y = "F"
                st.side[s["X"]] = st.side[Y]
                st.pos[s["X"]][st.side[Y]] = st.pos[Y][st.side[Y]]
                out.append((dict(kind="jump", X=s["X"], Y="F", line=0), None))
            elif s["kind"] == "copy":
                rs = s["rs"]
                cp = dict(kind="copy", p=self.place_name(st, rs, s["r0"] + s["n"]), line=0)
                try:
                    c = Z.copy_start(st, cp)
                except Z.Issue as e:
                    raise DecompileError(f"a copy ZymePlan cannot follow: {e.msg}")
                want = None
                for j, ln in Z.copy_options(st, c):
                    trial = Z.Sym(dict(strands=init), list(NAMES))
                    trial.S = {0: ln[0], 1: ln[1]}
                    if self.concrete(trial, c["ws"]) == self._after_copy(st, s):
                        want = ln
                        break
                if want is None:
                    raise DecompileError("no SStr line of the copy matches what smol made")
                Z.copy_finish(st, c, want, dict(line=0))
                out.append((cp, s["cm"]))
                out.append((dict(kind="sstr", strands=[list(x) for x in st.line()], line=0), None))
            elif s["kind"] == "cleave":
                iss = []
                Z.cleave(st, dict(line=0), iss)
                if iss:
                    raise DecompileError(iss[0].msg)
                out.append((dict(kind="cleave", line=0), None))
                out.append((dict(kind="sstr", strands=[list(x) for x in st.line()], line=0), None))
        self.final_line = st.line()
        if out[-1][0]["kind"] != "sstr":
            out.append((dict(kind="sstr", strands=[list(x) for x in st.line()], line=0), None))
        return out

    def _after_copy(self, st, s):
        """The written strand's text after the copy, from the concrete positions."""
        ws, w0, n = s["ws"], s["w0"], s["n"]
        src = self.concrete(st, s["rs"])
        piece = src[s["r0"]:s["r0"] + n]
        t = self.concrete(st, ws)
        return t[:w0] + piece + t[w0 + n:]

    # -- text
    def stage_text(self, steps, indent_cm=True):
        lines = []
        for s, cm in steps:
            t = Z.step_text(s)
            if s["kind"] in ("sstr", "sem", "req"):
                t = "  " + t
            else:
                t = "    " + t
            if cm:
                t = t.ljust(34) + " %-- " + cm
            lines.append(t)
        return lines

    def text(self, optimise=True):
        init = [[a for a, _ in self.atoms[k]] for k in (0, 1)]
        spec = ["  " + Z.sstr_text(init), "  " + Z.sstr_text(self.final_line)]
        out = [f"{self.name} ≜"] + spec
        final = self.stage_steps
        if self.identity:
            # the literal stage has magic moves (a copy onto itself, as R and W moves): add it, then its lowering
            out += ["⊑"] + self.stage_text(final)
            low = Z.lowered(_stage(final), list(NAMES))
            if low is None:
                raise DecompileError("the stage with the copy onto itself cannot be lowered")
            cm = {id(s): c for s, c in final}
            final = [(s, cm.get(id(s))) for s in low["steps"]]
            self.notes.append("the code copies a strand onto itself (a loop with R and W at the same place); "
                              "ZymePlan cannot say that, so a stage says what it amounts to (R and W move to where "
                              "the loop stops), and the final stage is that stage lowered (F searches), which is "
                              "not the code's own mechanism")
        self.final_steps = final
        self.opt_steps = optimise_stage(final) if optimise else final
        if [s for s, _ in self.opt_steps] != [s for s, _ in final]:
            if self.identity:
                out += ["⊑"] + self.stage_text(final)
                final = self.opt_steps          # the optimised lowering is the final stage
                self.final_steps = final
            else:
                out += ["⊑"] + self.stage_text(self.opt_steps)
        out += ["⊑"] + self.stage_text(final)
        return "\n".join(out) + "\n"

    def header(self):
        a, b = (self.x, self.y) if self.x_executes else (self.y, self.x)
        h = [f"%-- decompiled by {VERSION}",
             f"%-- A = {a}", f"%-- B = {b}"]
        for k in (0, 1):
            if len(self.atoms[k]) > 1:
                h.append(f"%-- " + " + ".join(f"{Z.aname(at)} = {self.text_of[(at[0], at[1])]}" for at, _ in self.atoms[k]))
        return "\n".join(h) + "\n"


# ---------------------------------------------------------------- the optimised stage
def _stage(steps):
    return dict(kind="steps", steps=[s for s, _ in steps], line=0)


def _ok(steps, ref_lines):
    sg = _stage(steps)
    lines, iss, st = Z.run_stage(sg, list(NAMES), "")
    if iss or Z.magic(sg, list(NAMES)):
        return False
    return lines == ref_lines and not st.pending


def optimise_stage(steps):
    """Remove moves, toggles and req: facts while the stage still runs to the same SStr lines, implementably:
    single steps first, then pairs of toggles of the same pointer, until nothing more can go."""
    lines, iss, _ = Z.run_stage(_stage(steps), list(NAMES), "")
    if iss:
        return steps
    ref = lines
    cur = list(steps)
    changed = True
    while changed:
        changed = False
        for i in range(len(cur)):
            if cur[i][0]["kind"] in ("move", "jump", "toggle", "req"):
                trial = cur[:i] + cur[i + 1:]
                if _ok(trial, ref):
                    cur, changed = trial, True
                    break
        if changed:
            continue
        for i in range(len(cur)):
            for j in range(i + 1, len(cur)):
                a, b = cur[i][0], cur[j][0]
                if a["kind"] in ("move", "jump", "toggle") and b["kind"] in ("move", "jump", "toggle"):
                    trial = cur[:i] + cur[i + 1:j] + cur[j + 1:]
                    if _ok(trial, ref):
                        cur, changed = trial, True
                        break
            if changed:
                break
    return cur


# ---------------------------------------------------------------- the interface
def decompile(x, y, name="decomp"):
    p = Plan(x, y, name)
    text = p.header() + p.text()
    if x == y:
        # a molecule reacting with a copy of itself: the table says the two strands are the same molecule
        # (as for a founder, ZP Step 24), so compiling the table gives one molecule
        text += f"\ntable {name}-self\n  M ⋗ M ≜ {name}\nend\n"
    iss, _ = Z.check(text)
    return dict(name=name, text=text, issues=[e.text() for e in iss], notes=p.notes, path_prob=p.path_prob,
                x_executes=p.x_executes, plan=p)


if __name__ == "__main__":
    r = decompile(sys.argv[1], sys.argv[2])
    print(r["text"])
    print("issues:", r["issues"])
    print("notes:", r["notes"])
