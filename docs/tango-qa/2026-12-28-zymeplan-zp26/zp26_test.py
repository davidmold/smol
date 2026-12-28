#!/usr/bin/env python3
"""ZP Step 26 tests (Susan Stepney, 28 Dec 2026; exploratory): the decompiler zymedecode_zp26.py.

A. Strands from the orig 2222 runs (data/orig2222_examples.json, made by orig2222_examples.py): every ordered pair
   of molecules in each example (x initiates with y) is decompiled; the plan is checked by the ZP15 interpreter; the
   plan's final stage (and its optimised stage, if different) is compiled by zymecode_zp21.py; and the compiled
   strands are run in the real smol-react and compared with the original strands.
B. Test 2 (decompile ; compile): from the original strands S0: P1 = decompile(S0), S1 = compile(P1),
   P2 = decompile(S1), S2 = compile(P2), ... until a fixed point. Does compile(decompile(S)) give back S?
C. Test 1 (compile ; decompile): for every plan in the worked examples, the 30 designs and the founder:
   S = compile(P), P' = decompile(S), compared with P's final stage (strands renamed A, B); then round again.
Writes data/zp26/results.json.   (ends with "done")
"""
import json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp15 as Z  # noqa: E402
import zymecode_zp21 as C  # noqa: E402
import zymedecode_zp26 as D  # noqa: E402
import zp21_test as T  # noqa: E402

OUT = os.path.join(HERE, "data", "zp26")


def final_stage(plan_text, name):
    """The final stage of a definition, its strands renamed A, B."""
    defs = {d["name"]: d for d in Z.parse(plan_text)}
    sg, strands = C._stage_of(name, defs)
    ren = dict(zip(strands, D.NAMES))
    return C.rename_stage(sg, ren)["steps"]


def opt_stage_text(dplan):
    return [Z.step_text(s) for s, _ in dplan.opt_steps]


def compile_plan(text):
    r = C.compile_def(text, "decomp")
    return r


def opt_text(dplan):
    """A definition whose final stage is the decompiled plan's optimised stage."""
    init = [[a for a, _ in dplan.atoms[k]] for k in (0, 1)]
    out = ["decomp ≜", "  " + Z.sstr_text(init), "  " + Z.sstr_text(dplan.final_line), "⊑"]
    out += dplan.stage_text(dplan.opt_steps)
    return "\n".join(out) + "\n"


def smol_check(mols, x, y, want_final, want_products):
    res = T.react(mols, ["--exact-p1"])
    r = res[(x, y)]
    return dict(ok=r["copier"] in (x, y) and [r["act"], r["pas"]] == want_final and r["products"] == want_products,
                smol=dict(copier=r["copier"], final=[r["act"], r["pas"]], products=r["products"], steps=r["steps"]))


def semantic(stage):
    """A stage (list of steps) as what each step does: places resolved to (strand, edge index) on the strands as
    they are then, so A_1.end and A_2.start are the same place. sem: facts and skip are left out."""
    first = next(j for j, x in enumerate(stage) if x["kind"] == "sstr")
    st = Z.Sym(stage[first], list(D.NAMES))
    for x in stage[:first]:
        Z.req(st, x, [])
    out, pending = [], None
    for x in stage[first + 1:]:
        k = x["kind"]
        if k == "sstr":
            want = [list(map(tuple, y)) for y in x["strands"]]
            if pending:
                Z.copy_finish(st, pending, want, x)
                pending = None
            out.append(("line", Z.sstr_text(want)))
        elif k == "move":
            kk, v = st.place(x["p"], "")
            v = st.bind[kk] if v == "bind" else v
            st.side[x["X"]] = kk
            st.pos[x["X"]][kk] = v
            out.append(("move", x["X"], kk, v))
        elif k == "jump":
            Y = x["Y"]
            st.side[x["X"]] = st.side[Y]
            st.pos[x["X"]][st.side[Y]] = st.pos[Y][st.side[Y]]
            out.append(("jump", x["X"], Y))
        elif k == "toggle":
            st.side[x["X"]] ^= 1
            out.append(("toggle", x["X"]))
        elif k == "copy":
            pending = Z.copy_start(st, x)
            out.append(("copy", pending["rs"], pending["r"], pending["b"], pending["ws"], pending["w"]))
        elif k == "cleave":
            fs = st.side["F"]
            out.append(("cleave", fs, st.resolve(fs, st.pos["F"][fs], "F", 0)))
            Z.cleave(st, x, [])
    return out


def compare(a, b):
    """Same steps; same up to the order of steps between two SStr lines; or only the same SStr lines (the same
    copies and cleaves, reached by different moves)."""
    if a == b:
        return "same"

    def blocks(L):
        out, cur = [], []
        for s in L:
            if s[0] == "line":
                out.append((tuple(sorted(map(str, cur))), s))
                cur = []
            else:
                cur.append(s)
        out.append((tuple(sorted(map(str, cur))), None))
        return out
    if blocks(a) == blocks(b):
        return "same up to the order of independent steps"
    lines = lambda L: [x for x in L if x[0] in ("line", "copy", "cleave")]
    return "same copies, cleaves and SStr lines; different moves" if lines(a) == lines(b) else "different"


def compile_for(text, same):
    """Compile a decompiled plan: its table if the two strands were the same molecule, else its definition.
    -> (compile result, (strand A, strand B), check)"""
    if same:
        c = C.compile_def(text, "decomp-self")
        m = c["molecules"]["M"]
        return c, (m, m), c["checks"]["M ⋗ M"]
    c = C.compile_def(text, "decomp")
    return c, (c["molecules"]["A"], c["molecules"]["B"]), c["check"]


def roundtrip(x, y, rounds=4):
    """S0 -> P1 -> S1 -> P2 -> S2 ...; returns the list of (plan, strands) and where it became a fixed point."""
    seq = []
    cur = (x, y)
    for i in range(rounds):
        try:
            d = D.decompile(*cur)
        except D.DecompileError as e:
            seq.append(dict(error=f"decompile: {e}"))
            break
        p = d["plan"]
        stage = opt_stage_text(p)
        try:
            c, nxt, chk = compile_for(d["text"], cur[0] == cur[1])
        except C.CompileError as e:
            seq.append(dict(plan=d["text"], stage=stage, error=f"compile: {e}"))
            break
        seq.append(dict(plan=d["text"], stage=stage, strands=list(nxt), ok=chk["ok"]))
        if len(seq) >= 2 and seq[-1].get("strands") == seq[-2].get("strands"):
            break
        cur = nxt
    fixed = None
    for i in range(1, len(seq)):
        if seq[i].get("strands") and seq[i].get("strands") == seq[i - 1].get("strands"):
            fixed = i
            break
    return seq, fixed


def part_a():
    ex = json.load(open(os.path.join(HERE, "data", "orig2222_examples.json")))
    seen, out = set(), []
    for e in ex:
        ms = e["mols"]
        for a in ms:
            for b in ms:
                x, y = ms[a]["seq"], ms[b]["seq"]
                if (x, y) in seen:
                    continue
                seen.add((x, y))
                rec = dict(example=e["key"], world=e["world"], prop=e["prop"], x=f"{a} ({ms[a]['id']})",
                           y=f"{b} ({ms[b]['id']})", xs=x, ys=y)
                try:
                    d = D.decompile(x, y)
                except D.DecompileError as er:
                    rec.update(decompiled=False, why=str(er))
                    res = T.react({"x": x, "y": y} if x != y else {"x": x}, ["--exact-p1"])
                    so = res[("x", "y" if x != y else "x")]
                    rec["smol_end"] = f"{so['end']} after {so['steps']} steps"
                    out.append(rec)
                    print(f"A {e['key']:10s} {a} with {b}: not decompilable: {er}", flush=True)
                    continue
                p = d["plan"]
                rec.update(decompiled=True, plan=d["text"], issues=d["issues"], notes=d["notes"],
                           path_prob=d["path_prob"], x_executes=d["x_executes"],
                           final_stage=[Z.step_text(s) for s, _ in p.final_steps],
                           opt_stage=opt_stage_text(p), optimised=[s for s, _ in p.opt_steps] != [s for s, _ in p.final_steps])
                # the reaction itself: what the plan's final line means, in the original strands
                r = p.run
                rec["original"] = dict(final=list(r.final()), products=r.products, steps=r.steps)
                res = T.react({"x": x, "y": y} if x != y else {"x": x}, ["--exact-p1"])
                so = res[("x", "y" if x != y else "x")]
                rec["original"]["smol_same"] = [so["act"], so["pas"]] == list(r.final()) and so["products"] == r.products
                comp = {}
                same = x == y
                todo = [("final", d["text"])] + ([("optimised", opt_text(p) + (d["text"][d["text"].index("\ntable "):]
                                                                              if same else ""))]
                                                 if rec["optimised"] else [])
                for what, text in todo:
                    try:
                        c, (ma, mb), chk = compile_for(text, same)
                    except C.CompileError as er:
                        comp[what] = dict(error=str(er))
                        continue
                    mols = {"M": ma} if same else {"A": ma, "B": mb}
                    sm = smol_check(mols, "M" if same else "A", "M" if same else "B", chk["want"]["final"],
                                    chk["want"]["products"])
                    comp[what] = dict(molecules=dict(A=ma, B=mb), code=c.get("codetext") or "".join(
                        o["text"] for o in c["code"]["M"]), python_ok=chk["ok"], prob=chk["prob"],
                        smol_ok=sm["ok"], smol=sm["smol"], steps_python=chk["steps"], same_molecule=same)
                rec["compiled"] = comp
                seq, fixed = roundtrip(x, y)
                rec["test2"] = dict(rounds=seq, fixed_at=fixed,
                                    plan_fixed=len(seq) >= 2 and all(s.get("stage") == seq[0].get("stage") for s in seq[:2]))
                out.append(rec)
                print(f"A {e['key']:10s} {a} with {b}: plan {'ok' if not d['issues'] else d['issues']}; "
                      f"compiled final {'smol ok' if comp.get('final', {}).get('smol_ok') else comp.get('final')}; "
                      f"test2 fixed at round {fixed}", flush=True)
    return out


def part_c():
    files = [("worked examples", "zymeplan_examples_zp15.txt"), ("ZPA designs", "zp15_designs.txt"),
             ("ZP24 founder", "zp24_founder.txt")]
    out = []
    for group, f in files:
        text = open(os.path.join(HERE, f), encoding="utf-8").read()
        for dd in Z.parse(text):
            if dd["kind"] != "def":
                continue
            name = dd["name"]
            rec = dict(group=group, name=name)
            try:
                c = C.compile_def(text, name)
            except C.CompileError as er:
                rec.update(error=f"compile: {er}")
                out.append(rec)
                continue
            x, y = (c["molecules"][s] for s in c["strands"])
            pst = final_stage(text, name)
            rec["plan_stage"] = [Z.step_text(q) for q in pst]
            try:
                d = D.decompile(x, y)
            except D.DecompileError as er:
                rec.update(error=f"decompile: {er}")
                out.append(rec)
                print(f"C {name:18s} not decompilable: {er}", flush=True)
                continue
            p = d["plan"]
            rec.update(decompiled=d["text"], issues=d["issues"], stage=opt_stage_text(p),
                       final_stage=[Z.step_text(q) for q, _ in p.final_steps],
                       vs_plan=compare(semantic(pst), semantic([q for q, _ in p.opt_steps])),
                       vs_plan_final=compare(semantic(pst), semantic([q for q, _ in p.final_steps])))
            seq, fixed = roundtrip(x, y)
            rec["round"] = dict(fixed_at=fixed, stages_same=len(seq) >= 2 and seq[0].get("stage") == seq[1].get("stage"),
                                strands_back=seq[0].get("strands") == [x, y] if seq else False)
            out.append(rec)
            print(f"C {name:18s} decompiled plan vs original final stage: {rec['vs_plan']}"
                  f" (literal stage: {rec['vs_plan_final']}); compile(decompile(S)) == S: {rec['round']['strands_back']};"
                  f" fixed at {fixed}", flush=True)
    return out


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(T.OUT, exist_ok=True)
    a = part_a()
    c = part_c()
    json.dump(dict(version=D.VERSION, orig2222=a, plans=c), open(os.path.join(OUT, "results.json"), "w"),
              ensure_ascii=False, indent=1)
    na = sum(1 for r in a if r.get("decompiled"))
    print(f"orig 2222 pairs decompiled: {na}/{len(a)}")
    print(f"plans: decompile(compile(P)) same as P's final stage: "
          f"{sum(1 for r in c if r.get('vs_plan') == 'same')}, same up to order: "
          f"{sum(1 for r in c if r.get('vs_plan') == 'same up to the order of independent steps')}, same SStr lines: "
          f"{sum(1 for r in c if str(r.get('vs_plan')).startswith('same copies'))}, "
          f"different: {sum(1 for r in c if r.get('vs_plan') == 'different')}, errors: {sum(1 for r in c if 'error' in r)}"
          f" (of {len(c)})")
    print("done")
