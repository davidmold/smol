#!/usr/bin/env python3
"""ZP Step 11 (Susan Stepney, 28 Dec 2026; exploratory). Rewrites every ZPA design (zpa1_designs.txt,
zpa2_designs.txt, zpa5_designs.txt) in the ZP11 naming convention, so that its parts are the atoms of the SStr textual
form (ZPA Steps 6-7): S_i the i-th substring of strand S's starting contents (no index when S is undivided), N^{ck}
copies, and a strand name on the right of a split for its starting contents.

How: each design is run (ZP10 interpreter) on its schematic strings (every symbol distinct; the SStr layouts of
zpa6_textual.CASES), following every symbol's source and copy generation. The atoms are those of the SStr textual
form. Each split's parts become the atoms (with copy numbers) they hold, places move to the first or last atom of
their part, splits of a strand still as it started are gathered into one decomposition at the start, and splits of
parts are dropped (the atoms make them redundant).
Checks (ZP11 interpreter, zymeplan_zp11.py):
  static   zymeplan_zp11.check on the new file
  schematic  every new design gives the old design's outcome on its schematic strings
  in vivo  every case of zpa1_designs.py (20), zpa2_designs.py (36) and zpa5_designs.py (18) gives smol's outcome
           with the new design; the atoms' strings are found from the old design's parts (each atom boundary is an
           edge of an old part where it is first named on its unchanged strand)
Writes zp11_designs.txt and data/zp11_translate.json.   Usage: zp11_translate.py   (ends with "done")
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp10 as Z10  # noqa: E402
import zymeplan_zp11 as Z11  # noqa: E402
import zpa6_textual as T  # noqa: E402
import zpa4_sstr as S4  # noqa: E402

SIDE = {"A": 1, "B": 0}
FILES = ("zpa1_designs.txt", "zpa2_designs.txt", "zpa5_designs.txt")
DEFS10, TXT10 = {}, {}
for fn in FILES:
    d, t = Z10.load(open(os.path.join(HERE, fn), encoding="utf-8").read())
    DEFS10.update(d); TXT10.update(t)
# shedover's two choices of H (ZPA2 #15) have different atoms, so in the new convention they are two designs
DEFS10["shedover-keep"], TXT10["shedover-keep"] = DEFS10["shedover"], TXT10["shedover"]
KEY = {"shedover-keep": "shedover-alt"}
S4.DEFS = DEFS10
T.S4.DEFS = DEFS10


def case_for(name):
    if name in KEY:
        return KEY[name]
    for k, (use, src, la, lb, gv) in T.CASES.items():
        if k == name and use == f"{name}(A, B)":
            return k
    for k, (use, src, la, lb, gv) in T.CASES.items():
        if use == f"{name}(A, B)" and not k.endswith(("-Z0", "-alt")):
            return k
    return None


def runs_to_tokens(syms, atoms):
    """syms: [(side, idx, gen)] -> [(side, atom j, gen)], or raise if a run starts or ends inside an atom."""
    out = []
    for s, a, b, g in T.runs(syms):
        js = [j for j, (i0, i1) in enumerate(atoms[s]) if i0 < b and i1 > a]
        if atoms[s][js[0]][0] != a or atoms[s][js[-1]][1] != b:
            raise ValueError(f"part boundary inside an atom (side {s}, {a}..{b})")
        out += [(s, j, g) for j in js]
    return out


def translate(name):
    key = case_for(name)
    params, levels = TXT10[name]
    use = f"{name}(A, B)" if params else name
    if key is None:
        return dict(name=name, text=f"{name}{'(' + ', '.join(params) + ')' if params else ''} ≜ {levels[0]}",
                    note="no parts: unchanged", key=None)
    _, src, la, lb, gv = T.CASES[key]
    A, B, given = T.schematic(la, lb, gv, name)
    prog = Z10.parse(use, DEFS10)[0]
    _, states = S4.steps_of(use, A, B, {1: 0, 0: 0}, {1: 1, 0: 1}, given)
    pos = {c: (1, i) for i, c in enumerate(A)}
    pos.update({c: (0, i) for i, c in enumerate(B)})
    # atoms, as in the SStr textual form
    d6 = T.design_paths(key)
    rows_k = [0] + [k for k, s in enumerate(prog, 1) if s[0] in ("copy", "copy_to", "cleave")]

    def syms_of(st_k, side, a=0, b=None):
        S, M = states[st_k]["S"][side], states[st_k]["mask"][side]
        b = len(S) if b is None else b
        return [(*pos[c], m) for c, m in zip(S[a:b], M[a:b])]

    def st_rows(st):
        r = [[(*pos[c], m) for c, m in zip(st["S"][s], st["mask"][s])] for s in (1, 0)]
        r += [[(*pos[c], m) for c, m in zip(p, pm)] for p, pm in zip(st["L"], st["pmask"])]
        return r
    _, atoms = T.textual([st_rows(states[k]) for k in rows_k], {1: len(A), 0: len(B)})
    pname = {SIDE["A"]: params[0], SIDE["B"]: params[1]} if params else {1: "A", 0: "B"}
    nat = {s: len(atoms[s]) for s in (0, 1)}

    def lab(t):
        s, j, g = t
        return pname[s] + (f"_{j + 1}" if nat[s] > 1 else "") + (f"^{{c{g}}}" if g else "")
    rec, edges, steps, hist = {}, {}, [], []       # part -> tokens at its latest split; atom boundary -> old part edge
    for k, s in enumerate(prog):
        st_pre = Z10.run(prog[:k], A, B, {1: 0, 0: 0}, {1: 1, 0: 1}, "2222", given)
        same = {pname[sd]: st_pre.S[sd] == st_pre.S0[sd] for sd in (0, 1)}
        if s[0] == "assert":
            st = Z10.run(prog[:k + 1], A, B, {1: 0, 0: 0}, {1: 1, 0: 1}, "2222", given)
            facts = []
            for f in s[1]:
                if f[0] == "split":
                    lhs, parts = f[1], f[2]
                    if lhs in SIDE:
                        sd = SIDE[lhs]
                        syms = syms_of(k + 1, sd)
                        unchanged = st.S[sd] == st.S0[sd]
                    elif lhs in st.loc:
                        sd, o = st.loc[lhs]
                        syms = syms_of(k + 1, sd, o, o + len(st.parts[lhs]))
                        unchanged = False
                    else:
                        syms = [x for t in rec[lhs] for x in t[1]]
                        unchanged = False
                    o = 0
                    for x in parts:
                        n = len(st.parts[x])
                        ps = syms[o:o + n]
                        rec[x] = (runs_to_tokens(ps, atoms), [ps])
                        hist.append((k, x, rec[x][0]))
                        if lhs in SIDE and unchanged:   # an edge of a part on its starting strand
                            for e, p in (("start", o), ("end", o + n)):
                                edges.setdefault((SIDE[lhs], p), (k, x, e))
                        o += n
                    if lhs in SIDE and not unchanged:
                        toks = runs_to_tokens(syms, atoms)
                        facts.append(f"{pname[SIDE[lhs]]} = " + " + ".join(lab(t) for t in toks))
                        tl = [lab(t) for t in toks]
                        for x in parts:                 # the split's tokens, in order, for places
                            rec[x] = (rec[x][0], rec[x][1], tl)
                elif f[0] == "eq":
                    facts.append(f"{place(f[1], rec, lab, pname, same)} = {place(f[2], rec, lab, pname, same)}")
                elif f[0] == "on":
                    facts.append(f"{f[1]} on {pname[SIDE[f[2]]]}")
                elif f[0] == "at":
                    facts.append(f"{f[1]} @ {place(f[2], rec, lab, pname, same)}")
            if facts:
                steps.append("{" + ", ".join(facts) + "}")
        elif s[0] == "move":
            steps.append(f"{s[1]} -> {place(s[2], rec, lab, pname, same)}")
        elif s[0] == "jump":
            steps.append(f"{s[1]} -> {s[2]}")
        elif s[0] == "toggle":
            steps.append(f"toggle {s[1]}")
        elif s[0] == "copy":
            steps.append("copy")
        elif s[0] == "copy_to":
            steps.append(f"copy to {place(s[1], rec, lab, pname, same)}")
        else:
            steps.append(s[0])
    dec = [f"{pname[s]} = " + " + ".join(lab((s, j, 0)) for j in range(nat[s])) for s in (1, 0) if nat[s] > 1]
    if dec:
        steps.insert(0, "{" + ", ".join(dec) + "}")
    head = f"{name}({', '.join(params)})" if params else name
    return dict(name=name, key=key, text=f"{head} ≜ " + " ; ".join(steps), atoms={s: atoms[s] for s in (0, 1)},
                edges={f"{s}:{p}": v for (s, p), v in edges.items()}, nat=nat, pname=pname, old=levels[0],
                hist=hist)


def place(p, rec, lab, pname, same):
    _, x, w = p
    if x in SIDE:
        return f"{pname[SIDE[x]]}.{w}"
    toks = rec[x][0]
    t = toks[0] if w == "start" else toks[-1]
    name = lab(t)
    if name in pname.values() and same.get(name) and len(toks) == 1:
        return f"{name}.{w}"                       # the undivided strand, still as it started: its own place
    split = rec[x][2] if len(rec[x]) > 2 else None
    bare = name in pname.values()                  # an undivided starting strand: its name means the strand now
    twice = split is not None and split.count(name) > 1
    if bare or twice:                              # use the neighbour in the split instead
        if split is None:
            raise ValueError(f"{x}.{w}: no name for this place")
        first = split.index(lab(toks[0]))
        i = first if w == "start" else first + len(toks) - 1
        if w == "end" and i + 1 < len(split) and split.count(split[i + 1]) == 1 and split[i + 1] not in pname.values():
            return f"{split[i + 1]}.start"
        if w == "start" and i > 0 and split.count(split[i - 1]) == 1 and split[i - 1] not in pname.values():
            return f"{split[i - 1]}.end"
        raise ValueError(f"{x}.{w}: no unambiguous name for this place")
    return f"{name}.{w}"


# ---------------------------------------------------------------- in vivo cases of the earlier checks
def vivo_cases():
    import zpa1_designs as D1
    import zpa2_designs as D2
    import zpa5_designs as D5
    out = []
    R1 = json.load(open(os.path.join(HERE, "data", "zpa1_explore.json")))
    for k, ini, use, parts in D1.CASES:
        e, q = R1[k - 1]["ex"], R1[k - 1]["by_initiator"][ini]
        A, B = e["seq1"], e["seq0"]
        s = {"A": A, "B": B}
        out.append(dict(src=f"ZPA1 #{k} {ini}", use=use, A=A, B=B,
                        bind={1: q["bind"][0], 0: q["bind"][1]}, bindend={1: q["bindend"][0], 0: q["bindend"][1]},
                        given={p: s[st][a:b] for p, (st, a, b) in parts.items()}, want=list(q["mode"])))
    R2 = json.load(open(os.path.join(HERE, "data", "zpa2_explore.json")))
    for k, ini, oi, use, parts in D2.CASES:
        e, q = R2[k - 1]["ex"], R2[k - 1]["by_initiator"][ini]
        A, B = e["seq1"], e["seq0"]
        s = {"A": A, "B": B}
        w = q["outcomes"][oi][0]
        out.append(dict(src=f"ZPA2 #{k} {ini} outcome {oi}", use=use, A=A, B=B,
                        bind={1: q["bind"][0], 0: q["bind"][1]}, bindend={1: q["bindend"][0], 0: q["bindend"][1]},
                        given={p: (v if isinstance(v, str) else s[v[0]][v[1]:v[2]]) for p, v in parts.items()},
                        want=[w[0], w[1], list(w[2])]))
    R5 = json.load(open(os.path.join(HERE, "data", "zpa5_examples.json")))
    for k, use, parts in D5.CASES:
        e = R5[k - 1]
        A, B = e["A"], e["B"]
        s = {"A": A, "B": B}
        out.append(dict(src=f"ZPA5 #{k}", use=use, A=A, B=B, bind={int(a): b for a, b in e["bind"].items()},
                        bindend={int(a): b for a, b in e["bindend"].items()},
                        given={p: (v if isinstance(v, str) else s[v[0]][v[1]:v[2]]) for p, v in parts.items()},
                        want=[e["outcome"][0], e["outcome"][1], list(e["outcome"][2])]))
    return out


def vivo_check(c, tr, DEFS11):
    use, name = c["use"], c["use"].split("(")[0]
    args = [a.strip() for a in use[len(name) + 1:-1].split(",")] if "(" in use else []
    old_given = {f"{p}~{name}": v for p, v in c["given"].items()}
    prog = Z10.parse(use, DEFS10)[0]
    st = Z10.run(prog, c["A"], c["B"], c["bind"], c["bindend"], "2222", old_given)
    assert [st.S[1], st.S[0], list(st.L)] == c["want"], "old design no longer gives smol's outcome"
    given = {}
    if tr.get("key"):
        params = TXT10[name][0]
        p_side = {params[i]: SIDE[args[i]] for i in range(len(params))}   # parameter -> side in this case
        sch_side = {tr["pname"][s]: s for s in (0, 1)}                     # parameter -> side on the schematic
        eqs = []                                   # (token list on schematic sides, string in this case)
        for ss in (0, 1):
            prm = tr["pname"][ss]
            S0 = c["A"] if p_side[prm] == 1 else c["B"]
            eqs.append(([(ss, j, 0) for j in range(tr["nat"][ss])], S0))
        cache = {}
        for k, x, toks in tr["hist"]:
            if k not in cache:
                cache[k] = Z10.run(prog[:k + 1], c["A"], c["B"], c["bind"], c["bindend"], "2222", old_given)
            eqs.append(([tuple(q) for q in toks], cache[k].parts[x]))
        val = {}
        for _ in range(20):                        # atoms with one unknown in a known string, by elimination
            for toks, sv in eqs:
                unk = [i for i, q in enumerate(toks) if (q[0], q[1]) not in val]
                if len(unk) != 1:
                    continue
                i = unk[0]
                pre = sum(len(val[(q[0], q[1])]) for q in toks[:i])
                suf = sum(len(val[(q[0], q[1])]) for q in toks[i + 1:])
                val[(toks[i][0], toks[i][1])] = sv[pre:len(sv) - suf]
        for ss in (0, 1):
            prm = tr["pname"][ss]
            n = tr["nat"][ss]
            if n < 2:
                continue
            arg = args[params.index(prm)]
            for j in range(n):
                if (ss, j) in val:
                    given[f"{arg}_{j + 1}~{name}"] = val[(ss, j)]
    st = Z11.run(Z11.parse(use, DEFS11)[0], c["A"], c["B"], c["bind"], c["bindend"], "2222", given)
    return [st.S[1], st.S[0], list(st.L)] == c["want"], {Z11.display(k): v for k, v in given.items()}


if __name__ == "__main__":
    names = list(dict.fromkeys(TXT10))
    res, lines = [], []
    for nm in names:
        try:
            r = translate(nm)
        except (ValueError, KeyError, Z10.ZPError) as ex:
            r = dict(name=nm, text=None, err=f"{type(ex).__name__}: {ex}")
        res.append(r)
        print(f"{nm:20s} {r.get('text') or r.get('err')}", flush=True)
    text = ("-- ZP Step 11 (Susan Stepney, 28 Dec 2026; exploratory). The ZPA1, ZPA2 and ZPA5 designs in the ZP11 naming\n"
            "-- convention, translated by zp11_translate.py: S_i is the i-th substring of strand S's starting contents\n"
            "-- (no index when S is undivided), N^{ck} a k-th copy, and a strand on the right of a split its starting\n"
            "-- contents. A is the executing molecule's strand and B its partner's.\n\n"
            + "\n".join(r["text"] for r in res if r.get("text")) + "\n")
    open(os.path.join(HERE, "zp11_designs.txt"), "w", encoding="utf-8").write(text)
    print("static check (ZP11):", Z11.check(text))
    DEFS11 = Z11.load(text)[0]
    by = {r["name"]: r for r in res}
    sch = []                                       # schematic: same outcome as the old design
    for r in res:
        if not r.get("key"):
            continue
        _, src, la, lb, gv = T.CASES[r["key"]]
        A, B, given = T.schematic(la, lb, gv, r["name"])
        use = f"{r['name']}(A, B)"
        o = Z10.run(Z10.parse(use, DEFS10)[0], A, B, {1: 0, 0: 0}, {1: 1, 0: 1}, "2222", given)
        g11 = {}
        for s in (0, 1):
            if r["nat"][s] > 1:
                S0 = A if s == 1 else B
                for j, (i0, i1) in enumerate(r["atoms"][s]):
                    g11[f"{'A' if s == 1 else 'B'}_{j + 1}~{r['name']}"] = S0[i0:i1]
        try:
            n = Z11.run(Z11.parse(use, DEFS11)[0], A, B, {1: 0, 0: 0}, {1: 1, 0: 1}, "2222", g11)
            ok = [n.S[1], n.S[0], n.L] == [o.S[1], o.S[0], o.L]
        except Z11.ZPError as ex:
            ok = f"error: {ex}"
        sch.append(dict(name=r["name"], ok=ok))
    print("schematic:", sum(x["ok"] is True for x in sch), "/", len(sch), [x for x in sch if x["ok"] is not True])
    viv = []
    for c in vivo_cases():
        if c["src"].startswith("ZPA2 #15") and c["src"].endswith("outcome 1"):
            c["use"] = "shedover-keep(A, B)"       # H = M + the copy of B
            c["given"] = {k: v for k, v in c["given"].items()}
        nm = c["use"].split("(")[0]
        try:
            ok, g = vivo_check(c, by[nm], DEFS11)
        except (AssertionError, Z11.ZPError, Z10.ZPError, KeyError) as ex:
            ok, g = f"error: {type(ex).__name__} {ex}", {}
        viv.append(dict(case=c["src"], use=c["use"], ok=ok, given=g))
    print("in vivo:", sum(x["ok"] is True for x in viv), "/", len(viv), [x for x in viv if x["ok"] is not True])
    json.dump(dict(designs=res, schematic=sch, vivo=viv), open(os.path.join(HERE, "data", "zp11_translate.json"), "w"),
              ensure_ascii=False, indent=1, default=str)
    print("done")
