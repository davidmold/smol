#!/usr/bin/env python3
"""ZP Step 3 (Susan Stepney, 26 Dec 2026; exploratory). A designed virulent parasite of the P16 replicase.

Par = P16's binding head H followed by  ^D $JJER % } OYHOB : toggle F onto the partner, search for WWRE (the
complement of the label JJER, the last four symbols of H), cleave there, end; OYHOB lets P16's copy loop stop.
The four reactions of {P16, Par} are run (1) in smol (smol-react, POINTERS 2222, mutation off, 100 seeds; the
probe gives each molecule a turn as initiator, and the binding decides which one executes) and (2) by the
ZymePlan interpreter (zymeplan.py) from each molecule's plan, with smol's binding sites. The ZymeSpec network
properties (S&H 2021 eqns 36, 50; Step 7's harm and virulent) are evaluated on both reaction tables.
Writes data/zp3_parasite.json.
"""
import collections, json, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan as Z  # noqa: E402
import srl2_decompile as SDc  # noqa: E402

REACT = SDc.REACT
H = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE"
SEQ = {"P16": H + "$Z>B$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB",
       "Par": H + "^D$JJER%}OYHOB"}
DEFS, TXT = Z.load(open(os.path.join(HERE, "zymeplan_programs.txt"), encoding="utf-8").read())
PLAN = {"P16": ["copyoff(A, B)", TXT["p16"][1][0]], "Par": TXT["par-chain"][1]}
NSEED = 100


def smol():
    out = collections.defaultdict(collections.Counter)
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "pairs.txt")
        open(p, "w").write("".join(f"R {k} {v}\n" for k, v in SEQ.items()))
        name = {v: k for k, v in SEQ.items()}
        for s in range(1, NSEED + 1):
            txt = subprocess.run([REACT, p, "20000", "--final", "--seed", str(s), "--pointers", "2222"],
                                 capture_output=True, text=True, timeout=120).stdout.splitlines()
            cur = None
            for ln in txt:
                t = ln.split()
                if " initiates with " in ln:
                    cur = dict(init=(t[0], t[3]), ex=ln.split("copier=")[1].split()[0], prods=[])
                elif cur and ln.lstrip().startswith("-> product"):
                    cur["prods"].append(t[-1])
                elif cur and ln.lstrip().startswith("final act="):
                    act = ln.split("act=", 1)[1].split(" pas=")[0]
                    pas = ln.split(" pas=", 1)[1].strip()
                    ex = cur["ex"]                              # smol-react's "copier": the executing molecule
                    other = [x for x in cur["init"] if x != ex] or [ex]
                    key = f"{ex} ⋗ {other[0]}"
                    out[key][(act, pas, tuple(cur["prods"]))] += 1
                    cur = None
    return out


def zp(a, b, plan):
    A, B = SEQ[a], SEQ[b]
    bind, bindend = SDc.align(A, B)
    st, n_abs = Z.run(Z.parse(plan, DEFS)[0], A, B, bind, bindend, "2222")
    return st.S[1], st.S[0], tuple(st.L)


def props(table):
    """ZymeSpec on a reaction table {'X ⋗ Y': (A′, B′, L)}."""
    def out(x, y):
        return table[f"{x} ⋗ {y}"]
    def cnt(z, x, y):
        A1, B1, L = out(x, y)
        return sum(1 for s in (A1, B1) + tuple(L) if s == SEQ[z])
    def before(z, x, y):
        return (SEQ[x] == SEQ[z]) + (SEQ[y] == SEQ[z])
    repl2 = lambda x, y: cnt(y, x, y) > before(y, x, y)          # S&H eqn 29
    repl1 = lambda x, y: cnt(x, x, y) > before(x, x, y)          # eqn 30
    repl = lambda x, y: repl2(x, y) or repl1(y, x)               # eqn 36
    harm = lambda x, y, z: cnt(z, x, y) < before(z, x, y)        # Step 7 (Z a reactant)
    harm2 = lambda x, y, z: harm(x, y, z) or harm(y, x, z)
    parasitic = lambda p, r: repl(r, p) and not repl(p, r)       # eqn 50
    virulent = lambda p, r: parasitic(p, r) and harm2(p, r, r)
    return {"repl2(P16 ⋗ Par)": repl2("P16", "Par"), "repl1(P16 ⋗ Par)": repl1("P16", "Par"),
            "repl2(Par ⋗ P16)": repl2("Par", "P16"), "repl1(Par ⋗ P16)": repl1("Par", "P16"),
            "harm(Par ⋗ P16; P16)": harm("Par", "P16", "P16"), "repl(Par, Par)": repl("Par", "Par"),
            "repl(P16, P16)": repl("P16", "P16"),
            "parasitic(Par, P16)": parasitic("Par", "P16"), "virulent(Par, P16)": virulent("Par", "P16")}


if __name__ == "__main__":
    nm = {v: k for k, v in SEQ.items()}
    nm[H] = "H"
    show = lambda r: f"[{', '.join(nm.get(s, f'new({len(s)})') for s in r[:2])}] + " \
                     f"[{', '.join(nm.get(s, f'new({len(s)}) ' + s) for s in r[2])}]"
    S = smol()
    print(f"smol ({NSEED} seeds each):")
    mode = {}
    for k in sorted(S):
        for r, n in S[k].most_common():
            print(f"  {k}: {n:3d}  {show(r)}")
        mode[k] = S[k].most_common(1)[0][0]
    ZT = {}
    print("ZymePlan (each molecule's plan, every refinement level):")
    agree = {}
    for k in sorted(S):
        a, b = [x.strip() for x in k.split("⋗")]
        rows = []
        for i, plan in enumerate(PLAN[a]):
            r = zp(a, b, plan)
            rows.append(r)
            print(f"  {k} level {i + 1}: {show(r)}  {'= smol mode' if r == mode[k] else 'DIFFERS'}")
        ZT[k] = rows[-1]
        agree[k] = all(r == mode[k] for r in rows)
    Ps, Pz = props(mode), props(ZT)
    print("ZymeSpec on smol's modal table | on ZymePlan's table:")
    for k in Ps:
        print(f"  {k:24s} {Ps[k]!s:6s} {Pz[k]!s}")
    json.dump(dict(seq=SEQ, plans=PLAN, smol={k: [[show(r), n] for r, n in v.most_common()] for k, v in S.items()},
                   zymeplan_agrees_with_smol_mode=agree, props_smol=Ps, props_zymeplan=Pz),
              open(os.path.join(HERE, "data", "zp3_parasite.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
