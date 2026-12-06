#!/usr/bin/env python3
"""Checks for the Stage 1 tools (ko_gates.sh; experiments/b2/B2_PLAN.md).

    ko_check.py divlog RUN_DIR       V_DIVLOG against V_DEBUG: divlog.tsv.gz must list exactly the
                                     vesicle deaths (R 3 records: the vesicles they name) and
                                     divisions (R 4: v, phase, u, overwrite) of vdebug.tsv.gz, in
                                     the same order (per step: deaths, then divisions by phase).
    ko_check.py knock ORIG NEW CELLS the knockout edit: NEW (smol-gpu knockout's checkpoint) is
                                     ORIG without the molecules on CELLS; their partners that
                                     stay are free; every other molecule line unchanged; header
                                     (step, RNG, config) unchanged.
    ko_check.py lineage              the lineage replay (knockout.py lineages) on hand-made logs.
"""
import gzip, os, sys, tempfile
from collections import defaultdict

def divlog(run):
    want = []
    deaths = defaultdict(set)
    divs = []
    with gzip.open(os.path.join(run, "vdebug.tsv.gz"), "rt") as f:
        for l in f:
            if not l.startswith("R\t"):
                continue
            p = [int(x) for x in l.rstrip("\n").split("\t")[1:]]
            t, kind = p[0], p[1]
            if kind == 3:
                deaths[t].add(p[2])
            elif kind == 4:
                v, phase, u, over = p[2], p[4], p[5], p[6]
                divs.append((t, phase, v, -1 if u == -1 else u, over))
    for t in sorted(deaths):
        for v in sorted(deaths[t]):
            want.append(f"{t}\tD\t{v}")
    for t, phase, v, u, over in divs:
        want.append(f"{t}\tB\t{phase}\t{v}\t{u}\t{over if u != -1 else 0}")
    key = lambda l: (int(l.split("\t")[0]), 0 if l.split("\t")[1] == "D" else 1 + int(l.split("\t")[2]), int(l.split("\t")[2 if l.split("\t")[1] == "D" else 3]))
    want.sort(key=key)
    got = [l.rstrip("\n") for l in gzip.open(os.path.join(run, "divlog.tsv.gz"), "rt")]
    nd = sum(1 for l in got if "\tD\t" in l); nb = len(got) - nd
    if got == want:
        print(f"divlog {run}: IDENTICAL to the V_DEBUG records ({nd} deaths, {nb} divisions, in order)")
        return True
    for i, (a, b) in enumerate(zip(got, want)):
        if a != b:
            print(f"divlog {run}: DIFFER at line {i}: divlog {a!r}, V_DEBUG {b!r}")
            break
    else:
        print(f"divlog {run}: DIFFER in length: divlog {len(got)}, V_DEBUG {len(want)}")
    return False

def ckpt(path):
    with gzip.open(path, "rt") as f:
        lines = f.read().split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith("MOLS "))
    n = int(lines[i].split()[1])
    head = [l for l in lines[:i] if not l.startswith(("SLOTS", "FREE", "NEXTSPECIES"))]
    mols = {}
    for l in lines[i + 1:i + 1 + n]:
        p = l.split()
        mols[(int(p[1]), int(p[2]))] = p
    return head, mols, lines[i + 1 + n:]

def knock(orig, new, cells):
    cs = {tuple(map(int, l.split())) for l in open(cells) if l.strip()}
    h0, m0, t0 = ckpt(orig); h1, m1, t1 = ckpt(new)
    ok = True
    def bad(msg):
        nonlocal ok; ok = False; print("knock: " + msg)
    if h0 != h1: bad("header (step, RNG or config) changed")
    if t0 != t1: bad("text after the molecules changed")
    gone = {c for c in cs if c in m0}
    if set(m1) != set(m0) - gone: bad(f"molecules: expected {len(m0) - len(gone)} left on the other cells, got {len(m1)}")
    # slot index -> cell, for partner references (checkpoint bond fields refer to slots)
    slot0 = {p[0]: c for c, p in m0.items()}
    freed = 0
    for c, p in m1.items():
        q = m0[c]
        if p == q:
            continue
        # changed: must be a molecule whose partner was removed, now free
        if len(q) > 5 and q[5] in ("A", "P"):
            partner = slot0.get(q[6]) if len(q) > 6 else None
            # (its sequence and place are unchanged; its species may be re-read on release)
            if partner in gone and p[5] == "F" and p[:3] == q[:3] and p[4] == q[4]:
                freed += 1
                continue
        bad(f"molecule on {c} changed: {' '.join(q[:7])} -> {' '.join(p[:7])}")
        if not ok: break
    # every survivor whose partner was removed is free
    for c, q in m0.items():
        if c in gone or len(q) < 7 or q[5] not in ("A", "P"):
            continue
        if slot0.get(q[6]) in gone and m1[c][5] != "F":
            bad(f"molecule on {c} kept a bond to a removed partner")
    print(f"knock {new}: {'PASS' if ok else 'FAIL'}: {len(gone)} removed of {len(cs)} cells listed, {freed} partners freed, {len(m1)} left")
    return ok

def lineage():
    sys.argv = [sys.argv[0]]
    import importlib.util
    spec = importlib.util.spec_from_file_location("ko", os.path.join(os.path.dirname(os.path.abspath(__file__)), "knockout.py"))
    src = open(spec.origin).read().replace("\nmain()\n", "\n")
    ns = {}
    exec(compile(src, spec.origin, "exec"), ns)
    L = ns["lineages"]
    cases = [
        # (log lines, tracked, expected (tracked divisions, all divisions, flagged at end))
        (["10\tB\t0\t1\t2\t0", "20\tB\t1\t2\t3\t0"], [1], (2, 2, {1, 2, 3})),          # daughter's daughter counts
        (["10\tB\t0\t5\t1\t1"], [1], (0, 1, set())),                                     # untracked daughter replaces tracked 1
        (["10\tD\t1", "20\tB\t0\t1\t2\t0"], [1], (0, 1, set())),                         # death ends the lineage
        (["10\tB\t0\t1\t-1\t0", "11\tB\t2\t1\t4\t1"], [1], (2, 2, {1, 4})),             # empty B, then B replaces 4
        (["10\tB\t0\t2\t1\t1", "10\tB\t3\t1\t7\t0"], [1], (0, 2, set())),               # replaced in phase 0: 1's later division is not tracked
    ]
    ok = True
    for lines, tr, want in cases:
        with tempfile.NamedTemporaryFile(suffix=".gz", delete=False) as f:
            fn = f.name
        with gzip.open(fn, "wt") as g:
            g.write("\n".join(lines) + "\n")
        got = L(fn, tr)
        os.unlink(fn)
        if got != want:
            ok = False; print(f"lineage FAIL: {lines} tracked {tr}: got {got}, want {want}")
    print(f"lineage replay, {len(cases)} hand-made cases: {'PASS' if ok else 'FAIL'}")
    return ok

def main():
    a = sys.argv[1:]
    if a and a[0] == "divlog":
        ok = all([divlog(r) for r in a[1:]])
    elif a and a[0] == "knock" and len(a) == 4:
        ok = knock(*a[1:])
    elif a == ["lineage"]:
        ok = lineage()
    else:
        sys.exit(__doc__)
    sys.exit(0 if ok else 1)

main()
