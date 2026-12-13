#!/usr/bin/env python3
"""Two to Tango T1 screen (docs/two_to_tango.md section 4): which replicators can work in which
conditions. For each of the 81 POINTERS conditions, POINTERS_WEND 0 and 1, and each candidate
seed (the classic seed, e57, e21, e32, e36 from designs/evolved.txt; the cross pair A/B from
designs/cross.txt; optional extra molecules from a private file, never committed):

  self-reaction (smol-react --self --pointers abcd [--wend], seeds 1-20, mutation off): P(bind);
  per seed, a pass = the reaction ends (not the step cap) with an exact copy among the products
  and net gain (Part B rule: more than 2 exact molecules among the products and the two final
  reactants, i.e. more out than in); steps per copy over passing seeds; and the commonest outcome
  of failing seeds (what it makes instead);
  cross pair: A with B both ways (each initiating), the same rule over A's and B's sequences
  (a pass: ends, an exact copy of the partner made, and more than 2 exact A or B molecules out).

Viable = P(bind) > 0 and passes in >= 15 of 20 seeds.

Writes OUT/screen.tsv (one row per condition x WEND x seed molecule) and OUT/summary.txt: the
81-row table per seed molecule (viable, steps per copy, what it makes instead), conditions where
no seed is viable, conditions where POINTERS_WEND changes the answer, and groups of conditions
that behave identically on every seed (identical smol-react output for every molecule, seed and
WEND value; candidates for symmetry, not claimed as equivalent).

    screen.py REACT_BINARY DESIGNS_DIR OUT [EXTRA_PAIRS_FILE]   (ends with "done")
"""
import collections
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

EXE, DES, OUT = sys.argv[1:4]
EXTRA = sys.argv[4] if len(sys.argv) > 4 else None
SEEDS = range(1, 21)
NEED = 15
CONDS = [f"{i}{r}{w}{f}" for i in "123" for r in "123" for w in "123" for f in "123"]
SELF = ["seed", "e57", "e21", "e32", "e36"]


def name(c):
    return f"I{c[0]}R{c[1]}W{c[2]}F{c[3]}"


def read_pairs(path):
    t = open(path).read().split()
    return [(t[i + 1], t[i + 2]) for i in range(0, len(t) - 2, 3) if t[i] in ("R", "P")]


ev = dict(read_pairs(os.path.join(DES, "evolved.txt")))
cross = dict(read_pairs(os.path.join(DES, "cross.txt")))
mols = [(n, ev[n]) for n in SELF]
if EXTRA:
    mols += read_pairs(EXTRA)
os.makedirs(OUT, exist_ok=True)
tmp = tempfile.mkdtemp()
selff = os.path.join(tmp, "self.txt")
with open(selff, "w") as f:
    for n, s in mols:
        f.write(f"R {n} {s}\n")
crossf = os.path.join(tmp, "cross.txt")
with open(crossf, "w") as f:
    f.write(f"R A {cross['A']}\nR B {cross['B']}\n")

HEAD = re.compile(r"^(\S+)\s+initiates with (\S+)\s+P\(bind\)=([0-9.]+)\s+copier=\S+\s+copied=\S+\s+steps=(\d+)\s+(.*)$")


def parse(text):
    """smol-react --final output -> list of (x, y, pbind, steps, end, products, final_act, final_pas)"""
    out = []
    cur = None
    for l in text.splitlines():
        m = HEAD.match(l)
        if m:
            cur = [m.group(1), m.group(2), float(m.group(3)), int(m.group(4)), m.group(5).strip(), [], "", ""]
            out.append(cur)
            continue
        s = l.strip()
        if cur is None:
            continue
        if s.startswith("-> product"):
            cur[5].append(s.split()[-1])
        elif s.startswith("final act="):
            fm = re.match(r"final act=(\S+) pas=(\S+)", s)
            cur[6], cur[7] = fm.group(1), fm.group(2)
    return out


def react(path, cond, wend, seed, self_only):
    a = [EXE, path, "20000", "--final", "--seed", str(seed), "--pointers", cond]
    if wend:
        a.append("--wend")
    if self_only:
        a.append("--self")
    return subprocess.run(a, capture_output=True, text=True, check=True).stdout


def outcome(r, seqs, copied):
    """pass?, exact copies of `copied`, what it made (for failures)"""
    _, _, pb, steps, end, prods, fa, fp = r
    exact = sum(1 for q in prods if q == copied)
    total = sum(1 for q in prods + [fa, fp] if q in seqs)
    ended = not end.startswith("ran out")
    ok = pb > 0 and ended and exact > 0 and total > 2
    if ok:
        what = "copy"
    elif not ended:
        what = "step cap"
    elif not prods:
        what = "no product"
    elif exact > 0:
        what = "copy, no net gain"
    else:
        lens = sorted({len(q) for q in prods})
        what = "other product (len " + ",".join(map(str, lens[:3])) + ")"
    return ok, exact, steps, what


def job(args):
    cond, wend, seed = args
    return (cond, wend, seed, react(selff, cond, wend, seed, True), react(crossf, cond, wend, seed, False))


jobs = [(c, w, s) for c in CONDS for w in (0, 1) for s in SEEDS]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
    res = list(ex.map(job, jobs))
seqs = dict(mols)
rows = {}
sig = collections.defaultdict(list)
for cond, wend, seed, so, co in res:
    sig[cond].append((wend, seed, re.sub(r"steps/s.*", "", so), co))
    for r in parse(so):
        n = r[0]
        rows.setdefault((cond, wend, n), []).append((r[2],) + outcome(r, {seqs[n]}, seqs[n]))
    for r in parse(co):
        if r[0] != r[1]:
            k = f"{r[0]}->{r[1]}"
            rows.setdefault((cond, wend, k), []).append((r[2],) + outcome(r, {cross["A"], cross["B"]}, cross[r[1]]))
names = [n for n, _ in mols] + ["A->B", "B->A"]
viable = {}
with open(os.path.join(OUT, "screen.tsv"), "w") as f:
    f.write("condition\twend\tmolecule\tpbind\tpasses\tviable\tsteps_per_copy\tinstead\n")
    for cond in CONDS:
        for wend in (0, 1):
            for n in names:
                rs = rows.get((cond, wend, n), [])
                pb = rs[0][0] if rs else 0.0
                passes = sum(1 for x in rs if x[1])
                cop = sum(x[2] for x in rs if x[1])
                spc = sum(x[3] for x in rs if x[1]) / cop if cop else float("nan")
                fails = collections.Counter(x[4] for x in rs if not x[1])
                inst = "; ".join(f"{k} {v}" for k, v in fails.most_common(2))
                v = pb > 0 and passes >= NEED
                viable[(cond, wend, n)] = v
                f.write(f"{name(cond)}\t{wend}\t{n}\t{pb:.3f}\t{passes}\t{int(v)}\t{spc:.1f}\t{inst}\n")
with open(os.path.join(OUT, "summary.txt"), "w") as f:
    f.write(f"T1 screen: 81 conditions x WEND 0/1 x {len(names)} seed molecules (cross pair both ways), seeds 1-20, "
            f"viable = P(bind) > 0 and >= {NEED}/20 passes\n\n")
    f.write("viable per condition (V = viable; WEND 0 / WEND 1):\n")
    f.write("condition\t" + "\t".join(names) + "\tany\n")
    for cond in CONDS:
        cells = []
        for n in names:
            cells.append("".join("V" if viable[(cond, w, n)] else "." for w in (0, 1)))
        anyv = "".join("V" if any(viable[(cond, w, n)] for n in names) else "." for w in (0, 1))
        f.write(name(cond) + "\t" + "\t".join(cells) + "\t" + anyv + "\n")
    for w in (0, 1):
        none = [name(c) for c in CONDS if not any(viable[(c, w, n)] for n in names)]
        f.write(f"\nno viable seed, WEND {w}: {len(none)}: {' '.join(none)}\n")
    for n in names:
        f.write(f"viable conditions, {n}: WEND 0 {sum(viable[(c, 0, n)] for c in CONDS)}, WEND 1 {sum(viable[(c, 1, n)] for c in CONDS)}\n")
    ch = [(name(c), n) for c in CONDS for n in names if viable[(c, 0, n)] != viable[(c, 1, n)]]
    f.write(f"\nPOINTERS_WEND changes the answer: {len(ch)} (condition, molecule): {' '.join(f'{a}/{b}' for a, b in ch)}\n")
    groups = collections.defaultdict(list)
    for c in CONDS:
        groups[repr(sorted(sig[c]))].append(name(c))
    multi = sorted((g for g in groups.values() if len(g) > 1), key=len, reverse=True)
    f.write(f"\nconditions with identical smol-react output for every molecule, seed and WEND value: {len(multi)} groups "
            f"of 2+ ({sum(len(g) for g in multi)} conditions), {len(groups) - len(multi)} conditions unique\n")
    for g in multi:
        f.write("  " + " ".join(g) + "\n")
print(open(os.path.join(OUT, "summary.txt")).read())
print("done")
