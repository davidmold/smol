#!/usr/bin/env python3
"""Two to Tango T1 screen (docs/two_to_tango.md section 4): which replicators can work in which
conditions. For each of the 81 POINTERS conditions, each applicable start option, and each
candidate seed (the classic seed, e57, e21, e32, e36 from designs/evolved.txt; the cross pair A/B
from designs/cross.txt; optional extra molecules from a file, e.g. Simon's, in designs/):

Start options: plain (both off); WEND (POINTERS_WEND 1) where W is fixed; FEND (POINTERS_FEND 1)
where F is fixed; WEND+FEND where both are. WEND does nothing to a toggleable W and FEND nothing to
a toggleable F, so the other combinations duplicate the plain run and are skipped.

  self-reaction (smol-react --self --pointers abcd [--wend] [--fend], seeds 1-20, mutation off):
  P(bind); per seed, a pass = the reaction ends (not the step cap) with an exact copy among the
  products and net gain (Part B rule: more than 2 exact molecules among the products and the two
  final reactants, i.e. more out than in); steps per copy over passing seeds; the commonest outcome
  of failing seeds (what it makes instead);
  cross pair: A with B both ways (each initiating), the same rule over A's and B's sequences (a
  pass: ends, an exact copy of the partner made, more than 2 exact A or B molecules out).

Viable (self-copies) = P(bind) > 0 and passes in >= 15 of 20 seeds.

Writes OUT/screen.tsv (one row per condition x option x molecule) and OUT/summary.txt: per
condition and molecule, viable with the plain start, else the start options that rescue it;
counts per molecule and option; conditions with no viable seed (plain, and under any option);
options that break a plain-viable molecule; groups of conditions that behave identically on every
seed (identical smol-react output, plain start: candidates for symmetry, not claimed as
equivalent); and Simon's 16 LOCK_TOGGLE conditions (digits 1 and 2 only), named L_<locked letters>
as well. Conditions are named as in the spec: digit 0 = fixed on the partner's strand (side 0),
1 = fixed on the own strand (side 1), 2 = toggleable (I1R0W1F2 = POINTERS 1012; default 2222).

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
CONDS = [f"{i}{r}{w}{f}" for i in "012" for r in "012" for w in "012" for f in "012"]
SELF = ["seed", "e57", "e21", "e32", "e36"]
OPTS = {"plain": [], "WEND": ["--wend"], "FEND": ["--fend"], "WEND+FEND": ["--wend", "--fend"]}


def name(c):
    return f"I{c[0]}R{c[1]}W{c[2]}F{c[3]}"


def lname(c):
    """LOCK_TOGGLE name of a condition with digits 1 and 2 only: L_ + the letters locked on the own strand"""
    return "L_" + ("".join(x for x, d in zip("IRWF", c) if d == "1") or "-")


def options(c):
    o = ["plain"]
    if c[2] != "2":
        o.append("WEND")
    if c[3] != "2":
        o.append("FEND")
    if c[2] != "2" and c[3] != "2":
        o.append("WEND+FEND")
    return o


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
    """smol-react --final output -> [x, y, pbind, steps, end, products, final_act, final_pas]"""
    out, cur = [], None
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


def react(path, cond, opt, seed, self_only):
    a = [EXE, path, "20000", "--final", "--seed", str(seed), "--pointers", cond] + OPTS[opt]
    if self_only:
        a.append("--self")
    return subprocess.run(a, capture_output=True, text=True, check=True).stdout


def outcome(r, seqs, copied):
    """pass?, exact copies of `copied`, steps, what it made (failures)"""
    _, _, pb, steps, end, prods, fa, fp = r
    exact = sum(1 for q in prods if q == copied)
    total = sum(1 for q in prods + [fa, fp] if q in seqs)
    ended = not end.startswith("ran out")
    ok = pb > 0 and ended and exact > 0 and total > 2
    if ok:
        what = "copy"
    elif pb <= 0:
        what = "no bind"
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
    cond, opt, seed = args
    return (cond, opt, seed, react(selff, cond, opt, seed, True), react(crossf, cond, opt, seed, False))


jobs = [(c, o, s) for c in CONDS for o in options(c) for s in SEEDS]
with ThreadPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
    res = list(ex.map(job, jobs))
seqs = dict(mols)
rows = {}
sig = collections.defaultdict(list)
for cond, opt, seed, so, co in res:
    if opt == "plain":
        sig[cond].append((seed, so, co))
    for r in parse(so):
        rows.setdefault((cond, opt, r[0]), []).append((r[2],) + outcome(r, {seqs[r[0]]}, seqs[r[0]]))
    for r in parse(co):
        if r[0] != r[1]:
            rows.setdefault((cond, opt, f"{r[0]}->{r[1]}"), []).append((r[2],) + outcome(r, {cross["A"], cross["B"]}, cross[r[1]]))
names = [n for n, _ in mols] + ["A->B", "B->A"]
V = {}
with open(os.path.join(OUT, "screen.tsv"), "w") as f:
    f.write("condition\tstart\tmolecule\tpbind\tpasses\tviable\tsteps_per_copy\tinstead\n")
    for c in CONDS:
        for o in options(c):
            for n in names:
                rs = rows.get((c, o, n), [])
                pb = rs[0][0] if rs else 0.0
                passes = sum(1 for x in rs if x[1])
                cop = sum(x[2] for x in rs if x[1])
                spc = sum(x[3] for x in rs if x[1]) / cop if cop else float("nan")
                fails = collections.Counter(x[4] for x in rs if not x[1])
                inst = "; ".join(f"{k} {v}" for k, v in fails.most_common(2))
                V[(c, o, n)] = pb > 0 and passes >= NEED
                f.write(f"{name(c)}\t{o}\t{n}\t{pb:.3f}\t{passes}\t{int(V[(c, o, n)])}\t{spc:.1f}\t{inst}\n")


def cell(c, n):
    if V[(c, "plain", n)]:
        return "V"
    r = [o for o in options(c)[1:] if V[(c, o, n)]]
    return "+" + ",".join(r) if r else "."


with open(os.path.join(OUT, "summary.txt"), "w") as f:
    f.write(f"T1 screen: 81 conditions, start options plain / WEND (W fixed) / FEND (F fixed) / WEND+FEND (both "
            f"fixed), {len(names)} seed molecules (cross pair both ways), seeds 1-20; viable = P(bind) > 0 and "
            f">= {NEED}/20 passes\n\n")
    f.write("per condition: V = self-copies with the plain start; +OPT = fails plain, rescued by these start "
            "options; . = not viable under any applicable start\n")
    f.write("condition\t" + "\t".join(names) + "\n")
    for c in CONDS:
        f.write(name(c) + "\t" + "\t".join(cell(c, n) for n in names) + "\n")
    f.write("\nviable conditions per molecule (of 81): plain; rescued by WEND / FEND / WEND+FEND (counted where "
            "plain fails); viable under some start\n")
    for n in names:
        pl = sum(V[(c, "plain", n)] for c in CONDS)
        resc = {o: sum(1 for c in CONDS if o in options(c) and not V[(c, "plain", n)] and V[(c, o, n)]) for o in ("WEND", "FEND", "WEND+FEND")}
        anyv = sum(1 for c in CONDS if any(V[(c, o, n)] for o in options(c)))
        f.write(f"  {n}: plain {pl}; rescued: WEND {resc['WEND']}, FEND {resc['FEND']}, WEND+FEND {resc['WEND+FEND']}; any start {anyv}\n")
    none_pl = [name(c) for c in CONDS if not any(V[(c, "plain", n)] for n in names)]
    none_any = [name(c) for c in CONDS if not any(V[(c, o, n)] for o in options(c) for n in names)]
    f.write(f"\nno viable seed with the plain start: {len(none_pl)}: {' '.join(none_pl)}\n")
    f.write(f"no viable seed under any start option: {len(none_any)}: {' '.join(none_any)}\n")
    resc_c = [(name(c), n, [o for o in options(c)[1:] if V[(c, o, n)]]) for c in CONDS for n in names if not V[(c, "plain", n)] and any(V[(c, o, n)] for o in options(c)[1:])]
    f.write(f"\nrescues (condition, molecule: options): {len(resc_c)}\n")
    for a, b, os_ in resc_c:
        f.write(f"  {a} {b}: {','.join(os_)}\n")
    brk = [(name(c), n, o) for c in CONDS for n in names for o in options(c)[1:] if V[(c, "plain", n)] and not V[(c, o, n)]]
    f.write(f"\nstart options that break a plain-viable molecule: {len(brk)}: {' '.join(f'{a}/{b}/{o}' for a, b, o in brk)}\n")
    groups = collections.defaultdict(list)
    for c in CONDS:
        groups[repr(sorted(sig[c]))].append(name(c))
    multi = sorted((g for g in groups.values() if len(g) > 1), key=len, reverse=True)
    f.write(f"\nconditions with identical smol-react output (plain start) for every molecule and seed: {len(multi)} groups "
            f"of 2+ ({sum(len(g) for g in multi)} conditions), {len(groups) - len(multi)} conditions unique\n")
    for g in multi:
        f.write("  " + " ".join(g) + "\n")
    simon = [c for c in CONDS if set(c) <= {"1", "2"}]
    simon.sort(key=lambda c: (-c.count("1"), [-int(d == "1") for d in c]))
    f.write(f"\nSimon's {len(simon)} conditions (LOCK_TOGGLE: each pointer locked on the own strand, 1, or toggleable, 2): "
            "the seeds viable in each, by start option (WEND / FEND apply where W / F is locked)\n")
    f.write("LOCK_TOGGLE\tcondition\t" + "\t".join(OPTS) + "\n")
    for c in simon:
        cols = [" ".join(n for n in names if V[(c, o, n)]) or "none" if o in options(c) else "n/a" for o in OPTS]
        f.write(f"{lname(c)}\t{name(c)}\t" + "\t".join(cols) + "\n")
print(open(os.path.join(OUT, "summary.txt")).read())
print("done")
