#!/usr/bin/env python3
"""Neutral drift null for the family metrics.

    neutral_null.py RUN_DIR OUT_DIR [--start 300000] [--end 1000000] [--seed 1]

Starts from the run's actual population at --start and continues it as a neutral Moran
process: each step about N*DECAY molecules die at random and are replaced by copies of
randomly chosen survivors, with no regard to sequence. A copy is a new species with
probability r, the run's own rate of new species per replacement over the 100k steps
before --start, by one substitution, insertion or deletion at a random position.

Writes popdy001.dat and species.tsv in OUT_DIR in the simulator's formats, so
families.py and window_novelty.py run on it unchanged. Same population size, same
turnover, same rate of new sequences: only selection is missing.
"""
import argparse, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from families import load_species, read_popdy

ap = argparse.ArgumentParser()
ap.add_argument("run"); ap.add_argument("out")
ap.add_argument("--start", type=int, default=300000)
ap.add_argument("--end", type=int, default=1000000)
ap.add_argument("--decay", type=float, default=0.0005)
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--bounds", default=None, help="comma-separated window bounds b_0..b_n: write popdy rows at "
                "lang_readouts.sample_steps(bounds) (100 samples per window) instead of every 1000 steps")
ap.add_argument("--calib", type=int, default=100000, help="calibrate r over this many steps before --start (Part A: 100000; language search: one generation-matched window)")
ap.add_argument("--placed", action="store_true", help="calibrate r from new species whose first product was placed (needs OFFSPRINGLOG copies.tsv)")
ap.add_argument("--lang", default=None, help="language code CAKO (docs/language_search.md): mutate with the language's own kernel "
                "(substitution to a neighbour in its order, insertion of a uniform symbol of its alphabet, deletion; 2:1:1) "
                "instead of Part A's (uniform substitution, insertion, deletion over the observed alphabet; 1:1:1)")
ap.add_argument("--rpoint", type=float, default=None, metavar="MUTATE",
                help="point-mutation null (David, 13 Dec 2026): a copy of a molecule of length L is a mutant with "
                "probability 2 x MUTATE x L, instead of the calibrated r (which also counts reactants changed in "
                "place and non-mutational products). r is still calibrated and printed, for comparison")
a = ap.parse_args()
rng = random.Random(a.seed)

seq, birth = load_species(a.run)
pop0 = read_popdy(a.run, 1000)
counts = pop0.get(a.start)
if not counts:
    sys.exit(f"no population at step {a.start}")
N = sum(counts.values())
if a.placed:
    import gzip as _gz
    _op = lambda p: open(p) if os.path.exists(p) else _gz.open(p + ".gz", "rt")
    first = {}
    for l in _op(os.path.join(a.run, "copies.tsv")):
        r = l.rstrip("\n").split("\t")
        if len(r) > 6 and int(r[6]) > 0:
            first.setdefault(int(r[3]), int(r[0]))
    # a species counts as born when its first placed product is logged (rows are per 1000 steps)
    born = sum(1 for s, t in first.items() if a.start - a.calib < t <= a.start and birth.get(s, 0) > a.start - a.calib - 1000)
else:
    born = sum(1 for b in birth.values() if a.start - a.calib < b <= a.start)
r = born / (N * a.decay * a.calib)
alphabet = sorted({ch for s in seq.values() for ch in s})
print(f"N={N} new species in previous {a.calib}={born} r={r:.4f} alphabet={len(alphabet)}", flush=True)
if a.rpoint is not None:
    print(f"rpoint: mutant with probability 2 x {a.rpoint} x L per copy (calibrated r not used)", flush=True)

pop = [s for s, c in counts.items() for _ in range(c)]
seq_id = {}
for s in set(pop):
    seq_id.setdefault(seq[s], s)
next_id = max(seq) + 1
os.makedirs(a.out, exist_ok=True)
sp_out = open(os.path.join(a.out, "species.tsv"), "w")
for s in sorted(set(pop)):
    sp_out.write(f"{s}\t{birth.get(s, 0)}\t-1\t-1\t{seq[s]}\n")
pd_out = open(os.path.join(a.out, "popdy001.dat"), "w")
# earlier history, so windows before --start look like the real run
for t, sp in pop0.items():
    if t < a.start:
        for s, c in sorted(sp.items()):
            pd_out.write(f"{t},{s},{c}\n")
            if s not in seq_id.values():
                pass
known = set(pop)
for t, sp in pop0.items():
    if t < a.start:
        for s in sp:
            if s not in known:
                known.add(s); sp_out.write(f"{s}\t{birth.get(s, 0)}\t-1\t-1\t{seq[s]}\n")

KEY33 = "ABC$DEF%GH^IJK?LMN}OPQ>RST=UVWXYZ"
KEY34 = "ABC$DEF%GH^IJK?LMN}OPQ>RST=UVW+XYZ"


def lang_kernel(code):
    """(alphabet in table order, neighbours) of language CODE, as symbols.rs Table::for_lang."""
    fine = code[0] == "2"
    key = KEY34 if fine else KEY33
    if code[3] == "1":
        order = ("$%^?}>=+" if fine else "$%^?}>=") + "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    else:
        order = key
    n = len(order)
    nb = {}
    for i, c in enumerate(order):
        a, b = order[(i - 1) % n], order[(i + 1) % n]
        nb[c] = (a, b) if key.index(a) < key.index(b) else (b, a)
    return key, nb


if a.lang:
    lkey, lnb = lang_kernel(a.lang)


def mutate(x):
    if a.lang:
        # the language's kernel: substitution 1/2 (a random neighbour), insertion 1/4 (after a
        # random position, as copying inserts), deletion 1/4
        if not x:
            return rng.choice(lkey)
        i = rng.randrange(len(x)); u = rng.random()
        if u < 0.5:
            return x[:i] + rng.choice(lnb[x[i]]) + x[i + 1:]
        if u < 0.75:
            return x[:i + 1] + rng.choice(lkey) + x[i + 1:]
        return x[:i] + x[i + 1:] if len(x) > 1 else x
    k = rng.randrange(3); i = rng.randrange(len(x)) if x else 0
    if k == 0 and x:
        return x[:i] + rng.choice(alphabet) + x[i + 1:]
    if k == 1 or not x:
        return x[:i] + rng.choice(alphabet) + x[i:]
    return x[:i] + x[i + 1:] if len(x) > 1 else x

if a.bounds:
    from lang_readouts import sample_steps
    write_at = sample_steps([int(x) for x in a.bounds.split(",")])
else:
    write_at = None
lam = N * a.decay
exact_first = {}
for t in range(a.start, a.end + 1):
    if (t in write_at) if write_at is not None else (t % 1000 == 0):
        c = {}
        for s in pop:
            c[s] = c.get(s, 0) + 1
        for s, n in sorted(c.items()):
            pd_out.write(f"{t},{s},{n}\n")
    # Poisson(lam) replacements; lam is ~5 so a simple loop is fine
    k = 0; p = rng.random(); L = 2.718281828 ** (-lam); acc = L; cum = L
    while p > cum:
        k += 1; acc *= lam / k; cum += acc
    for _ in range(k):
        d = rng.randrange(N); par = pop[rng.randrange(N)]
        if rng.random() < (r if a.rpoint is None else 2 * a.rpoint * len(seq[par])):
            ns = mutate(seq[par])
            sid = seq_id.get(ns)
            if sid is None:
                sid = next_id; next_id += 1
                seq[sid] = ns; seq_id[ns] = sid
                sp_out.write(f"{sid}\t{t}\t{par}\t{par}\t{ns}\n")
            pop[d] = sid
        else:
            pop[d] = par
            if par not in exact_first:
                exact_first[par] = t
sp_out.close(); pd_out.close()
# species copied without mutation (the null's "made by an exact copy"), first step: lang_readouts'
# heritable filter reads it (David, 11 Dec 2026)
with open(os.path.join(a.out, "exact.tsv"), "w") as f:
    f.writelines(f"{sp}\t{t}\n" for sp, t in sorted(exact_first.items()))
print("done", flush=True)
