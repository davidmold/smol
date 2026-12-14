#!/usr/bin/env python3
"""Two to Tango self-replicator robustness checks (CPU, smol-react; no arena runs).

  robust.py mutants SMOL_REACT COND OUT NAME=SEQ...
      every single-point mutant of each molecule (substitution by each of the other 32 symbols,
      insertion of each of the 33 symbols at each position, deletion of each symbol; duplicates
      removed), each reacted with a copy of itself (smol-react --self --final --align), seeds 1-20,
      mutation off, POINTERS COND. Per mutant: binds the intended way (its pointers start where the
      original's do, shifted by one past an insertion or deletion), passes per seed (the T1 rule:
      P(bind) > 0, the reaction ends, an exact copy of itself among the products, more than 2
      exact copies out: net gain), viable (>= 15 of 20). Writes OUT/<name>.<cond>.tsv and a summary.
  robust.py cross SMOL_REACT COND OUT NAME=SEQ...
      every ordered pair (the first initiates; smol-react pairs both ways), seeds 1-20: P(bind),
      and how many reactions produced an exact copy of the initiator, of the partner, or something
      else. Writes OUT/cross.<cond>.tsv.

Both end with "done". Env SR_FLAGS: extra smol-react flags for every reaction (e.g. "--wend" or the
pzero-scratch "--zero"); unset, nothing is added. One smol-react call per seed processes every molecule, so molecules share
that seed's generator stream (the draws a molecule gets depend on the ones before it; each
reaction still uses fresh draws, so per-molecule rates are unbiased).
"""
import collections
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

KEY = "ABC$DEF%GH^IJK?LMN}OPQ>RST=UVWXYZ"
SEEDS = range(1, 21)
NEED = 15
AL = re.compile(r"^  align (\S+) (\S+): s1=(\d+) e1=\d+ s2=(\d+) e2=\d+ score=([0-9.]+)")
HEAD = re.compile(r"^(\S+)\s+initiates with (\S+)\s+P\(bind\)=([0-9.]+)\s+copier=\S+\s+copied=\S+\s+steps=(\d+)\s+(.*)$")


def parse(text):
    """-> [(x, y, act_idx, pas_idx, pbind, steps, end, products, final_act, final_pas)]"""
    out, al, cur = [], None, None
    for line in text.splitlines():
        m = AL.match(line)
        if m:
            s1, s2 = int(m.group(3)), int(m.group(4))
            al = (s1, s2) if s1 >= s2 else (s2, s1)
            continue
        m = HEAD.match(line)
        if m:
            cur = [m.group(1), m.group(2), al[0], al[1], float(m.group(3)), int(m.group(4)), m.group(5).strip(), [], "", ""]
            out.append(cur)
            continue
        s = line.strip()
        if cur and s.startswith("-> product"):
            cur[7].append(s.split()[-1])
        elif cur and s.startswith("final act="):
            f = re.match(r"final act=(\S+) pas=(\S+)", s)
            cur[8], cur[9] = f.group(1), f.group(2)
    return out


def run(exe, path, cond, seed, self_only):
    a = [exe, path, "20000", "--final", "--align", "--seed", str(seed), "--pointers", cond] + os.environ.get("SR_FLAGS", "").split()
    if self_only:
        a.append("--self")
    return parse(subprocess.run(a, capture_output=True, text=True, check=True).stdout)


def passed(r, x):
    pb, end, prods, fa, fp = r[4], r[6], r[7], r[8], r[9]
    exact = sum(1 for p in prods if p == x)
    total = exact + (fa == x) + (fp == x)
    return pb > 0 and not end.startswith("ran out") and exact > 0 and total > 2


def mutants(x):
    out = {}
    for i, c in enumerate(x):
        for k in KEY:
            if k != c:
                out.setdefault(x[:i] + k + x[i + 1:], ("sub", i))
        out.setdefault(x[:i] + x[i + 1:], ("del", i))
    for i in range(len(x) + 1):
        for k in KEY:
            out.setdefault(x[:i] + k + x[i:], ("ins", i))
    out.pop(x, None)
    return out


def shifted(pos, kind, q):
    if kind == "ins" and q <= pos:
        return pos + 1
    if kind == "del" and q < pos:
        return pos - 1
    return pos


def cmd_mutants(exe, cond, outdir, mols):
    os.makedirs(outdir, exist_ok=True)
    summary = []
    for name, x in mols:
        ref = run(exe, write(outdir, f"{name}.ref", [(name, x)]), cond, 1, True)[0]
        a0, p0 = ref[2], ref[3]
        mu = mutants(x)
        seqs = list(mu)
        path = write(outdir, f"{name}.mut", [(f"m{i}", s) for i, s in enumerate(seqs)])
        with ThreadPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
            res = list(ex.map(lambda s: run(exe, path, cond, s, True), SEEDS))
        rows = []
        stats = collections.defaultdict(collections.Counter)
        for i, s in enumerate(seqs):
            kind, q = mu[s]
            rs = [res[k][i] for k in range(len(SEEDS))]
            assert all(r[0] == f"m{i}" for r in rs)
            intended = (rs[0][2], rs[0][3]) == (shifted(a0, kind, q), shifted(p0, kind, q))
            n = sum(passed(r, s) for r in rs)
            v = rs[0][4] > 0 and n >= NEED
            rows.append(f"{kind}\t{q}\t{s}\t{rs[0][2]}\t{rs[0][3]}\t{int(intended)}\t{rs[0][4]:.3f}\t{n}\t{int(v)}")
            for key in (kind, "all"):
                st = stats[key]
                st["n"] += 1
                st["intended"] += intended
                st["viable"] += v
                st["intended_viable"] += intended and v
                st["passes"] += n
        with open(os.path.join(outdir, f"{name}.{cond}.tsv"), "w") as f:
            f.write("kind\tpos\tseq\tact_idx\tpas_idx\tintended\tpbind\tpasses\tviable\n" + "\n".join(rows) + "\n")
        for key in ("all", "sub", "ins", "del"):
            st = stats[key]
            summary.append(f"{name}\t{cond}\t{len(x)}\t{key}\t{st['n']}\t{st['intended'] / st['n']:.3f}\t"
                           f"{st['viable'] / st['n']:.3f}\t{st['intended_viable'] / st['n']:.3f}\t{st['passes'] / (20 * st['n']):.3f}")
        print(summary[-4], flush=True)
    with open(os.path.join(outdir, f"summary.{cond}.tsv"), "w") as f:
        f.write("molecule\tcond\tlen\tkind\tn\tintended_binding\tviable\tintended_and_viable\tmean_pass_rate\n" + "\n".join(summary) + "\n")
    print("\n".join(summary))


def cmd_cross(exe, cond, outdir, mols):
    os.makedirs(outdir, exist_ok=True)
    path = write(outdir, "cross", mols)
    seq = dict(mols)
    with ThreadPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
        res = list(ex.map(lambda s: run(exe, path, cond, s, False), SEEDS))
    agg = collections.defaultdict(collections.Counter)
    pb = {}
    for rs in res:
        for r in rs:
            x, y = r[0], r[1]
            pb[(x, y)] = r[4]
            c = agg[(x, y)]
            c["n"] += 1
            px = sum(1 for p in r[7] if p == seq[x])
            py = sum(1 for p in r[7] if p == seq[y]) if y != x else 0
            other = sum(1 for p in r[7] if p not in (seq[x], seq[y]))
            c["copies_initiator"] += px > 0
            c["copies_partner"] += py > 0
            c["other_product"] += other > 0
            c["nothing"] += not r[7]
    rows = ["initiator\tpartner\tpbind\treactions\texact_initiator\texact_partner\tother_product\tno_product"]
    for (x, y), c in agg.items():
        rows.append(f"{x}\t{y}\t{pb[(x, y)]:.3f}\t{c['n']}\t{c['copies_initiator']}\t{c['copies_partner']}\t{c['other_product']}\t{c['nothing']}")
    with open(os.path.join(outdir, f"cross.{cond}.tsv"), "w") as f:
        f.write("\n".join(rows) + "\n")
    print("\n".join(rows))


def write(outdir, stem, mols):
    p = os.path.join(outdir, stem + ".txt")
    with open(p, "w") as f:
        for n, s in mols:
            f.write(f"R {n} {s}\n")
    return p


if __name__ == "__main__":
    mode, exe, cond, outdir = sys.argv[1:5]
    mols = [tuple(a.split("=", 1)) for a in sys.argv[5:]]
    {"mutants": cmd_mutants, "cross": cmd_cross}[mode](exe, cond, outdir, mols)
    print("done")
