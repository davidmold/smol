#!/usr/bin/env python3
"""B2b follow-up: does coupling slow the copiers' own copying?

For each world of each arm (t{1,2,3}{cpl,dec}) at steps 2M and 10M: the 5 commonest copier
species present (copier = active species of an exact copy, product == passive, in the 100k
window ending at the step; counts from vesmembers at the step). Each is reacted with itself by
smol-react --self, mutation off, with 20 seeds. Per copier: P(bind), the share of reactions that
end in an exact self-copy, the mean steps of those, and its number of '=' symbols. Per world: the
molecule-weighted mean over the 5. Coupled vs decoupled per table and step: two-sided
Mann-Whitney on the per-world values.

usage: copyspeed.py RUNS_DIR SMOL_REACT OUT_DIR
"""
import gzip, os, re, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
from scipy.stats import mannwhitneyu

RUNS, REACT, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
STEPS = [2000000, 10000000]
SEEDS = range(1, 21)
TOP = 5
LINE = re.compile(r"^(\S+)\s+initiates with (\S+)\s+P\(bind\)=([\d.]+)\s+copier=(\S+)\s+copied=(\S+)\s+steps=(\d+)")


def world(args):
    arm, w = args
    d = os.path.join(RUNS, arm, w)
    counts = {s: {} for s in STEPS}
    with gzip.open(os.path.join(d, "vesmembers.tsv.gz"), "rt") as f:
        for line in f:
            p = line.split("\t")
            s = int(p[0])
            if s in counts and len(p) > 4 and p[4].strip():
                c = counts[s]
                for x in p[4].strip().split(","):
                    c[int(x)] = c.get(int(x), 0) + 1
    copiers = {s: set() for s in STEPS}
    with gzip.open(os.path.join(d, "copies.tsv.gz"), "rt") as f:
        for line in f:
            p = line.split("\t")
            t = int(p[0])
            for s in STEPS:
                if s - 100000 < t <= s and p[2] == p[3]:
                    copiers[s].add(int(p[1]))
    want = {}
    for s in STEPS:
        ranked = sorted(((n, i) for i, n in counts[s].items() if i in copiers[s]), reverse=True)[:TOP]
        want[s] = ranked
    ids = {i for s in STEPS for _, i in want[s]}
    seq = {}
    with gzip.open(os.path.join(d, "species.tsv.gz"), "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p and p[0].isdigit() and int(p[0]) in ids:
                seq[int(p[0])] = p[-1]
    res = {}
    tmp = os.path.join(OUT, "tmp", f"{arm}_{w}")
    os.makedirs(tmp, exist_ok=True)
    for s in STEPS:
        rows = []
        for n, i in want[s]:
            sq = seq[i]
            pf = os.path.join(tmp, f"{s}_{i}.txt")
            with open(pf, "w") as f:
                f.write(f"R s{i} {sq}\n")
            pb, exact, st = None, 0, []
            for k in SEEDS:
                o = subprocess.run([REACT, pf, "20000", "--self", "--seed", str(k)], capture_output=True, text=True).stdout
                ls = o.splitlines()
                for j, l in enumerate(ls):
                    m = LINE.match(l)
                    if m:
                        pb = float(m.group(3))
                        prod = ls[j + 1].split()[-1] if j + 1 < len(ls) and "product" in ls[j + 1] else ""
                        if m.group(4) == f"s{i}" and m.group(5) == f"s{i}" and prod == sq:
                            exact += 1
                            st.append(int(m.group(6)))
                        break
            rows.append((n, pb or 0.0, exact / len(SEEDS), sum(st) / len(st) if st else float("nan"), sq.count("="), len(sq)))
        res[s] = rows
    return arm, w, res


def wmean(rows, k):
    v = [(r[0], r[k]) for r in rows if r[k] == r[k]]
    n = sum(a for a, _ in v)
    return sum(a * b for a, b in v) / n if n else float("nan")


def main():
    os.makedirs(OUT, exist_ok=True)
    arms = [f"t{t}{m}" for t in (1, 2, 3) for m in ("cpl", "dec")]
    jobs = [(a, w) for a in arms for w in sorted(os.listdir(os.path.join(RUNS, a))) if w.startswith("w")]
    with ProcessPoolExecutor(10) as ex:
        out = list(ex.map(world, jobs))
    per = {}
    with open(os.path.join(OUT, "copyspeed_copiers.tsv"), "w") as f:
        f.write("arm\tworld\tstep\tmolecules\tpbind\texact_share\tsteps_exact\tn_eq\tlength\n")
        for arm, w, res in out:
            for s in STEPS:
                for r in res[s]:
                    f.write(f"{arm}\t{w}\t{s}\t" + "\t".join(f"{x:.4g}" if isinstance(x, float) else str(x) for x in r) + "\n")
                per.setdefault((arm, s), []).append([wmean(res[s], k) for k in (1, 2, 3, 4, 5)])
    names = ["P(bind)", "exact self-copy share", "steps per exact self-copy", "'=' per copier", "length"]
    lines = ["Copy speed of the commonest copiers, coupled vs decoupled (per-world molecule-weighted means",
             f"over the top {TOP} copiers; smol-react --self, {len(SEEDS)} seeds; two-sided Mann-Whitney)", ""]
    for t in (1, 2, 3):
        for s in STEPS:
            c, d = per.get((f"t{t}cpl", s), []), per.get((f"t{t}dec", s), [])
            lines.append(f"table {t}, step {s}: {len(c)} coupled, {len(d)} decoupled worlds")
            for k, nm in enumerate(names):
                a = [x[k] for x in c if x[k] == x[k]]
                b = [x[k] for x in d if x[k] == x[k]]
                if a and b:
                    p = mannwhitneyu(a, b, alternative="two-sided").pvalue
                    ma, mb = sorted(a)[len(a) // 2], sorted(b)[len(b) // 2]
                    lines.append(f"  {nm:28s} median coupled {ma:9.3f}  decoupled {mb:9.3f}  ratio {ma / mb if mb else float('nan'):.3f}  p {p:.3g}")
            lines.append("")
    txt = "\n".join(lines)
    print(txt)
    with open(os.path.join(OUT, "copyspeed_results.txt"), "w") as f:
        f.write(txt + "\n")


if __name__ == "__main__":
    main()
