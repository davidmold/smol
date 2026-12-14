#!/usr/bin/env python3
"""What replicates in an L2 language (David, 11 Dec 2026; first for 2010).

    probe_lang.py traj  LANGDIR OUT.tsv [--bin 100000]
    probe_lang.py late  LANGDIR OUTDIR --from T0 --to T1 --screen SMOL_SCREEN --react SMOL_REACT

traj: per bin, medians over the worlds alive at the end of the run (log reaches NSTEPS) of: mean
  population; per molecule per 1000 steps, exact placed copies (product == template or maker, the
  section 4 generation measure), all placed products, all products; median molecule length at the
  bin's end (popdy row x species.tsv lengths).
late: in [T0, T1), for the surviving worlds:
  - edit distance product -> template over placed products (0 / product == maker / 1 / 2 / 3+),
    and the length change, weighted by placed count;
  - the 3 most abundant species at T1 in each world: smol-react (mutation off) on them (self and
    cross), and smol-screen --viability;
  - A_w species in [T0, T1) (>= 1% and >= 20 molecules at a sample; samples every 100 per window,
    the resampling rule of 11 Dec): the fraction passing smol-screen --viability (plain and
    abundance-weighted).
"""
import argparse, bisect, collections, gzip, os, statistics, subprocess, sys, tempfile
from rapidfuzz.distance import Levenshtein


def op(d, f):
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def conf(d):
    c = {}
    for l in open(os.path.join(d, "run.conf")):
        f = l.split()
        if len(f) >= 2:
            c[f[0]] = f[1]
    return c


def worlds(d):
    return sorted((os.path.join(d, x) for x in os.listdir(d) if x[0] == "w" and x[1:].isdigit()), key=lambda p: int(os.path.basename(p)[1:]))


def species(d):
    seq = {}
    for l in op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5 and f[0].isdigit():
            seq[int(f[0])] = f[4]
    return seq


def popdy_rows(d, keep):
    """{t: {species: count}} for t in keep (a set of steps)"""
    out = collections.defaultdict(dict)
    for l in op(d, "popdy001.dat"):
        f = l.split(",")
        if len(f) < 3:
            continue
        t = int(f[0])
        if t in keep:
            out[t][int(f[1])] = int(f[2])
    return out


def last_step(d):
    t = 0
    for l in op(d, "popdy001.dat"):
        t = l.split(",", 1)[0]
    return int(t)


def survivors(lang):
    ws = [d for d in worlds(lang) if int(os.path.basename(d)[1:]) < 60]   # the L2 cohort k = 0..59
    n = int(conf(ws[0])["NSTEPS"])
    cache = os.environ.get("LR_CACHE")
    def last(d):
        p = os.path.join(cache or "", os.path.basename(os.path.normpath(lang)), os.path.basename(d) + ".v2.tsv")
        if cache and os.path.exists(p):
            *_, l = open(p)
            return int(l.split("\t")[0])
        return last_step(d)
    return [d for d in ws if last(d) >= n], n


def traj_world(args):
    d, n, B = args
    pop = {}
    for l in op(d, "popdy001.dat"):
        f = l.split(",")
        if len(f) >= 3 and int(f[0]) % 1000 == 0:
            t = int(f[0]); pop[t] = pop.get(t, 0) + int(f[2])
    ex = collections.Counter(); pl = collections.Counter(); al = collections.Counter()
    for l in op(d, "copies.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 7 or not f[0].isdigit():
            continue
        t = int(f[0]); placed = int(f[6]); pl[t] += placed; al[t] += int(f[4])
        if f[3] == f[2] or f[3] == f[1]:
            ex[t] += placed
    rows = {}
    for b0 in range(0, n, B):
        ts = [t for t in range(b0 + 1000, b0 + B + 1, 1000) if pop.get(t)]
        if not ts:
            continue
        m = lambda c: 1000 / 1000 * statistics.mean(c[t] / pop[t] for t in ts)
        rows[b0 + B] = (statistics.mean(pop[t] for t in ts), m(ex), m(pl), m(al))
    ends = set(rows)
    seq = species(d); pr = popdy_rows(d, ends)
    for t in ends:
        L = sorted((len(seq[s]), c) for s, c in pr.get(t, {}).items() if s in seq)
        tot = sum(c for _, c in L); acc = 0; med = 0
        for ln, c in L:
            acc += c
            if acc * 2 >= tot:
                med = ln; break
        rows[t] = rows[t] + (med,)
    return rows


def cmd_traj(a):
    from multiprocessing import Pool
    sv, n = survivors(a.lang)
    with Pool(6) as p:
        res = p.map(traj_world, [(d, n, a.bin) for d in sv])
    with open(a.out, "w") as f:
        f.write(f"# {a.lang}: {len(sv)} worlds alive at {n}; medians over them\n")
        f.write("bin_end\tpop\texact_placed_per_mol_1000\tall_placed_per_mol_1000\tall_products_per_mol_1000\tmedian_len\n")
        for t in sorted(set().union(*res)):
            v = [r[t] for r in res if t in r and len(r[t]) == 5]
            if v:
                f.write(f"{t}\t" + "\t".join(f"{statistics.median(x[i] for x in v):.4g}" for i in range(5)) + "\n")


def screen(exe, code, seqs):
    """{seq: (viable, executed)} via smol-screen --viability"""
    seqs = sorted(set(seqs)); out = {}
    with tempfile.TemporaryDirectory() as td:
        with open(os.path.join(td, "in.txt"), "w") as f:
            for i, s in enumerate(seqs):
                f.write(f"{code} {i} {s}\n")
        subprocess.run([exe, os.path.join(td, "in.txt"), td, "--viability"], check=True, stderr=subprocess.DEVNULL)
        for l in open(os.path.join(td, "viability.tsv")).readlines()[1:]:
            f = l.rstrip("\n").split("\t")
            out[seqs[int(f[1])]] = (f[2] == "1", f[5] if len(f) > 5 else "", f[6] if len(f) > 6 else "")
    return out


def cmd_late(a):
    code = os.path.basename(os.path.normpath(a.lang))
    os.makedirs(a.out, exist_ok=True)
    sv, n = survivors(a.lang)
    T0, T1 = a.t0, a.t1
    step = max(100, round((T1 - T0) / 100 / 100) * 100)
    samples = set(range(T0, T1, step))
    hist = collections.Counter(); dlen = collections.Counter(); tot_placed = 0
    dom = []; aw = []
    for d in sv:
        k = os.path.basename(d); seq = species(d)
        dist = {}
        for l in op(d, "copies.tsv"):
            f = l.rstrip("\n").split("\t")
            if len(f) < 7 or not f[0].isdigit():
                continue
            t = int(f[0]); placed = int(f[6])
            if not (T0 <= t < T1) or placed == 0:
                continue
            mk, tp, pr = int(f[1]), int(f[2]), int(f[3])
            if pr == tp:
                cls = "0 exact"
            elif pr == mk:
                cls = "= maker"
            else:
                key = (tp, pr)
                if key not in dist:
                    dist[key] = Levenshtein.distance(seq[tp], seq[pr])
                dd = dist[key]
                cls = "1" if dd == 1 else "2" if dd == 2 else "3+"
            hist[cls] += placed; tot_placed += placed
            dl = len(seq[pr]) - len(seq[tp])
            dlen["<0" if dl < 0 else "0" if dl == 0 else "+1" if dl == 1 else "+2..10" if dl <= 10 else ">+10"] += placed
        rows = popdy_rows(d, samples | {T1})
        top = sorted(rows.get(T1, {}).items(), key=lambda x: -x[1])[:3]
        dom.append((k, [(s, c, seq[s]) for s, c in top], sum(rows.get(T1, {}).values())))
        A = collections.Counter()
        for t in samples:
            sp = rows.get(t, {}); tt = sum(sp.values())
            lim = max(20, 0.01 * tt)
            for s, c in sp.items():
                if c >= lim:
                    A[s] += c
        aw.append((k, {s: (c, seq[s]) for s, c in A.items()}))
    with open(os.path.join(a.out, "edit.txt"), "w") as f:
        f.write(f"{code}: placed products in [{T0},{T1}) over {len(sv)} surviving worlds: {tot_placed}\n")
        for c in ("0 exact", "= maker", "1", "2", "3+"):
            f.write(f"  {c:8s} {hist[c]:9d}  {hist[c] / max(1, tot_placed):.3f}\n")
        f.write("length change product - template:\n")
        for c in ("<0", "0", "+1", "+2..10", ">+10"):
            f.write(f"  {c:8s} {dlen[c]:9d}  {dlen[c] / max(1, tot_placed):.3f}\n")
    allseq = [x[2] for _, top, _ in dom for x in top] + [v[1] for _, A in aw for v in A.values()]
    via = screen(a.screen, code, allseq)
    with open(os.path.join(a.out, "dominant.txt"), "w") as f, open(os.path.join(a.out, "react_in.txt"), "w") as g:
        for k, top, tot in dom:
            f.write(f"== {k} (population {tot} at {T1})\n")
            for s, c, sq in top:
                v = via[sq]
                f.write(f"  s{s} {c} ({c / max(1, tot):.2f}) len {len(sq)} viable {int(v[0])} exec [{v[1]}]\n    {sq}\n")
        # smol-react on each world's top 3 (self and cross)
    for k, top, tot in dom:
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as g:
            for s, c, sq in top:
                g.write(f"R {k}_s{s} {sq}\n")
        r = subprocess.run([a.react, g.name, "5000", "--lang", code], capture_output=True, text=True)
        with open(os.path.join(a.out, "react.txt"), "a") as f:
            f.write(f"== {k}\n{r.stdout}")
        os.unlink(g.name)
    with open(os.path.join(a.out, "aw.txt"), "w") as f:
        nv = nt = wv = wt = 0
        for k, A in aw:
            v = sum(1 for c, sq in A.values() if via[sq][0]); w = sum(c for c, sq in A.values() if via[sq][0])
            t = len(A); W = sum(c for c, _ in A.values())
            nv += v; nt += t; wv += w; wt += W
            f.write(f"{k}\tA_w {t}\tviable {v}\tabundance-weighted {w / max(1, W):.3f}\n")
        f.write(f"ALL\tA_w {nt}\tviable {nv} ({nv / max(1, nt):.3f})\tabundance-weighted {wv / max(1, wt):.3f}\n")


def takeover_world(args):
    d, ends = args
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
    import lang_readouts as lr
    k = os.path.basename(d); cv = lr.gen_curve(d)
    pr = popdy_rows(d, set(ends))
    tops = {t: max(sp.items(), key=lambda x: x[1]) for t, sp in pr.items() if sp}
    want = {s for s, _ in tops.values()}
    seq = {}
    for l in op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5 and f[0].isdigit() and int(f[0]) in want:
            seq[int(f[0])] = f[4]
    steps = [x[0] for x in cv]
    out = []
    for i, t in enumerate(ends):
        sp = pr.get(t, {}); tot = sum(sp.values())
        top, c = tops.get(t, (None, 0))
        es = float("nan")
        if i:
            j0 = bisect.bisect_right(steps, ends[i - 1]) - 1; j1 = bisect.bisect_right(steps, t) - 1
            dg = cv[j1][1] - cv[j0][1]
            if dg > 0:
                es = (cv[j1][3] - cv[j0][3]) / dg
        out.append((t, es, top, c / tot if tot else 0, seq.get(top, "")))
    return k, out


def cmd_takeover(a):
    """per surviving world, every --bin steps in [T0, T1]: exact-copy share of placed births in the
    bin (from lang_readouts' cached G curves, LR_CACHE), and the top species at the bin's end (share,
    length, viable, executed code; same id as the previous bin or not). The collapse point is the
    first bin whose exact share falls below 0.5."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
    import lang_readouts as lr
    code = os.path.basename(os.path.normpath(a.lang))
    sv, n = survivors(a.lang)
    ends = list(range(a.t0, a.t1 + 1, a.bin))
    from multiprocessing import Pool
    with Pool(6) as p:
        res = p.map(takeover_world, [(d, ends) for d in sv])
    rows = dict(res)
    via = screen(a.screen, code, [x[4] for v in rows.values() for x in v if x[4]])
    with open(a.out, "w") as f:
        f.write("world\tbin_end\texact_share\ttop\ttop_share\ttop_len\ttop_viable\tsame_top_as_previous\ttop_exec\tcollapse\n")
        for k, out in rows.items():
            coll = next((t for t, es, *_ in out if es == es and es < 0.5), None)
            prev = None
            for t, es, top, sh, sq in out:
                v = via.get(sq, (False, "", ""))
                f.write(f"{k}\t{t}\t{es:.3f}\ts{top}\t{sh:.3f}\t{len(sq)}\t{int(v[0])}\t{int(top == prev)}\t{v[1]}\t{'<- collapse' if t == coll else ''}\n")
                prev = top


def main():
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("traj"); p.add_argument("lang"); p.add_argument("out"); p.add_argument("--bin", type=int, default=100000)
    p = sub.add_parser("late"); p.add_argument("lang"); p.add_argument("out")
    p.add_argument("--from", dest="t0", type=int, required=True); p.add_argument("--to", dest="t1", type=int, required=True)
    p.add_argument("--screen", required=True); p.add_argument("--react", required=True)
    p = sub.add_parser("takeover"); p.add_argument("lang"); p.add_argument("out")
    p.add_argument("--from", dest="t0", type=int, default=1000000); p.add_argument("--to", dest="t1", type=int, default=3000000)
    p.add_argument("--bin", type=int, default=50000); p.add_argument("--screen", required=True)
    a = ap.parse_args()
    {"traj": cmd_traj, "late": cmd_late, "takeover": cmd_takeover}[a.cmd](a)


if __name__ == "__main__":
    main()
