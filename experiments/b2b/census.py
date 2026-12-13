#!/usr/bin/env python3
"""B2b Stage 1 census (docs/b2b_durability.md section 4; experiments/b2b/B2B_PLAN.md): per world,
every 100k up to --tmax. B2a's census (experiments/b2/census.py) extended.

    census.py [--every 100000] [--tmax 2000000] [--selfcopy BIN] --out DIR WORLD_DIR [...]

The worlds given are ONE arm: criterion (4')'s null is pooled over them. Logs still being appended
(a run continuing past --tmax) are read up to --tmax only; a gzip member still being written at
the end of a file is ignored.

Per window t (rows of census.tsv), as B2a: parasite measures over (t - 5000, t] (vfrac, pshare,
rshare). New in B2b:
- weights, from checkpoint_t (vesicles, molecules' species ids and strands): a molecule's weight is
  the mean table weight (decay_weights.tsv) of its whole strand as stored, as the model computes
  it (an active molecule's strand carries the product it is writing), or its filler override; a
  vesicle's w_v the mean over its molecules. w_v mean, p10, p50, p90 over occupied vesicles, also
  relative to w_seed; w_mean_log, vesicles.tsv's w_mean at t (the model's, taken before that
  step's deaths and divisions), as a check;
- copiers: species that made an exact copy in (t - every, t] (B2a's R); copier molecules' share,
  mean weight (as above) and mean length (of their species' sequences); the same for non-copier
  molecules;
- vesicle division rate and death rate: vesicles.tsv's divisions and deaths summed over the
  window's rows, over the sum of their occupied counts times COPYEVERY (per occupied vesicle per
  step).
Candidates: B2a's rules with (2) widened (spec section 4): (1) cannot copy itself (smol-selfcopy
with the world's run.conf), (2') made no exact copy in the window and was made >= 20 times in it,
as an exact copy or as any reaction product (sum of copies.tsv counts of every row whose product
is the species), (3) >= 20 molecules at t, (4') prevalence above the arm's null (B2a's), in >= 3
consecutive windows. Per species candidate (candidates.tsv): the knockout step (middle window),
the copier-derived tag (B2a's derived.py rule at the knockout step: a co-resident copier's
sequence contains the candidate's in >= half its vesicles), and the protective value (B2B_PLAN.md):
at each window t of the run, PV_t = mean over the vesicles holding s of 1 - w_v / w_v(s at 1),
where w_v(s at 1) gives s's molecules weight 1.0 (weights from checkpoint_t, as above); PV = median of the PV_t (each in pv.tsv). The
candidate's weight (its sequence's) is reported too. Family candidates as B2a (secondary).

Writes --out/<world>/census.tsv, qualify.tsv, candidates.tsv, pv.tsv and --out/null.txt.
"""
import argparse, gzip, math, os, statistics, struct, subprocess, sys
from collections import defaultdict

P_WIN = 5000
MIN_MADE, MIN_MOLS, MIN_RUN, NULL_MIN = 20, 20, 3, 50

def lines_upto(path):
    """lines of a gzip log, tolerating a member still being written at the end"""
    try:
        with gzip.open(path, "rt") as f:
            for l in f:
                yield l
    except EOFError:
        return

def conf_value(w, key, default):
    for l in open(os.path.join(w, "run.conf")):
        p = l.split()
        if len(p) >= 2 and p[0] == key:
            return p[1]
    return default

def weight_table(w):
    tab, wseed = {}, None
    for l in open(os.path.join(w, "decay_weights.tsv")):
        p = l.rstrip("\n").split("\t")
        if p[0] == "symbol":
            continue
        if p[0] == "# w_seed":
            wseed = float(p[1])
        else:
            tab[p[0]] = float(p[1])
    return tab, wseed

def seq_weight(tab, s):
    return sum(tab.get(c, 1.0) for c in s) / len(s)

def species_seqs(w, ids):
    out = {}
    for l in lines_upto(os.path.join(w, "species.tsv.gz")):
        p = l.rstrip("\n").split("\t")
        if len(p) >= 5 and p[0].isdigit() and int(p[0]) in ids:
            out[int(p[0])] = p[4]
    return out

def ckpt_members(path, vcap, tab):
    """the checkpoint's occupied vesicles: per vesicle, its molecules' species ids and weights.
    A molecule's weight is that of its whole strand as stored (an active molecule's strand carries
    the product it is writing, which the model's weight counts too; zero bytes, written '.',
    weigh 1.0), or its filler override (w=); molecule k of vesicle (x, y) sits at (x V_CAP + k, y)"""
    ves = defaultdict(lambda: ([], []))
    f = gzip.open(path, "rt")
    n = None
    for l in f:
        if l.startswith("MOLS "):
            n = int(l.split()[1]); break
    for _ in range(n):
        p = f.readline().split()
        x, y, sp, s = int(p[1]), int(p[2]), int(p[3]), p[4]
        ov = [q for q in p[5:] if q.startswith("w=")]
        wgt = struct.unpack(">f", bytes.fromhex(ov[0][2:]))[0] if ov else sum(tab.get(c, 1.0) for c in s) / len(s)
        v = ves[(x // vcap, y)]
        v[0].append(sp); v[1].append(wgt)
    return [ves[k] for k in sorted(ves)]

def members(w, every, tmax, tab):
    """per window step t (multiples of every up to tmax with a checkpoint): the occupied
    vesicles, from checkpoint_t"""
    vcap = int(conf_value(w, "V_CAP", "40"))
    snaps = {}
    for t in range(every, tmax + 1, every):
        p = os.path.join(w, f"checkpoint_{t}.txt.gz")
        if os.path.exists(p):
            snaps[t] = ckpt_members(p, vcap, tab)
    return snaps

def copies(w, steps, every, tmax):
    """per t: (copiers, made counts of every product) over (t - every, t], and (copiers, copied)
    over (t - 5000, t]"""
    big = {t: (set(), defaultdict(int)) for t in steps}
    small = {t: (set(), set()) for t in steps}
    for l in lines_upto(os.path.join(w, "copies.tsv.gz")):
        p = l.split("\t")
        if len(p) < 5 or not p[0].isdigit():
            continue
        s, a, pa, c, n = int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])
        if s > tmax:
            break
        t = ((s - 1) // every + 1) * every
        if t not in big:
            continue
        big[t][1][c] += n
        if c == a or c == pa:
            big[t][0].add(a)
            if s > t - P_WIN:
                small[t][0].add(a); small[t][1].add(c)
    return big, small

def vrates(w, steps, every, tmax):
    """per t: (divisions, deaths) per occupied vesicle per step over (t - every, t], and the
    w_mean logged at t"""
    ce = int(conf_value(w, "COPYEVERY", "1000"))
    acc = {t: [0, 0, 0, float("nan")] for t in steps}
    with open(os.path.join(w, "vesicles.tsv")) as f:
        head = f.readline().rstrip("\n").split("\t")
        io, idv, ide = head.index("occupied"), head.index("divisions"), head.index("deaths")
        iw = head.index("w_mean") if "w_mean" in head else None
        for l in f:
            p = l.rstrip("\n").split("\t")
            s = int(p[0])
            if s > tmax:
                break
            t = ((s - 1) // every + 1) * every
            if t in acc:
                acc[t][0] += int(p[idv]); acc[t][1] += int(p[ide]); acc[t][2] += int(p[io]) * ce
                if s == t and iw is not None:
                    acc[t][3] = float(p[iw])
    nan = float("nan")
    return {t: (a[0] / a[2], a[1] / a[2], a[3]) if a[2] else (nan, nan, a[3]) for t, a in acc.items()}

STRICT = []  # ["--strict"] with --strict: smol-selfcopy's net-gain probe (PFSTRICT)

def selfcopy_probe(binary, conf, seqs, cache):
    todo = [q for q in seqs if q not in cache]
    if todo:
        r = subprocess.run([binary] + STRICT + [conf], input="\n".join(todo) + "\n", capture_output=True, text=True, check=True)
        for l in r.stdout.splitlines():
            b, q = l.split("\t", 1)
            cache[q] = b == "1"
    return {q: cache[q] for q in seqs}

def runs_of(steps, every):
    out, cur = [], []
    for t in sorted(steps):
        if cur and t != cur[-1] + every:
            out.append(cur); cur = []
        cur.append(t)
    if cur:
        out.append(cur)
    return out

def families(seqs):
    from rapidfuzz.distance import Levenshtein
    ids = sorted(seqs)
    parent = {i: i for i in ids}
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            if Levenshtein.normalized_distance(seqs[a], seqs[b]) <= 0.25:
                parent[find(a)] = find(b)
    return {i: find(i) for i in ids}

def pct(xs, f):
    xs = sorted(xs)
    return xs[int(math.floor(f * (len(xs) - 1)))] if xs else float("nan")

def stage1(w, every, tmax, binary, cache):
    tab, wseed = weight_table(w)
    snaps = members(w, every, tmax, tab)
    steps = sorted(snaps)
    big, small = copies(w, steps, every, tmax)
    rates = vrates(w, steps, every, tmax)
    allids = {s for t in steps for v in snaps[t] for s in v[0]}
    seqs = species_seqs(w, allids)
    missing = allids - set(seqs)
    if missing:
        sys.exit(f"{w}: {len(missing)} species ids without a sequence in species.tsv.gz")
    wt = {s: seq_weight(tab, q) for s, q in seqs.items()}
    rows, pre, vesR, vesW = [], {}, {}, {}
    for t in steps:
        ves = [v[0] for v in snaps[t]]; vwt = [v[1] for v in snaps[t]]
        R5, C5 = small[t]
        R, made = big[t]
        nmol = sum(len(v) for v in ves)
        isP = lambda s: s not in R5 and s in C5
        vfrac = sum(1 for v in ves if any(isP(s) for s in v)) / len(ves)
        pshare = sum(1 for v in ves for s in v if isP(s)) / nmol
        rshare = sum(1 for v in ves for s in v if s in R5) / nmol
        wv = [sum(x) / len(x) for x in vwt]
        cw = [x for v, ws in zip(ves, vwt) for s, x in zip(v, ws) if s in R]
        nw = [x for v, ws in zip(ves, vwt) for s, x in zip(v, ws) if s not in R]
        vesW[t] = vwt
        cl = [len(seqs[s]) for v in ves for s in v if s in R]; nl = [len(seqs[s]) for v in ves for s in v if s not in R]
        mean = lambda xs: sum(xs) / len(xs) if xs else float("nan")
        mols = defaultdict(int); vc = defaultdict(int); withR = []
        for v in ves:
            hc = any(s in R for s in v)
            withR.append(hc)
            for s in v:
                mols[s] += 1
            if hc:
                for s in set(v):
                    vc[s] += 1
        pre[t] = {s: (mols[s], vc[s] / len(ves), made[s]) for s in mols
                  if s not in R and made.get(s, 0) >= MIN_MADE and mols[s] >= MIN_MOLS}
        vesR[t] = (ves, withR, R)
        dr, de, wlog = rates[t]
        rows.append(dict(step=t, occupied=len(ves), molecules=nmol, vfrac=vfrac, pshare=pshare, rshare=rshare,
                         species=len(mols), meet23=len(pre[t]), w_mean=mean(wv), w_p10=pct(wv, .1), w_p50=pct(wv, .5),
                         w_p90=pct(wv, .9), w_mean_log=wlog, w_rel=mean(wv) / wseed, copier_share=len(cw) / nmol, copier_w=mean(cw),
                         noncopier_w=mean(nw), copier_len=mean(cl), noncopier_len=mean(nl), div_rate=dr, death_rate=de))
    ids = {s for t in steps for s in pre[t]}
    sc = selfcopy_probe(binary, os.path.join(w, "run.conf"), sorted({seqs[s] for s in ids}), cache) if ids else {}
    q123 = {t: {s: v for s, v in pre[t].items() if not sc[seqs[s]]} for t in steps}
    return dict(w=w, steps=steps, rows=rows, q123=q123, seqs=seqs, wt=wt, wseed=wseed, vesR=vesR, vesW=vesW)

def bin_of(m):
    return max(4, int(math.floor(math.log2(m))))

def null_of(worlds):
    """B2a's (4') null: bin -> (bins, reference points, theta = 95th percentile of q)"""
    pts = defaultdict(list)
    for W in worlds:
        for t in W["steps"]:
            for s, (m, q, c) in W["q123"][t].items():
                pts[bin_of(m)].append(q)
    groups = [[b] for b in sorted(pts)]
    merged = True
    while merged and len(groups) > 1:
        merged = False
        for i, g in enumerate(groups):
            if sum(len(pts[b]) for b in g) < NULL_MIN:
                j = i - 1 if i > 0 else i + 1
                lo, hi = min(i, j), max(i, j)
                groups[lo:hi + 1] = [groups[lo] + groups[hi]]
                merged = True
                break
    table, where = {}, {}
    for g in groups:
        qs = sorted(q for b in g for q in pts[b])
        k = min(len(qs) - 1, int(math.ceil(0.95 * len(qs))) - 1)
        theta = qs[k] if qs else 1.0
        for b in g:
            where[b] = g[0]
        table[g[0]] = (g, len(qs), theta)
    return table, where

def theta_for(null, m):
    table, where = null
    b = bin_of(m)
    if b not in where:
        keys = sorted(where)
        if not keys:
            return 1.0
        b = min(keys, key=lambda x: abs(x - b))
    return table[where[b]][2]

def pv_at(W, s, t):
    out = []
    for v, ws in zip(W["vesR"][t][0], W["vesW"][t]):
        if s not in v:
            continue
        act = sum(ws) / len(ws)
        at1 = sum(1.0 if x == s else y for x, y in zip(v, ws)) / len(ws)
        out.append(1 - act / at1)
    return sum(out) / len(out), len(out)

def derived_at(W, s, t):
    """B2a's copier-derived rule at step t: share of s's vesicles where a co-resident copier's
    sequence contains s's"""
    ves, _, R = W["vesR"][t]
    seqs, q = W["seqs"], W["seqs"][s]
    vs = [v for v in ves if s in v]
    nd = sum(1 for v in vs if any(x in R and q in seqs[x] for x in set(v)))
    return nd, len(vs)

COLS = ["step", "occupied", "molecules", "vfrac", "pshare", "rshare", "species", "meet23", "meet123", "meet1234",
        "w_mean", "w_p10", "w_p50", "w_p90", "w_mean_log", "w_rel", "copier_share", "copier_w", "noncopier_w", "copier_len",
        "noncopier_len", "div_rate", "death_rate"]

def fmt(x):
    if isinstance(x, float):
        return f"{x:.6g}"
    return str(x)

def stage2(W, null, every, out):
    w, steps, seqs = W["w"], W["steps"], W["seqs"]
    qual = {t: {s: v for s, v in W["q123"][t].items() if v[1] > theta_for(null, v[0])} for t in steps}
    d = os.path.join(out, os.path.basename(os.path.normpath(w)))
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "census.tsv"), "w") as f:
        f.write("\t".join(COLS) + "\n")
        for r in W["rows"]:
            t = r["step"]
            r = dict(r, meet123=len(W["q123"][t]), meet1234=len(qual[t]))
            f.write("\t".join(fmt(r[c]) for c in COLS) + "\n")
    with open(os.path.join(d, "qualify.tsv"), "w") as f:
        f.write("step\tspecies\tmolecules\tprevalence\ttheta\tpass4\tmade\tweight\tseq\n")
        for t in steps:
            for s, (m, q, c) in sorted(W["q123"][t].items()):
                th = theta_for(null, m)
                f.write(f"{t}\t{s}\t{m}\t{q:.4f}\t{th:.4f}\t{int(q > th)}\t{c}\t{W['wt'][s]:.6f}\t{seqs[s]}\n")
    cands = []
    for s in sorted({s for t in steps for s in qual[t]}):
        for run in runs_of([t for t in steps if s in qual[t]], every):
            if len(run) >= MIN_RUN:
                cands.append(("species", s, run))
    allq = {s for t in steps for s in W["q123"][t]}
    fam = families({s: seqs[s] for s in allq}) if allq else {}
    famq = defaultdict(set)
    for f_ in sorted(set(fam.values())):
        mem = {s for s, g in fam.items() if g == f_}
        for t in steps:
            here = mem & set(W["q123"][t])
            if not here:
                continue
            ves, withR, _ = W["vesR"][t]
            m = sum(W["q123"][t][s][0] for s in here)
            q = sum(1 for v, hc in zip(ves, withR) if hc and here & set(v)) / len(ves)
            if q > theta_for(null, m):
                famq[f_].add(t)
        for run in runs_of(sorted(famq[f_]), every):
            if len(run) >= MIN_RUN:
                cands.append(("family", f_, run))
    with open(os.path.join(d, "candidates.tsv"), "w") as f, open(os.path.join(d, "pv.tsv"), "w") as g:
        f.write("level\tid\tfirst\tlast\twindows\tknockout_step\tmembers\tweight\tpv\tderived_share\tcopier_derived\tlength\tseq\n")
        g.write("id\tfirst\tstep\tvesicles\tpv\n")
        for lvl, i, run in cands:
            mid = run[(len(run) - 1) // 2]
            if lvl == "species":
                pvs = []
                for t in run:
                    p, nv = pv_at(W, i, t); pvs.append(p)
                    g.write(f"{i}\t{run[0]}\t{t}\t{nv}\t{p:.6f}\n")
                pv = statistics.median(pvs)
                nd, nv = derived_at(W, i, mid)
                f.write(f"species\t{i}\t{run[0]}\t{run[-1]}\t{len(run)}\t{mid}\t{i}\t{W['wt'][i]:.6f}\t{pv:.6f}\t{nd / nv:.3f}\t{int(2 * nd >= nv)}\t{len(seqs[i])}\t{seqs[i]}\n")
            else:
                mem = sorted(s for s, gg in fam.items() if gg == i)
                f.write(f"family\t{i}\t{run[0]}\t{run[-1]}\t{len(run)}\t{mid}\t{','.join(map(str, mem))}\t\t\t\t\t\t{seqs[i]}\n")
    ns = sum(1 for c in cands if c[0] == "species"); nf = len(cands) - ns
    last = W["rows"][-1] if W["rows"] else None
    n123 = sum(len(W["q123"][t]) for t in steps); n4 = sum(len(qual[t]) for t in steps)
    print(f"{w}: windows {len(steps)}" + (f", at {last['step']}: occupied {last['occupied']}, vfrac {last['vfrac']:.2f}, pshare {last['pshare']:.3f}, w_rel {last['w_rel']:.3f}" if last else "")
          + f"; (1)-(3) {n123}, also (4') {n4}; candidates: {ns} species, {nf} families", flush=True)
    return cands, n123, n4

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("worlds", nargs="+", help="the worlds of ONE arm (the (4') null is pooled over them)")
    ap.add_argument("--every", type=int, default=100000)
    ap.add_argument("--tmax", type=int, default=2000000)
    ap.add_argument("--strict", action="store_true", help="criterion (1) by net gain (smol-selfcopy --strict)")
    ap.add_argument("--selfcopy", default=os.path.expanduser("~/smol-b2b/target/release/smol-selfcopy"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.strict:
        STRICT.append("--strict")
    cache = {}
    Ws = [stage1(w, a.every, a.tmax, a.selfcopy, cache) for w in a.worlds]
    null = null_of(Ws)
    tot = [0, 0, 0, 0, 0]
    for W in Ws:
        c, n123, n4 = stage2(W, null, a.every, a.out)
        ns = sum(1 for x in c if x[0] == "species")
        tot[0] += n123; tot[1] += n4; tot[2] += ns; tot[3] += len(c) - ns; tot[4] += ns > 0
    table = null[0]
    lines = [f"  bins {g[0]}-{g[-1]} (molecules {2 ** g[0]}-{2 ** (g[-1] + 1) - 1}): n {n}, theta {th:.4f}" for g, n, th in (table[k] for k in sorted(table))]
    txt = (f"arm null over {len(Ws)} worlds to {a.tmax} ((1)-(3) reference points {tot[0]}):\n" + "\n".join(lines)
           + f"\npass (4'): {tot[1]} of {tot[0]} ({tot[1] / max(tot[0], 1):.1%}); candidates: {tot[2]} species, {tot[3]} families;"
           + f" worlds with a species candidate: {tot[4]} of {len(Ws)}")
    print(txt)
    open(os.path.join(a.out, "null.txt"), "w").write(txt + "\n")

if __name__ == "__main__":
    main()
