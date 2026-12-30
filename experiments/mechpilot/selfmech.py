#!/usr/bin/env python3
"""Mechanisms of copiers by their self-reactions (docs/mechanism_drift_null.md, "The measure").

usage: selfmech.py T2C_DIR SMOL_MECH OUT WORLD[,WORLD...]|WORLDS.tsv [--procs 11]     writes OUT/WORLD.json.gz

Every species in the 1,000-step population samples is replayed against itself, 5 seeds, under the world's own settings. A copier is a
species for which at least 3 of the 5 copy something and release a copy of itself; its mechanism is newmech.merged() of those replays, split evenly. Share
of a mechanism in a 500k window = its part of all copier molecules, summed over the window's samples."""
import collections, gzip, json, os, subprocess, sys, tempfile, time
from multiprocessing import Pool
ctr = collections.Counter
NEED = 3


def key(c):
    """Merged mechanism (newmech.merged) of one smol-mech row."""
    n, p = int(c[9]), int(c[10])
    x = n / max(p, 1)
    pp = "0" if not n else "1" if x < 1.5 else "2" if x < 2.5 else "3+"
    modes = "+".join(m.split(":")[0] for m in c[8].split(",")) if c[8] != "-" else "nocopy"
    return f"I{c[7][:3]}|{modes}|pp{pp}"


def self_mech(exe, conf, seqs):
    """[{mechanism: part} or None if not a copier], in the order of seqs."""
    out = [None] * len(seqs)
    if not seqs:
        return out
    with tempfile.TemporaryFile("w+") as f:
        f.writelines(f"{i} {s} {s}\n" for i, s in enumerate(seqs))
        f.flush()
        f.seek(0)
        pr = subprocess.Popen([exe, conf, "--seeds", "5"], stdin=f, stdout=subprocess.PIPE, text=True)
        cur, m, n = "0", ctr(), 0

        def close():
            if sum(m.values()) >= NEED:
                t = sum(m.values())
                out[int(cur)] = {k: v / t for k, v in m.items()}
        for ln in pr.stdout:
            c = ln.rstrip("\n").split("\t")
            if c[0] != cur:
                close()
                cur, m = c[0], ctr()
            n += 1
            if c[2] == "ok" and c[8] != "-" and "A" in c[5].split(","):  # not one that only cuts itself loose
                m[key(c)] += 1
        close()
        if pr.wait() or n != 5 * len(seqs):
            raise RuntimeError(f"smol-mech: {n} rows for {len(seqs)} species")
    return out


def population(wd):
    """(step -> {species: count}), species -> sequence for those seen."""
    pop = collections.defaultdict(dict)
    with gzip.open(wd + "/popdy001.dat.gz", "rt") as f:
        for ln in f:
            t, s, n = ln.split(",")[:3]
            pop[int(t)][int(s)] = int(n)
    seen = {s for c in pop.values() for s in c}
    seq = {}
    with gzip.open(wd + "/species.tsv.gz", "rt") as f:
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if int(c[0]) in seen:
                seq[int(c[0])] = c[4]
    return pop, seq


def one(arg):
    t2c, exe, out, w = arg
    dst = f"{out}/{w}.json.gz"
    if os.path.exists(dst):
        return w, 0, 0
    t0 = time.time()
    fo, run = w.split("__")
    wd = f"{t2c}/{fo}/{run}"
    pop, seq = population(wd)
    ids = sorted(s for s in seq if seq[s])
    M = dict(zip(ids, self_mech(exe, wd + "/run.conf", [seq[s] for s in ids])))
    tot, all_, sh, num = ctr(), ctr(), collections.defaultdict(ctr), collections.defaultdict(ctr)
    copiers = {}
    for t, c in sorted(pop.items()):
        v = (t - 1) // 500000
        k = 0
        for s, n in c.items():
            all_[v] += n
            m = M.get(s)
            if m:
                k += n
                num[v][s] += n
                for q, x in m.items():
                    sh[v][q] += n * x
        tot[v] += k
        copiers[t] = k
    top = {s for v in num for s, n in num[v].items() if n >= .001 * tot[v]}
    r = dict(name=w, shares=[{q: x / tot[v] for q, x in sh[v].items()} if tot[v] else {} for v in range(max(all_) + 1)],
             copier_part=[tot[v] / all_[v] for v in range(max(all_) + 1)], species=len(ids), copier_species=sum(m is not None for m in M.values()),
             copiers=[copiers[t] for t in sorted(copiers)][::50],
             top=[[s, seq[s], [num[v][s] / tot[v] if tot[v] else 0 for v in range(max(all_) + 1)]] for s in sorted(top)])
    with gzip.open(dst + ".tmp", "wt") as f:
        json.dump(r, f)
    os.rename(dst + ".tmp", dst)
    return w, len(ids), time.time() - t0


if __name__ == "__main__":
    T2C, EXE, OUT, WS = sys.argv[1:5]
    os.makedirs(OUT, exist_ok=True)
    if os.path.exists(WS):
        h, *rows = [ln.rstrip("\n").split("\t") for ln in open(WS)]
        ws = [d["founder"] + "__" + d["world"] for d in (dict(zip(h, r)) for r in rows) if d["alive"] == "1"]
    else:
        ws = WS.split(",")
    t0 = time.time()
    with Pool(int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 11, maxtasksperchild=4) as p:
        for i, (w, n, t) in enumerate(p.imap_unordered(one, [(T2C, EXE, OUT, w) for w in ws], chunksize=1), 1):
            print(f"{i}/{len(ws)} {w} {n} species {t:.0f} s, {(time.time() - t0) / 60:.1f} min", flush=True)
    print("done")
