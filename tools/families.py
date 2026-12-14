#!/usr/bin/env python3
"""Sequence-family metrics for a Stringmol run.

    families.py RUN_DIR [--every 1000] [--thresh 0.25] [--minfrac 0.01] [--mincount 20]

Reads popdy001.dat (step,species,count) and species.tsv (id, birth, parent1, parent2,
sequence). Runs made with legacy output have no species.tsv; it is built from the newest
splistN.dat instead.

"Abundant" species are those that reach --minfrac of the population (and at least
--mincount molecules) at some sampled step. Abundant species are grouped into families by
single-linkage clustering on normalised Levenshtein distance (<= --thresh). Molecules of
non-abundant species are counted as "rare".

Writes into RUN_DIR/metrics/:
    samples.csv   per sampled step: population, effective species, effective families,
                  dominant family and its share, rare share, mean length
    families.csv  per family: first/last abundant step, peak share, members, founder,
                  novelty (distance from founder to every earlier family)
    summary.json  run-level numbers, including takeovers of the dominant family
    families.png  family shares over time, effective numbers, mean length
"""
import argparse, csv, glob, json, math, os, re, sys
from collections import defaultdict

import numpy as np
from rapidfuzz.distance import Levenshtein
from rapidfuzz.process import cdist

def ropen(p, mode="r", **k):
    """open p, or p.gz if p was compressed (archived runs)."""
    import gzip, os as _os
    if not _os.path.exists(p) and _os.path.exists(p + ".gz"):
        return gzip.open(p + ".gz", "rb" if "b" in mode else "rt", **k)
    return open(p, mode, **k)

def rexists(p):
    import os as _os
    return _os.path.exists(p) or _os.path.exists(p + ".gz")



def load_species(run):
    path = os.path.join(run, "species.tsv")
    seq, birth = {}, {}
    if rexists(path):
        import gzip as _g
        parts = [p for p in (path, path + ".gz") if os.path.exists(p)]
        for q in parts:
          with (_g.open(q, "rt") if q.endswith(".gz") else open(q)) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 5:
                    continue
                i = int(p[0]); birth[i] = int(p[1]); seq[i] = p[4]
        return seq, birth
    # legacy: newest splist holds every species ever seen; one row per parent pair
    files = glob.glob(os.path.join(run, "splist*.dat"))
    files = [f for f in files if re.search(r"splist(\d+)\.dat$", f)]
    if not files:
        sys.exit("no species.tsv or splist*.dat in " + run)
    newest = max(files, key=lambda f: int(re.search(r"splist(\d+)\.dat$", f).group(1)))
    with open(newest) as f:
        for line in f:
            p = line.rstrip("\n").split(",", 7)
            if len(p) < 8:
                continue
            i = int(p[0])
            if i not in seq:
                seq[i] = p[7]; birth[i] = int(p[5])
    return seq, birth


def read_popdy(run, every):
    """{step: {species: count}} for steps that are multiples of `every`."""
    out = defaultdict(dict)
    with ropen(os.path.join(run, "popdy001.dat")) as f:
        for line in f:
            p = line.split(",")
            if len(p) < 3:
                continue
            t = int(p[0])
            if t % every:
                continue
            out[t][int(p[1])] = int(p[2])
    return dict(sorted(out.items()))


def shannon_eff(counts):
    tot = sum(counts)
    if tot == 0:
        return 0.0
    h = -sum(c / tot * math.log(c / tot) for c in counts if c > 0)
    return math.exp(h)


def cluster(ids, seq, thresh):
    """Single-linkage families: union-find over pairs within `thresh`."""
    n = len(ids)
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    seqs = [seq[i] for i in ids]
    # blocks keep the distance matrix small enough for memory
    B = 2000
    for a0 in range(0, n, B):
        d = cdist(seqs[a0:a0 + B], seqs, scorer=Levenshtein.normalized_distance,
                  dtype=np.float32, workers=-1)
        rows, cols = np.nonzero(d <= thresh)
        for r, c in zip(rows, cols):
            r += a0
            if c <= r:
                continue
            ra, rb = find(r), find(c)
            if ra != rb:
                parent[ra] = rb
    roots = {}
    fam = {}
    for k, i in enumerate(ids):
        r = find(k)
        fam[i] = roots.setdefault(r, len(roots))
    return fam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--every", type=int, default=1000)
    ap.add_argument("--thresh", type=float, default=0.25)
    ap.add_argument("--minfrac", type=float, default=0.01)
    ap.add_argument("--mincount", type=int, default=20)
    ap.add_argument("--hold", type=int, default=10, help="samples a new dominant family must hold to count as a takeover")
    ap.add_argument("--noplot", action="store_true")
    a = ap.parse_args()

    seq, birth = load_species(a.run)
    pop = read_popdy(a.run, a.every)
    steps = list(pop)

    abundant = set()
    for t, sp in pop.items():
        tot = sum(sp.values())
        lim = max(a.mincount, a.minfrac * tot)
        abundant.update(s for s, c in sp.items() if c >= lim)
    abundant = sorted(s for s in abundant if s in seq)

    fam = cluster(abundant, seq, a.thresh) if abundant else {}
    nfam = len(set(fam.values()))

    # order families by first abundant step, renumber 0..n-1
    first = {}
    for t, sp in pop.items():
        tot = sum(sp.values())
        lim = max(a.mincount, a.minfrac * tot)
        for s, c in sp.items():
            if c >= lim and s in fam:
                first.setdefault(fam[s], t)
    order = sorted(first, key=lambda f: (first[f], f))
    remap = {f: k for k, f in enumerate(order)}
    fam = {s: remap[f] for s, f in fam.items()}

    out = os.path.join(a.run, "metrics")
    os.makedirs(out, exist_ok=True)

    share = np.zeros((len(steps), nfam), dtype=np.float32)
    rows = []
    for k, t in enumerate(steps):
        sp = pop[t]
        tot = sum(sp.values())
        fc = defaultdict(int); rare = 0; L = 0
        for s, c in sp.items():
            L += c * len(seq.get(s, ""))
            if s in fam:
                fc[fam[s]] += c
            else:
                rare += c
        for f, c in fc.items():
            share[k, f] = c / tot if tot else 0
        dom = max(fc, key=fc.get) if fc else -1
        rows.append(dict(step=t, molecules=tot, species=len(sp),
                         eff_species=round(shannon_eff(list(sp.values())), 2),
                         eff_families=round(shannon_eff(list(fc.values()) + ([rare] if rare else [])), 2),
                         families_present=sum(1 for c in fc.values() if c >= max(a.mincount, a.minfrac * tot)),
                         dominant=dom, dominant_share=round(fc.get(dom, 0) / tot, 3) if tot else 0,
                         rare_share=round(rare / tot, 3) if tot else 0,
                         mean_length=round(L / tot, 1) if tot else 0))
    with open(os.path.join(out, "samples.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

    # takeovers: dominant family changes and the newcomer holds for `hold` samples
    doms = [r["dominant"] for r in rows if r["molecules"] > 0]
    dsteps = [r["step"] for r in rows if r["molecules"] > 0]
    takeovers = []
    cur = None
    for k, d in enumerate(doms):
        if d == cur or d < 0:
            continue
        if all(x == d for x in doms[k:k + a.hold]) and len(doms[k:k + a.hold]) == a.hold:
            if cur is not None:
                takeovers.append(dict(step=dsteps[k], old=cur, new=d))
            cur = d

    # per-family table and novelty
    members = defaultdict(list)
    for s, f in fam.items():
        members[f].append(s)
    fams = []
    founders = {}
    for f in range(nfam):
        col = share[:, f]
        alive = np.nonzero(col >= a.minfrac)[0]
        mem = sorted(members[f], key=lambda s: birth.get(s, 0))
        founders[f] = mem[0]
        nov = None
        if f > 0:
            earlier = [s for g in range(f) for s in members[g]]
            nov = float(min(Levenshtein.normalized_distance(seq[mem[0]], seq[s]) for s in earlier))
        fams.append(dict(family=f, first_step=steps[alive[0]] if len(alive) else "",
                         last_step=steps[alive[-1]] if len(alive) else "",
                         peak_share=round(float(col.max()), 3), members=len(mem),
                         founder=mem[0], founder_len=len(seq[mem[0]]),
                         novelty=round(nov, 3) if nov is not None else "",
                         founder_seq=seq[mem[0]]))
    peak = {}
    for t, sp in pop.items():
        for s_, c in sp.items():
            if s_ in fam and c > peak.get(s_, (0, 0))[0]:
                peak[s_] = (c, t)
    with open(os.path.join(out, "species_families.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["species", "family", "peak_count", "peak_step", "length", "sequence"])
        for s_ in sorted(fam):
            w.writerow([s_, fam[s_], peak[s_][0], peak[s_][1], len(seq[s_]), seq[s_]])
    with open(os.path.join(out, "families.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(fams[0]) if fams else ["family"])
        w.writeheader(); w.writerows(fams)

    live = [r for r in rows if r["molecules"] > 0]
    summary = dict(run=os.path.basename(os.path.abspath(a.run)), every=a.every, thresh=a.thresh,
                   minfrac=a.minfrac, species_total=len(seq), abundant_species=len(abundant),
                   families=nfam, last_step=live[-1]["step"] if live else 0,
                   extinct=bool(rows and rows[-1]["molecules"] <= 2),
                   takeovers=len(takeovers), takeover_steps=[x["step"] for x in takeovers],
                   mean_eff_families=round(float(np.mean([r["eff_families"] for r in live])), 2) if live else 0,
                   final=live[-1] if live else None)
    with open(os.path.join(out, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "final"}))

    if a.noplot or not live:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = np.array(steps) / 1000
    fig, ax = plt.subplots(3, 1, figsize=(11, 8), sharex=True,
                           gridspec_kw=dict(height_ratios=[3, 1.2, 1]))
    top = np.argsort(-share.max(axis=0))[:12]
    rest = share.sum(axis=1) - share[:, top].sum(axis=1)
    cmap = plt.get_cmap("tab20")
    ax[0].stackplot(x, *[share[:, f] for f in top], rest,
                    labels=[f"fam {f}" for f in top] + ["other abundant"],
                    colors=[cmap(i) for i in range(len(top))] + ["#cccccc"], linewidth=0)
    for tk in takeovers:
        ax[0].axvline(tk["step"] / 1000, color="k", lw=0.6, ls=":")
    ax[0].set_ylim(0, 1); ax[0].set_ylabel("share of molecules")
    ax[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8, frameon=False)
    ax[0].set_title(f"{summary['run']}: {nfam} families (thresh {a.thresh}), {len(takeovers)} takeovers")
    ax[1].plot(x, [r["eff_families"] for r in rows], label="effective families")
    ax[1].plot(x, [r["eff_species"] for r in rows], label="effective species", alpha=0.6)
    ax[1].set_yscale("log"); ax[1].legend(fontsize=8, frameon=False)
    ax[2].plot(x, [r["mean_length"] for r in rows], color="C3")
    ax[2].set_ylabel("mean length"); ax[2].set_xlabel("step (thousands)")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "families.png"), dpi=110)


if __name__ == "__main__":
    main()
