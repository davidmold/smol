#!/usr/bin/env python3
"""Step 2 checks on mechprobe output for worlds with exec.tsv (exploratory; README.md here).

usage: validate.py DIR [K]    (DIR holds FOUNDER__WORLD.pairs.tsv / .windows.tsv, or the --split files)

Per founder and condition, weighted by products:
- coverage: share of products in replayed pairs;
- exact: share of in-world products whose (kind, I R W cut) appears among the replay's products
  for that pair (kinds A~ / P~, copies with 1-2 substitutions, count as A / P: the replay has
  mutation off; o = other);
- code: the same on the exec letters alone;
- stable: share of replayed products whose pair gave the same key on all K seeds;
- rolefail: share whose pair could not be replayed with the logged roles.
Top keys are listed by modal key and, from the keydist column, seed-weighted.
Also the biggest disagreements (world code vs replay codes) pooled, for inspection.
"""
import collections, glob, gzip, os, sys


def pair_rows(prefix):
    """The rows of pairs.tsv, or the same joined from a --split run's counts and mech files."""
    if os.path.exists(prefix + ".pairs.tsv"):
        with open(prefix + ".pairs.tsv") as fh:
            next(fh)
            for line in fh:
                yield line.rstrip("\n").split("\t")
        return
    mech = {}
    with gzip.open(prefix + ".mech.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            c = line.rstrip("\n").split("\t")
            mech[(c[0], c[1])] = c[2:8]
    with gzip.open(prefix + ".counts.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            w, a, b, n, wc = line.rstrip("\n").split("\t")
            key, stab, codes_r, la, lp, kd = mech[(a, b)]
            yield [w, a, b, n, key, stab, codes_r, wc, la, lp, kd]


d = sys.argv[1]
K = int(sys.argv[2]) if len(sys.argv) > 2 else 5
agg = collections.defaultdict(lambda: collections.Counter())
mism = collections.Counter()
keys = collections.defaultdict(collections.Counter)
wkeys = collections.defaultdict(collections.Counter)
for f in sorted(glob.glob(os.path.join(d, "*.windows.tsv"))):
    founder, world = os.path.basename(f)[:-len(".windows.tsv")].split("__")
    cond = world.split("_")[0]
    g = agg[(founder, cond)]
    g["worlds"] += 1
    with open(f) as w:
        next(w)
        for line in w:
            _w, tot, cov, _n = line.split("\t")
            g["total"] += int(tot)
            g["covered"] += int(cov)
    for c in pair_rows(f[:-len(".windows.tsv")]):
        win, a, p, n, key, stab, codes_r, wcodes, la, lp = c[:10]
        n = int(n)
        keys[(founder, cond)][key] += n
        # seed-weighted: each key gets the pair's products times its share of the seeds
        for kv in (c[10].split(";") if len(c) > 10 else [f"{key}={stab}"]):
            k, m = kv.rsplit("=", 1)
            wkeys[(founder, cond)][k] += n * int(m) / K
        if int(stab) == K:
            g["stable"] += n
        if key == "rolefail":
            g["rolefail"] += n
        rset, rcodes = set(), set()
        for item in codes_r.split(","):
            if ":" not in item:
                continue
            k, c = item.split(":")
            k = k if k in ("A", "P") else "o"
            rset.add((k, c)); rcodes.add(c)
        for item in wcodes.split(","):
            if item == "-":
                continue
            k, c, m = item.split(":")
            m = int(m)
            k = {"A~": "A", "P~": "P"}.get(k, k)
            g["wprod"] += m
            if (k, c) in rset:
                g["exact"] += m
            else:
                mism[(founder, cond, f"{k}:{c}", codes_r if len(codes_r) < 40 else codes_r[:37] + "...")] += m
            if c in rcodes:
                g["code"] += m

print("founder\tcond\tworlds\tcoverage\texact\tcode\tstable\trolefail\tkeys>=1%")
tot = collections.Counter()
for (fo, co), g in sorted(agg.items()):
    tot.update(g)
    nk = sum(1 for k, n in keys[(fo, co)].items() if n >= 0.01 * g["covered"])
    print(f"{fo}\t{co}\t{g['worlds']}\t{g['covered']/g['total']:.3f}\t{g['exact']/max(g['wprod'],1):.3f}\t"
          f"{g['code']/max(g['wprod'],1):.3f}\t{g['stable']/max(g['covered'],1):.3f}\t{g['rolefail']/max(g['covered'],1):.4f}\t{nk}")
print(f"ALL\t-\t{tot['worlds']}\t{tot['covered']/tot['total']:.3f}\t{tot['exact']/tot['wprod']:.3f}\t"
      f"{tot['code']/tot['wprod']:.3f}\t{tot['stable']/tot['covered']:.3f}\t{tot['rolefail']/tot['covered']:.4f}")
print("\nlargest mismatches (founder cond world-kind:code  replay-codes  products):")
for (fo, co, wc, rc), m in mism.most_common(15):
    print(f"  {fo}\t{co}\t{wc}\t{rc}\t{m}  ({m/tot['wprod']:.4f})")
print("\ntop keys per founder/cond (share of covered products):")
for fc in sorted(keys):
    cov = agg[fc]["covered"]
    top = keys[fc].most_common(4)
    print(f"  {fc[0]} {fc[1]}: " + "; ".join(f"{k} {n/cov:.2f}" for k, n in top))
print("\ntop keys per founder/cond, seed-weighted (each pair split over the keys its seeds gave):")
for fc in sorted(wkeys):
    cov = agg[fc]["covered"]
    top = wkeys[fc].most_common(4)
    print(f"  {fc[0]} {fc[1]}: " + "; ".join(f"{k} {n/cov:.2f}" for k, n in top))
