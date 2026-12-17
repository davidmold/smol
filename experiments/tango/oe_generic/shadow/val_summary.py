#!/usr/bin/env python3
"""Exploratory (17 Dec 2026): summary of qnn_shadow.py --validate output (our own neutral shadow):
per world and replicate, at how many grid points the shadow equals the real population, new-species
count, births and deaths applied; and run totals.   val_summary.py VAL.tsv [VAL.tsv ...]"""
import collections, csv, sys
for path in sys.argv[1:]:
    print(f"== {path}")
    G = collections.defaultdict(list)
    for r in csv.DictReader(open(path), delimiter="\t"):
        G[(r["founder"], r["world"], r["rep"])].append(r)
    for (f, w, rep), g in G.items():
        eq = lambda a, b: sum(r[a] == r[b] for r in g)
        tot = lambda k: sum(int(r[k]) for r in g)
        print(f"{f} {w} rep {rep}: grid points {len(g)}; equal: N {eq('N_real', 'N_shadow')}, new species "
              f"{eq('newsp_real', 'newsp_shadow')}, births {eq('births_real', 'births_applied')}, deaths "
              f"{eq('deaths_real', 'deaths_applied')} | totals: new species {tot('newsp_real')}, species.tsv births "
              f"{tot('sptsv_born')}, births {tot('births_real')}, deaths {tot('deaths_real')}, species present at the "
              f"end real/shadow {g[-1]['species_real']}/{g[-1]['species_shadow']}")
