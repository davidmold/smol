# Side-by-side: the analyses of Stepney & Hickinbotham (2024) and ours

"On the Open-endedness of Detecting Open-endedness", Artificial Life 30(3):390-416
(doi:10.1162/artl_a_00399). Their code: uoy-research/Rstringmol (tag 1.1): an R package (with
its own C++ reaction engine) that pre-processes each record point (every 20k steps), and Susan's
Python (`python/figures.py`) that plots from the pre-processed CSVs. Checked 11 Dec 2026 on the
2021 paper's archive (`~/published/bio/biopaperdata` on aida), which holds the same 8 runs and
Rstringmol's `rprops` output for them.

## Coverage

| Paper | Measure | Their code | Ours | Status |
|---|---|---|---|---|
| Fig 1-2 | QNN and cumulative QNN per record point | `qnnhelpers.R`, `figures.qnn_plot` | `experiments/part_b/b1_qnn.py` with `SAMPLE=20000` | **Matches** (below) |
| Fig 3, Table 2 | Population size; min/max per half-run | `figures.pop_size` | popdy (converted with `tools/pub_convert.py`) | **Matches exactly** |
| Fig 4, Table 3 | Species count, new species per record point, total unique species | `figures.species_count` | popdy + species.tsv | **Matches exactly** (one value off by 1) |
| Fig 5-6, Tables A2-A9 | Stacked abundance by species; 12 most abundant species and sequences | `figures.species_12abundance` | `tools/replicators.py`, `length_traj.py` (top species) | Partial: easy to add as plotted here |
| Fig 7 | String length against species lifespan | `figures.length_lifetime` | none | Missing: easy (species.tsv + popdy) |
| Fig 8 | Heat map of string length over time | `figures.string_length_diversity` | `tools/length_traj.py` (median, p90 only) | Partial: easy |
| Fig 9 | Per species: self-replicates / no product / other (in vitro self-reaction) | `selfself` files, `figures.self_repl` | `tools/top_probe.py` (top species only); `oe_classify.selfrep` | Partial: easy to extend to all species |
| Fig 10-11 | Observed reactions classified: parasitic / mutual / hypercycle / non-replicating | `reaction_type.R` (`pairwise.properties`, `network.properties`) | **new: `experiments/published/oe_classify.py`** | **Matches** (below) |
| Fig 12 | Toggle-opcode executions per observed reaction (in vitro) | `ctogg` column | `oe_classify.py` (toggle count) | **Matches** (below) |

Not in their paper but in ours: behavioural classification from logged copies (`experiments/
parasites/classify.py`, findings section 18), the top-K community assay (`tools/assay.py`),
family and novelty measures against a neutral-drift null (`families.py`, `window_novelty.py`),
copy operations per product symbol (self-scan), time-shift swaps (sections 19, 31).

## Checks

**QNN.** `b1_qnn.py` on the converted runs, sampled every 20k steps, gives cumulative totals
1.0 above the paper's: it counts the first sample (the seed going from 0 to 100% of the
population). Without it: run 5 2.875 (paper 2.874), run 6 0.975 (paper 0.972), the extremes the
paper reports. Fix to make: drop the first sample when comparing with the paper.

**Population and species (Tables 2-3).** Every min/max and every unique-species total for runs
1-8 is identical to the paper's tables, except run 6's first-half species maximum (575 against
574). Note: the archive has snapshots every 10k steps for runs 5-8; only multiples of 20k are
record points.

**Reaction classes and toggles (Figs 10-12).** `oe_classify.py` reacts each observed (active,
passive) pair from a record point's `.conf` in vitro with smol's engine (mutation off, reacted
only if P(bind) > 0, at most 1001 steps as their `climit`), and applies their definitions,
including the flip reaction and the two self-reactions for hypercycles. Against their `rprops`
(nobs-weighted counts), runs 2 and 6 every 200k steps:

| run, step | repl (theirs / ours) | parasitic | mutual | hypercycle | toggles |
|---|---|---|---|---|---|
| 2, 200k | 786 / 785 | 289 / 289 | 497 / 496 | 0 / 0 | 232 / 232 |
| 2, 1.0M | 2295 / 2293 | 1150 / 1148 | 1145 / 1145 | 0 / 0 | 1968 / 1963 |
| 2, 1.6M | 5480 / 5480 | 108 / 108 | 5372 / 5372 | 2 / 2 | 18402 / 18404 |
| 6, 400k | 522 / 520 | 212 / 210 | 310 / 310 | 310 / 310 | 228 / 228 |
| 6, 1.0M | 1634 / 1634 | 482 / 482 | 1152 / 1152 | 1149 / 1149 | 1195 / 1193 |
| 6, 2.0M | 1957 / 1957 | 682 / 682 | 1275 / 1275 | 1273 / 1273 | 1625 / 1616 |

All 20 points agree within 1%. The remaining differences: our parse of the `.conf` reaction
blocks finds 2-4% fewer observed reactions than theirs (e.g. 1406 against 1458 at run 2, 200k;
37 of their 392 unique pairs have a different count), which shifts a few non-replicating
reactions; and stochastic `$` and `?` outcomes use different random generators. Not chased.

## Notes

- Their in-vitro test is the same idea as our probes: mutation off, binding assumed if P > 0.
  With a 10,000-step limit instead of 1,001 the classes are unchanged but toggle counts rise
  (long, looping reactions), so match the limit when comparing.
- The 2024 data set (doi:10.15124/88a8bad0-b23f-4afc-80a6-77e6358b7a8f) also has record points
  for the 12 runs that died (`NRECORD` in `python/oee_utils.py`: 2-18 record points each), which
  the 2021 archive does not. Those are the data for "analyse the runs that died".
- Table 1 of the paper: runs 9-20 (all extinct) were all 250x50 with 500 seeds in random pairs;
  runs 1-8 (all survived) were the other three configurations.
