# Generic OE measures (Stepney & Hickinbotham 2024) on the 560 Tango confirmatory worlds

**Exploratory (17 Dec 2026), not part of the confirmatory analysis.** No new runs: read-only on
`~/gpuruns/tango/t2c/*` (popdy, species.tsv, 100k checkpoints); `t2c_frozen` and the validated
binaries untouched. Code mapped from `experiments/tango/oe_inventory.md` (items 1–9).

Tables: `report/summary.md` (every founder × condition × layout, survivors and all worlds, median
[IQR] over worlds). Figures: `report/*.png`. Per-world values: `out/out_t2c/worlds.tsv`,
`out/classes.tsv` (per checkpoint); published runs: `out/out_pub/`.

## What was computed

| measure | how | script |
|---|---|---|
| QNN evolutionary activity (their Figs 1–2) | record points every 20k steps (101 points, 0..2M); species share p(i,t); activity = sum of (p(i,t) − p(i,t−1))² over species whose share rose; t = 0 counts 0. Total, first half (points 1–50), second half (51–100) | `popdy_oe.py` |
| population and species min/max per half | record points 2–50 (40k–1M) and 51–100 (1.02M–2M), as in their Tables 2–3 | `popdy_oe.py` |
| species count, new species, total unique | species present per record point; new = first point at which a species is seen; total unique over the run | `popdy_oe.py` |
| top-12 abundance | the 12 species with the highest peak count (`out/out_t2c/top12.tsv.gz`); the table reports the top-1 peak | `popdy_oe.py` |
| length vs lifespan | species with lifespan > 1 record point and length 3–150: n, median lifespan (record points), Spearman rho(length, lifespan) | `popdy_oe.py` |
| reaction classes (their Figs 10–11) | every bound (active, passive) pair in each 100k checkpoint, weighted by nobs; oe_scan.py's `classify` unchanged: one in-vitro run per directed pair (plus the flip and the two self-reactions), mutation off, ≤ 1001 steps, **first product only**; Repl1/Repl2, parasitic, mutual, hypercycle, conversion | `ckpt_pairs.py`, `engine.py`, `classes.py` |
| toggles (their Fig 12) | `^` executions in the observed reaction; nobs-weighted mean over reactions that end in < 1001 steps | `classes.py` |

Class shares per world are pooled over its checkpoints (observed reactions), then summarised over worlds.

## Deviations from their method

1. **20 class points per run against their 100.** Tango keeps bound pairs only in the 100k
   checkpoints. For the published comparison row, their runs are sampled at the same 100k points
   (from `experiments/published/scan_pub.tsv`, our oe_scan on the 2021 archive).
2. **Engine.** Their engine (`react_id`) has classic chemistry only (POINTERS 2222). Tango
   conditions need the world's POINTERS, so every Tango reaction was run with
   `smol-react 1001 --compat --steptrace --pointers PTR` (`--compat` reseeds MT19937 with 4357
   before each reaction, so each reaction is independent, like one react_id call). This applies
   to all four conditions, I2R2W2F2 included, so the conditions share one engine. The published
   row still comes from react_id. The cross-check below measures the difference.
3. **Step 0.** Tango's popdy has no step-0 sample, so step 0 is the founder alone (one species,
   100%). The 2021 archive has a step-0 row. QNN at t = 0 is 0 either way, so this only affects
   the first increment (20k).
4. **Dead worlds** count 0 molecules and 0 species after death. They are in the "all worlds"
   tables only. A world that dies before 100k has no checkpoints, so "n with reactions" can be
   below n.
5. Their rule, not ours, as David asked: one run per pair and the first product only (not the
   Tango pipeline's 5 seeds and all products).

## Engine cross-check (run before the other conditions, as required)

On the orig I2R2W2F2 checkpoints (80 worlds, 2,091,864 directed reactions), `react_id` and
`smol-react --pointers 2222` were compared (`run/xcheck.py`, output `run/xcheck_out.txt`):

| | value |
|---|---|
| bind disagreements | 0 |
| identical raw record (bind, both outputs, first product) | 93.34% |
| same step count | 99.63% |
| **same class, observed (checkpoint, pair) entries (926,020)** | **99.92%** |
| same class, distinct pairs (905,165) | 99.92% |
| same class, nobs-weighted | 99.88% |
| class shares smol / react_id: replicating | 0.6152 / 0.6161 |
| parasitic | 0.1959 / 0.1962 |
| mutual | 0.4192 / 0.4200 |
| hypercycle | 0.0057 / 0.0057 |
| conversion | 0.0172 / 0.0172 |

The pair-level agreement is above the ~99% threshold, so the other conditions were run. The 6.7%
of reactions with a different raw record are likely the two engines' different random draws in
stochastic `$` searches. That is not checked further: it almost never changes the class.

## Sanity check: orig I2R2W2F2 against the published runs

The orig founder under classic POINTERS (I2R2W2F2) is the closest Tango group (founder and condition) to their setup.
Survivors (n = 35, both layouts pooled) against their runs 1–4 and 7–8 (2021 archive), median [IQR].
**20 Dec:** runs 5–6 (box-rand: 100×125, 51 founders in random pairs) are left out because their founder
layout differs from runs 1–4 (125×100) and 7–8 (250×50), both 121 founders in a block. They are kept only for
the QNN reproduction check below. The published column was for all 8 runs before 20 Dec (QNN total 1.67
[1.47–1.95]); the Tango column is unchanged.

| measure | Tango orig I2R2W2F2 survivors | published runs 1–4, 7–8 |
|---|---|---|
| QNN total | 1.89 [1.54–2.39] | 1.67 [1.51–1.77] |
| QNN first / second half | 1.31 / 0.58 | 1.22 / 0.39 |
| population min / max, 2nd half | 5,790 / 11,200 | 6,720 / 11,400 |
| species max, 1st / 2nd half | 823 / 1,260 | 923 / 1,320 |
| total unique species | 42,100 [35,400–58,500] | 43,500 [38,600–53,800] |
| top-1 peak abundance | 3,110 | 3,780 |
| long-lived species: median lifespan; rho(length, lifespan) | 4 points; −0.27 | 4 points; −0.25 |
| replicating / parasitic / mutual share | 0.650 / 0.202 / 0.444 | 0.661 / 0.220 / 0.440 |
| hypercycle share | 0.0006 [0.00002–0.003] | 0.0002 [0.00003–0.05] |

The orig I2R2W2F2 survivors' medians fall within the published runs' range (min–max) on every measure, with runs 1–4 and 7–8 as with all 8. The
time courses overlap too (`report/sanity_orig_vs_published.png`,
`report/classes_orig_vs_published.png`). Our popdy code reproduces the paper's published values
on their own runs: QNN 2.875 vs 2.874 (run 5) and 0.975 vs 0.972 (run 6).

Outliers among the 35 are the worlds the rmix survey already flagged: **W3 RND31** (no copiers)
has ~11,000 species among ~11,000 molecules in the second half (918,617 unique, QNN 0.16), and
**W1 RND33** (self-copying) has 245,694 unique with a late rise to 8,803 species. W1 RND23 and
RND33 (self-copying) have late checkpoints with replicating shares below 0.3. Medians are robust
to these, but means would not be.

## What the other groups show (descriptive only, no tests)

- **P16 and S16 (I2R2W2F2 and I2R1W2F2):** low QNN (medians 0.26–0.33, about a sixth of orig),
  but about twice orig's total unique species (76k–91k) and up to ~1,200–1,700 species at once;
  long-lived species have a median lifespan of 3 record points against orig's 4. That pattern fits
  high turnover without large shifts in abundance. S16 executes almost no toggles (0.0015–0.003 `^`
  per reaction), against P16's 0.07–0.8 and orig's 1.2–1.9.
- **sr4:** in I2R2W2F2 and I2R1W2F2, the parasitic share is very low (0.02–0.04) and the mutual
  share high (0.65–0.80). Under I0R1W2F2 and I2R0W2F2 the parasitic share is 0.12–0.17. sr4 has
  the longest-lived species (median 4–7 record points), the lowest species counts (max ~400–950)
  and the weakest length–lifespan correlation (rho about −0.1 against about −0.3 elsewhere).
- **I2R0W2F2 (R on the partner):** survivors of orig, P16 and S16 have large hypercycle shares
  (medians 0.13–0.49; at most 0.03 elsewhere), and the highest QNN within P16, S16 and sr4. These
  groups are small and selected (orig 10, P16 13, S16 4 survivors of 40–80), so survivor
  selection may account for much of this. sr4 I2R0W2F2 has no hypercycles (median ~0).
- Across all groups, the length–lifespan correlation among long-lived species is negative
  (shorter species live longer), as in the published runs.

These are descriptions of 20 class points and 101 popdy points per world. None of them is a
tested result.

## Reproducing

All of this ran on aida (popdy, pair extraction, summary) and WSL (in-vitro reactions), in about
2.5 hours:

```
# aida, read-only on ~/gpuruns/tango/t2c (worlds560.txt: founder TAB world dir)
python3 popdy_oe.py out_t2c worlds560.txt; python3 popdy_oe.py out_pub worlds_pub.txt
python3 ckpt_pairs.py pairs.tsv.gz worlds560.txt
# WSL: in-vitro reactions per POINTERS (run/runall.sh), then classes (run/runcls.sh)
python3 classes.py needs pairs.tsv.gz PTR needs_PTR.tsv
python3 engine.py smol smol-react PTR needs_PTR.tsv cache_smol_PTR.tsv
python3 classes.py pairs.tsv.gz cls_COND.tsv cache_smol_PTR.tsv --cond COND
# aida (matplotlib in ~/smenv)
~/smenv/bin/python summarise.py report out_t2c/worlds.tsv out_t2c/series.tsv.gz \
    out_pub/worlds.tsv out_pub/series.tsv.gz classes.tsv experiments/published/scan_pub.tsv
```

The pair file (97 MB) and the reaction caches (33M rows) were regenerable scratch and were not
kept. smol-react: the local `target/release/smol-react` build from main. react_id: the build in
`~/observe-build/react_id` on aida (md5 0dae5c64538f3bd83fd3d83d18394ad4).

## Neutral shadow for QNN (added 17 Dec; our own construction)

`shadow/README.md`: a Bedau-style neutral shadow for QNN (Stepney & Hickinbotham use none), built
from popdy and species.tsv. Every survivor's QNN exceeds its shadow, and the ranking of groups is
unchanged. The shadow is mostly the entry term, depends strongly on grid resolution and undercounts
turnover; see the caveats there.
