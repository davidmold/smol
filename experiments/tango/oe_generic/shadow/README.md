# QNN against a neutral shadow: exploratory, our own construction

**Exploratory (17 Dec 2026). The shadow is our own construction, not Stepney & Hickinbotham's:**
their paper (§3.1, p. 4) describes QNN as the measure to use when no neutral shadow is available
(Droop & Hickinbotham 2012), and their code computes none. No new Stringmol runs: read-only on
popdy001.dat and species.tsv of the 560 Tango confirmatory worlds and the 8 published runs (runs 1–4 and 7–8 in the tables since 20 Dec; 2021
archive, converted).

Tables: `qnn_shadow.md`. Code: `../qnn_shadow.py` (shadow + QNN), `summarise_shadow.py` (tables),
`val_summary.py` (validation). Per-world, per-replicate output: `sh_t2c_20k.tsv`, `sh_pub_20k.tsv`,
`sh_t2c_1k.tsv`.

## Construction

Bedau-style: the shadow keeps the real system's births and population size, but who dies and who
reproduces is independent of species. From popdy on a grid of R steps, for each transition:

- **Species births are kept:** a species first seen at grid point k enters the shadow as the same
  species, at k, with its real count.
- **Other changes are neutral:** for the other species, the real falls add up to D deaths and the
  real rises to B births. The shadow loses D molecules chosen at random (multivariate
  hypergeometric), then gains B molecules whose parent species is drawn in proportion to abundance
  (multinomial).
- So the shadow's population equals the real one at every grid point, and so do its births,
  deaths and new species.
- QNN is computed on the shadow with popdy_oe.py's formula, copied unchanged. The shadow script's
  observed QNN matches `out/out_t2c/worlds.tsv` and `out/out_pub/worlds.tsv` in all 568 worlds × 3
  values.
- 10 replicates per world, seeded from (founder, world, replicate), so the results are
  deterministic.

**Grid.** The primary grid is 20k steps, the only resolution common to all published runs (runs
1–4 were sampled every 20k, runs 5–8 every 10k). Tango is also run at its own 1k resolution as a
sensitivity check. Tango has no step-0 sample, so its shadow starts from the real composition at
the first grid point.

## Validation (`validation.txt`; orig I2R2W2F2 W1 RND02, P16 I2R2W2F2 W1 RND01, published run 6)

At every grid point, for every checked replicate, at both 20k and 1k, the shadow matches the real
world on:
- population;
- number of new species;
- births applied;
- deaths applied.

That is 99/99 grid points at 20k (100/100 for run 6) and 1999/1999 at 1k. For example, orig RND02
at 20k has 37,401 species births, 273,327 other births and 485,259 deaths. The shadow ends with
more species present than the real world (1,029 vs 527), as expected when no species is favoured.

## Results (survivors; medians over worlds; full tables in `qnn_shadow.md`)

| founder | condition | n | QNN obs | shadow 20k | obs − shadow 20k | shadow 1k | obs − shadow 1k |
|---|---|---|---|---|---|---|---|
| orig | I2R2W2F2 | 35 | 1.889 | 0.350 | 1.538 | 0.028 | 1.859 |
| orig | I2R0W2F2 | 10 | 1.224 | 0.286 | 0.988 | 0.016 | 1.208 |
| sr4 | I2R2W2F2 | 40 | 1.065 | 0.103 | 0.902 | 0.008 | 1.055 |
| sr4 | I2R1W2F2 | 40 | 0.922 | 0.114 | 0.794 | 0.010 | 0.913 |
| sr4 | I2R0W2F2 | 25 | 1.611 | 0.136 | 1.506 | 0.010 | 1.602 |
| sr4 | I0R1W2F2 | 40 | 0.735 | 0.082 | 0.625 | 0.009 | 0.726 |
| P16 | I2R2W2F2 | 40 | 0.313 | 0.093 | 0.221 | 0.015 | 0.298 |
| P16 | I2R1W2F2 | 40 | 0.302 | 0.073 | 0.208 | 0.015 | 0.287 |
| P16 | I2R0W2F2 | 13 | 0.744 | 0.151 | 0.520 | 0.016 | 0.730 |
| S16 | I2R2W2F2 | 40 | 0.278 | 0.075 | 0.203 | 0.015 | 0.264 |
| S16 | I2R1W2F2 | 40 | 0.297 | 0.077 | 0.210 | 0.015 | 0.283 |
| S16 | I2R0W2F2 | 4 | 0.989 | 0.253 | 0.675 | 0.022 | 0.964 |
| published runs 1–4, 7–8 | (2021) | 6 | 1.667 | 0.226 | 1.406 | – | – |

Per-half values and IQRs are in `qnn_shadow.md`.

20 Dec: the published row now uses runs 1–4 and 7–8 only (runs 5–6, box-rand with 51 founders in random
pairs, have a different founder layout); with all 8 it was n = 8, shadow 0.238, observed − shadow 1.406.

- **Every survivor beats its shadow.** Every survivor's observed total exceeds all 10 of its shadow
  replicates, at both resolutions; per half, all but one world at 1k in the second half. This is
  not informative on its own, because the replicates barely differ (range about 0.06% of the shadow
  value at 20k), so "obs > all shadows" only says obs > shadow.
- **The ranking of groups (founder and condition) doesn't change.** Subtracting the shadow leaves the order as it was:
  orig ≈ published > sr4 > P16 ≈ S16 under I2R2W2F2 and I2R1W2F2. P16 and S16 keep 13–16% of
  orig's value: about 0.2 against 1.54 at 20k, and 0.26–0.30 against 1.86 at 1k.
- **The 20k shadow takes a larger share from P16 and S16** (about 30%) than from sr4 (about 10%),
  because more of their QNN comes from species entering (entry share 0.27–0.30 against sr4's
  0.09–0.13).

## What the shadow is and isn't (read before using the numbers)

1. **Mostly the entry term.** Neutral reshuffling of existing species gives almost no QNN: in
   orig RND02 it is about 0.003 of the 20k shadow's 0.559. Nearly all of the shadow's QNN is new
   species entering at their real size. The coarser the grid, the more real (possibly selective)
   growth that size includes. So the shadow depends strongly on resolution: orig I2R2W2F2's median
   shadow is 0.350 at 20k and 0.028 at 1k. In orig RND02 it is 0.56 at 20k, 0.19 at 10k and 0.03 at
   1k. The 1k shadow is closer to Bedau's, where components enter at their founding size, but the
   published runs can't be shadowed at 1k.
2. **Turnover is undercounted.** Births and deaths here are net changes per grid interval. The
   real turnover is much larger. In copies.tsv (placed products, counted over the whole run):

   | world | real births | births counted at 1k | births counted at 20k |
   |---|---|---|---|
   | orig RND02 | 7.80M | 1.29M | 0.27M |
   | P16 RND01 | 11.19M | 1.52M | 0.31M |

   So the shadow has much less neutral drift than a shadow driven by every real birth would have.
3. **The shadow is well mixed.** The worlds are a grid with local placement, and the shadow
   ignores space.

A shadow driven by the real placed births (copies.tsv, product species per 1000 steps) would fix
point 2 for Tango. The published archive has no copies.tsv, so it would have no published
counterpart. Whether more drift would change the picture is untested. My rough expectation that
well-mixed drift stays small at N ≈ 10k is a hypothesis, not a result.

## Reproducing (aida, about 15 minutes with JOBS=6)

```
qnn_shadow.py sh_pub_20k.tsv worlds_pub.txt --res 20000
qnn_shadow.py sh_t2c_20k.tsv worlds560.txt --res 20000
qnn_shadow.py sh_t2c_1k.tsv  worlds560.txt --res 1000
qnn_shadow.py val_out_20k.tsv VAL3 --validate val_20k.tsv          # VAL3: the three validation worlds
qnn_shadow.py val_out_1k.tsv  VAL2 --res 1000 --validate val_1k.tsv  # the two Tango ones
summarise_shadow.py qnn_shadow.md sh_t2c_20k.tsv sh_pub_20k.tsv sh_t2c_1k.tsv
val_summary.py val_20k.tsv val_1k.tsv > validation.txt
```
