# B2a plan: settings fixed after Stage 0 (docs/b2_vesicles.md sections 5-7)

This file fixes what the spec leaves to Stage 0 (section 6). It is filled in as each step is
decided; Stage 1 is not run until it is complete.

## V4: V_DECAY = 0.0005 (decided 6 Dec 2026, after seeing V4; a change to the spec's criteria)

**What V4 found** (`v4_results.txt`, 10 worlds per V_DECAY, 20 x 20, V_CAP 40, to 500k): at
0.0001, 0.0002 and 0.0005 all 10 worlds alive, parasites present (share >= 5% in all 10), but the
grid full (median occupancy 100%, 99%, 98%); at 0.001 all 10 extinct (2.4k-35.8k). No setting
met the spec's criterion (b), 30-80% occupancy, so the spec's rule (take the highest passing
V_DECAY) chose nothing.

**Change, made after seeing the data:** V4's criteria are now (a) >= 8 of 10 worlds alive at
500k and (c) parasites present (share >= 5% at 500k in >= 5 worlds); occupancy (b) is reported,
not required. **V_DECAY = 0.0005** (David's decision): the highest tested value that passes (a)
and (c).

**Why:**
- With a full grid, competition between bags still happens: a full vesicle's daughter B, with
  no empty neighbour, replaces a neighbour (the overwrite rule, section 2), so vesicles compete
  through their daughters displacing neighbours. Empty space is not needed for group-level
  selection.
- A V_DECAY near the extinction threshold (between 0.0005 and 0.001) would make survival, the
  main readout of D2 and of Stage 1's comparisons, sensitive to small differences unrelated to
  the arms, so survival comparisons would be noisy.

**For information only** (does not change the decision): V4 at 0.0006, 0.0007, 0.0008 and
0.0009, the same 10 seeds (`v4fine_results.txt`): alive 10/10, 10/10, 7/10, 0/10; parasites
present in every living world; occupancy 96-98% (93-98% per world) wherever worlds live. The
threshold is all or nothing: every extinction (here and at 0.001) happens early, by 37k, while
the population grows from the 9 seed vesicles; a world that gets past that fills the grid. So
no V_DECAY in this range gives 30-80% occupancy.

## V5: the mixing interval N = 100 (6 Dec 2026)

**Division interval at V_DECAY 0.0005** (`v4_results.txt`): worlds k = 0, 1, 2 of V4's 0.0005
arm resumed from their 500k checkpoints for 10k steps with V_DEBUG 1 (`mech_v5.sh`, `v4.py
--div`). Median steps between a vesicle's divisions: **245** (quartiles 183-292; 30,368
completed intervals). An interval starts when a slot receives a daughter (A stays, B is placed)
and ends at that vesicle's next division; intervals ended by a death or an overwrite, or
already running when the log starts, are not counted, so this is the cycle of vesicles that do
divide. The other measure, occupied vesicle-steps per division over 400k-500k (all vesicle
time, including vesicles overwritten before dividing), is 473 (median over the 10 worlds).

**N** = a quarter of the median, rounded to a multiple of 100: 245 / 4 = 61 -> **100** (the
nearest non-zero multiple; the other measure, 473 / 4 = 118, also gives 100). D2 therefore runs
`V_MIGRATE 100` with `V_DECAY 0.0005`: a migration event about every 0.4 division cycles,
13 times as often as D1's interval of 1300.

## D2: m range shifted to {0, 0.0001, 0.0003, 0.001, 0.003, 0.01} (decided 6 Dec 2026, before D2 ran)

**Change, made before any D2 run:** the spec's range {0, 0.001, 0.003, 0.01, 0.03, 0.1} (section
7, shifted down once already on 6 Dec) becomes **{0, 0.0001, 0.0003, 0.001, 0.003, 0.01}**
(David's decision). Everything else in D2 is as specified: `V_MIGRATE 100` (V5), `V_DECAY
0.0005` (V4), 30 worlds per m (Part B seeds k = 0..29), to 500k, survival against m with exact
binomial 95% intervals, the parasite measures at 100k, 250k and 500k, and `m_ctl` by the spec's
rule.

**Why:** the range was set with D1's interval of 1300 in mind. At N = 100 the same m mixes about
13 times as often per step. D1's lethal arm (m = 0.1 every 1300 steps, about 7.7e-5 of the units
moved per step; 0/30 alive at 100k in the MIX gate) is matched at N = 100 by m of about 0.0077, so
0.01, 0.03 and 0.1 would sit at or above a rate already known to be lethal, and D2 runs 5 times
longer (500k against 100k). The new range spans per-step rates from about 1e-6 to 1e-4, around
that lethal point.

## D2 result: m_ctl = 0.001 (6 Dec 2026, `d2_results.txt`)

Survival at 500k (30 worlds each, exact 95% intervals): m = 0, 0.0001, 0.0003, 0.001: 30/30
[0.88, 1.00] each; m = 0.003 and 0.01: 0/30 [0.00, 0.12] (all dead by 53k and 30k, median 32k and
20k). By the spec's rule (survival at 500k >= 2/3 of the m = 0 arm's, i.e. >= 20/30), m = 0.0001,
0.0003 and 0.001 qualify, so **m_ctl = 0.001** (per-step mixing about 1e-5 of units; lethal from
0.003, about 3e-5, below D1's lethal 7.7e-5).

Parasites at m_ctl against m = 0 (living worlds, mean [min, max]): vesicles holding a parasite
0.82 [0.72, 0.93] vs 0.53 at 100k, 0.72 vs 0.47 at 250k, 0.53 vs 0.40 at 500k; parasite share of
molecules 0.58 [0.42, 0.83] vs 0.15 at 100k, 0.43 vs 0.13 at 250k, 0.23 vs 0.12 at 500k; one m_ctl
world was down to 153 occupied vesicles at 100k. m_ctl is the last tested value before the
lethal step (0.003), so the MIX arm sits close to the threshold; its survival over Stage 1's 2M
and 10M steps is not tested by D2's 500k.
