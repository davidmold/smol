# rmix/death: does the R-mixed first pass separate survivors from dead worlds? (exploratory)

Exploratory analysis. No new runs: it reads the existing confirmatory exec.tsv files and uses in-vitro
smol-react traces. The set is **orig I2R2W2F2, all 80 confirmatory worlds**: 35 survived to 2M and
45 went extinct. The world list and fates come from `../../t2c/results/worlds.tsv`.

## Question

For each world, take the dominant executors near the end of its life. In loop 1 of the active's
first copy pass, does R run over the active's own strand before `^B` moves it to the passive? This
is the "R-mixed first pass" (the founder has no such pass, because its `^B` comes before any `=`).

## Method

1. **Windows** (`worlds80.txt`). Each window is 10k steps of exec.tsv.
   - Survivors: (1.99M, 2M], the same window as the 35-survivor rmix probe.
   - Dead worlds: the extinction-step checkpoint holds an empty grid, so "the last checkpoint
     before extinction" is taken to be the last 100k checkpoint C below t_ext, and the window is
     (C−10k, C].
   - 19 dead worlds die before 100k and have no such checkpoint. For these the window is the last
     10k steps of exec.tsv with any rows, ending at the last row step tl.
   - **Deviation/sensitivity:** every dead world is also surveyed in the final window
     (tl−10k, tl] (`survey_final.tsv`).
2. **Dominant executors** (`survey_t.py`, i.e. `../survey.py` with a window argument). The rule
   is unchanged from the rmix probe: take executors in order of exact copies made until they
   cover at least 50% of exact copies, with at most 40 executors.
   - Output: `survey_primary.tsv` (80 worlds, 519 rows) and `survey_final.tsv` (45 worlds).
3. **Trace** (`firstpass.py`). Each distinct executor sequence is traced with itself using
   `smol-react --self --steptrace --pointers 2222`, with 1001 steps and seeds 1–3.
   - If no counted `=` runs with itself, the executor is traced with its most frequent arena
     partner instead, using the reaction in which it is the active.
   - A counted `=` is one with R inside its strand. The first switch is the first step at which
     R moves from the active to the passive.
   - Classes:
     - **firstpass**: at least one `=` with R on the active before the switch, at least one
       after it, and the switch is `^B`.
     - **noFP**: the switch is `^B` but no `=` comes before it (founder-like).
     - **noB**: R never reaches the passive (no `^B` executed).
     - **nocopy**: no counted `=` at all.
     - **otherSw**: some other switch (none found).
   - All 540 sequences gave the same class on all three seeds: firstpass 314, noB 130, noFP 70,
     nocopy 26.
   - Validation: founder → noFP; `?=?>K$O^BC=?F>$UQ%}HD` and `==?>$VBO^BR$=?>$BO%}OB` →
     firstpass; `?$^CBAT^$AB>CM$=C?D>D^D%O` and the W1 RND23 dimer executor → noB.
4. **World call** (`summary.py`). A world counts as R-mixed if executors in the firstpass class
   make at least half of the listed executors' exact copies. The top executor's class is also
   reported. Fisher's exact test is two-sided.
   - Output: `summary_out.txt`.

## Results

> **Read with the time-matched comparison below.** The table here compares survivors measured at
> 2M with extinct worlds measured just before they died (median about 110k; 19 of 45 before 100k),
> so it compares late populations with early ones. Matched by time, the difference is not there
> (16 R-mixed extinct worlds against 20.0 expected, p 0.23).

| | R-mixed first pass | not | |
|---|---|---|---|
| survived | **29** / 35 | 6 | |
| dead | **16** / 45 | 29 | Fisher two-sided p = 3.2e-5 |

- Classifying worlds by the top executor alone gives 28/35 vs 16/45 (p = 9.8e-5).
- The dead-world sensitivity window (last 10k before extinction) gives the same calls in all 45
  dead worlds: 16/45 R-mixed.

**What the non-R-mixed worlds are, by fate:**

- **Dead, 29:**
  - 27 are noFP: the executor runs `^B` with no first pass, as the founder does. Their engines
    are founder-shaped (`…^B>C$=?>$$…`).
  - 1 is noB: WORLD1_RND13.
  - 1 is nocopy: WORLD3_RND13.
- **Survived, 6:**
  - 5 are noB (W1 RND23, RND29, RND33; W3 RND31, RND39). These are the `^B`-less executors
    already seen in the rmix probe.
  - 1 is noFP (W1 RND15, with 0.43 firstpass).

**The contrast is really noFP vs the rest**, not "has the first pass" vs "not". Both of these
were computed post hoc:
- Dominant noFP: survivors 1/35, dead 27/45 (Fisher p = 2.2e-8).
- Dominant noB: survivors 5/35, dead 1/45 (p = 0.08), if anything leaning towards survival.

**Extinction times (dead worlds):**
- Range 39,422 to 1,597,275; 19 of 45 die before 100k. Per-world times are in
  `summary_out.txt`.
- The class does not predict *when* a world dies:
  - R-mixed dead worlds (n = 16): median t_ext 115k.
  - noFP dead worlds (n = 27): median 105k.
  - Mann–Whitney of R-mixed vs not-R-mixed dead worlds: z = 0.17, p ≈ 0.87.
  - Before 100k: 6 of 16 R-mixed vs 13 of 29 not.
- The 16 dead R-mixed worlds die from 39k (W3 RND01) to 1.6M (W1 RND06), so the first pass is no
  guarantee of survival.

**Dead worlds whose executors lacked `^B` or the first pass:**

- **No first pass (noFP), 27 worlds.** 26 of these are 100% noFP and W1 RND38 is 80% noFP. The
  worlds, with t_ext:
  - W3 RND27 (40,510); W1 RND18 (56,256); W1 RND38 (56,978); W1 RND26 (58,286); W1 RND12 (63,023);
  - W1 RND24 (65,725); W3 RND02 (66,167); W1 RND09 (68,218); W3 RND15 (78,913);
  - W3 RND06 (80,950); W3 RND18 (87,279); W1 RND31 (97,305); W3 RND04 (98,478);
  - W3 RND14 (105,493); W3 RND12 (108,098); W3 RND22 (115,538); W1 RND27 (145,069);
  - W1 RND34 (148,947); W3 RND23 (248,394); W3 RND36 (261,157); W3 RND20 (458,376);
  - W1 RND05 (478,601); W1 RND16 (479,671); W3 RND21 (521,127); W3 RND05 (749,022);
  - W1 RND10 (1,066,844); W1 RND25 (1,275,388).
- **No `^B`:**
  - W1 RND13 (t_ext 1,136,540): 69% noB in the primary window and 100% in the final window. Its
    executors are `$=?>DDALT%=Y`-type, with no `^B`.
  - W3 RND38 (579,061): a 33% noB minority in the primary window, but the world is R-mixed, and
    its final window is 100% firstpass.
- **No copy in vitro:** W3 RND13 (1,252,205). Its dominant executor, the code-heavy
  `%=?$%=?D…$$$B^C>B$=?>`, makes about 54% of arena exact copies but runs no counted `=` with
  itself or its partner in smol-react. The trace says nothing about its first pass; its arena
  reactions need a different look.

## Time-matched comparison (added 18 Dec 2026)

**Why.** The primary windows differ in time: survivors (1.99M, 2M], extinct worlds just before
extinction. The 2×2 above therefore cannot separate "the first pass goes with survival" from
"survivors had longer to evolve it".

**Method.** Each of the 35 survivors was surveyed again in every one of the 29 distinct windows
used for the extinct worlds. The executor rule is unchanged (`survey_t.py`, 1,015 world-windows,
`survey_matched.tsv`). The 2,231 executor sequences not already classified were traced with
`firstpass.py` (`firstpass_matched.tsv`; seeds agree for every sequence). Each extinct world is
then compared with the survivors in its own window. `matched.py` gives the stratified exact test:
the total of R-mixed extinct worlds, given each window's margins, as a sum of hypergeometrics,
two-sided. It also gives the Mantel–Haenszel odds ratio. The same 35 survivors enter every window,
so the strata are not independent samples.

**Result** (`matched_out.txt`):
- **R-mixed:** 16 of 45 extinct worlds, against **20.0 expected** from the survivors measured in
  the same windows. Stratified exact p **0.23**, MH odds ratio (extinct vs survivors) 0.67.
- **Dominant noFP** (`CLASS=noFP`, `matched_noFP_out.txt`): 27 of 45 extinct, against 22.6
  expected. p 0.14, OR 1.59.
- **Survivors' R-mixed share by window:**

  | window ending | 31k–34k | 43k–59k | 65k–93k | 100k | 200k | 300k | 400k | 500k | 700k–1.5M | 2M |
  |---|---|---|---|---|---|---|---|---|---|---|
  | R-mixed / 35 | 0 | 4–9 | 10–14 | 16 | 20 | 21 | 24 | 26 | 24–27 | 29 |

  The founder has no first pass. Among the survivors, the share with it rises from 0 of 35 at about
  30k to 29 of 35 at 2M.

So the primary contrast (p 3.2e-5) and the post-hoc noFP contrast (p 2.2e-8) both reflect *when*
the two groups were measured. At matched times, the extinct worlds' executors have the first pass
about as often as the survivors' executors did at that time.

## Caveats

- This is post hoc and exploratory, with one condition and one window rule per world. The noFP
  and noB contrasts were not planned.
- The window is the last 100k checkpoint before extinction, not the extinction checkpoint (which
  is empty). For early deaths it is the last 10k with copies. The final-window check agrees.
- The class comes from an in-vitro self (or partner) trace with POINTERS 2222, not from the arena
  reaction itself.
- Correlation only: it does not show that the first pass causes survival.
- The primary comparison is confounded by measurement time; see the time-matched comparison.

## Files

- `worlds80.txt`: the world list with fates and windows.
- `survey_t.py`, `firstpass.py`, `summary.py`, `matched.py`: the scripts.
- `survey_primary.tsv`, `survey_final.tsv`, `firstpass.tsv`, `summary_out.txt`: outputs.
- `survey_matched.tsv`, `firstpass_matched.tsv`, `matched_out.txt`, `matched_noFP_out.txt`: the
  time-matched comparison.

Rerun:

```
python3 firstpass.py SMOL_REACT survey_primary.tsv survey_final.tsv > firstpass.tsv
python3 summary.py worlds80.txt survey_primary.tsv firstpass.tsv survey_final.tsv > summary_out.txt
python3 firstpass.py SMOL_REACT survey_matched.tsv > firstpass_all_matched.tsv   # or only the new sequences
python3 matched.py worlds80.txt survey_primary.tsv survey_matched.tsv firstpass.tsv firstpass_matched.tsv > matched_out.txt
CLASS=noFP python3 matched.py worlds80.txt survey_primary.tsv survey_matched.tsv firstpass.tsv firstpass_matched.tsv > matched_noFP_out.txt
```

The survey was run on aida, against the t2c run directories, with `~/smenv/bin/python`.
