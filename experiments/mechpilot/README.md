# Mechanism probe (exploratory, Dec 2026)

Steps 1 and 2 of the plan of 22 Dec 2026 (probe and validation). Not yet run on the exploratory
Tango worlds, and not in the report. Builds on `docs/mechanisms.md` (M1, M3).

## smol-mech: classifying reactions by mechanism

### Purpose

QNN measures how much the population churns, not whether anything new in kind appears. smol-mech
is the first part of a measure based on mechanisms. It classifies the reactions that make
products in a run by *what the reaction does*:
- whose code runs;
- which strand is read and which is written;
- how many symbols each loop pass copies;
- which pointers are switched between strands;
- what the product is compared with the two inputs;
- how the reaction ends.

We can then count mechanism types that appear and establish themselves over a run. It works on
existing runs and needs no new logging.

### Why existing runs are enough

A reaction's behaviour is fixed by three things: the two sequences, the chemistry settings, and
the random draws (label searches and `?` tests). Runs already record the first two:
- `copies.tsv`, or `exec.tsv` where present, lists every reaction that made a product, with the
  two species and the number of products, per 1,000 steps;
- `species.tsv` gives every species' sequence;
- `run.conf` gives the chemistry, including the pointer condition.

So we can take any logged reaction and run it again outside the grid. For the random draws we use
several seeds.

### How it works

**1. Choosing reactions.** A Python driver (`mechprobe.py`) splits the run into windows of
500,000 steps. In each window it ranks the pairs of species that reacted by how many products
they made. It takes pairs from the top until they account for 95% of the window's products, or a
cap is reached.

**2. Same chemistry as the run.** smol-mech reads the run's own `run.conf` and sets up the
chemistry exactly as the simulator does: pointer condition, deletion rule, instruction language,
and the rest. One deliberate difference: mutation is off, so we see the mechanism rather than
copying errors. Features it doesn't support (two-sided reactions, strand copying, translation,
cell energy, lysis, vesicles) make it stop with an error rather than give wrong answers.

**3. Same roles as the run.** In the world, the molecule whose binding alignment starts later
becomes side 1, the one whose pointers start on its own string. smol-mech works out the alignment
in the same way and checks that the logged side 1 molecule comes out as side 1. If it can't, it
flags the pair instead of running it. In the 560 worlds checked, this never happened.

**4. Same engine as the run.** The replay calls the simulator's own single-step function, the
same code the world uses, not a reimplementation. Each pair is run 5 times with seeds 1 to 5 (a
fresh generator for each run), up to 20,000 steps.

**5. Recording what happens.** At every step it records:
- the instruction executed and which strand it was read from;
- the strand each of the four pointers (I, R, W, F) is on;
- each copy (`=`), with the strand read and the strand written;
- backward jumps of the instruction pointer, which count loop passes;
- `^` instructions that move a pointer to the other strand;
- products as they are cut off;
- how the reaction ends: normally, or with side 1 or side 0 destroyed.

For each product it also computes the four-letter strand code that `exec.tsv` records in the
world, using the same rule. This lets us check the replay against what actually happened.

**6. Turning a trace into a mechanism key.** Each replay is reduced to a short key with six parts:

| Part | Meaning | Example |
|---|---|---|
| Code path | Which strands the code ran on, in order | `a` (side 1's own code), `p` (side 0's), `apa` (switched and switched back) |
| Copy modes | Strand read, then strand written, for each copy | `pa`: read side 0, write onto side 1. `aa`: side 1 copies itself. |
| Symbols per pass | Copies per loop pass, binned 0 / 1 / 2 / 3+ | `pp2` is an unrolled loop copying 2 symbols per pass |
| Toggles | Pointers a `^` moved to the other strand | `togF`, or `tog-` for none |
| Product | What came out | `A` copy of side 1, `P` copy of side 0, `frag` other, `long` longer than both inputs |
| End | How the reaction ended | `done`, `actx` / `pasx` (side 1 / side 0 destroyed) |

A pair's key is the one it gives most often over the 5 seeds. We also record how many seeds gave
that key, which shows whether the mechanism is reliable or depends on chance.

Example: `Ia|aa|pp2|tog-|A|done` reads as: side 1's code runs; it reads and writes its own
strand, copying 2 symbols per pass; no pointer switches strand; the product is a copy of side 1;
the reaction ends normally. In other words, an unrolled self-copier that uses its partner only as
a catalyst.

(The letters `a` / `p` and `act` / `pas` are data codes for side 1 / side 0, kept to match
`exec.tsv`.)

### Limits

- It sees what a pair of species does, not what happened in each reaction on the grid. Reactions
  cut short when a bound pair decays aren't reproduced.
- It covers only reactions that made a product. Reactions that made nothing are recorded only in
  checkpoints, every 100,000 steps.
- The key is a first version. Some parts may split one mechanism in two. For example, a `^` that
  has no effect on the product would still make a different key. A knockout test (remove the `^`,
  see whether the product changes) is planned to settle this.
- The pointer condition limits which keys are possible. For example, with R fixed on side 0, `pa`
  is the only copy mode. So counts should be compared within a condition, not across conditions.
- It is exploratory and not part of any frozen analysis.

## Files

- `src/bin/smol-mech.rs`: `smol-mech CONF [--seeds K] [--seed0 S] [--maxsteps N] [--knockout] < PAIRS`, with
  PAIRS lines `tag act_seq pas_seq`. Prints one TSV row per (pair, seed): products (A, P or nLEN),
  each product's exec.tsv letters, the code path, copy modes, `=` count, loop passes, toggled
  pointers, opcode counts, the end, and whether each input was changed. A new binary: no existing
  output changes.
- `mechprobe.py WORLD SMOL_MECH OUT [--window 500000 --cover 0.95 --cap N --seeds 5]`: the driver
  (step 1 above); writes `OUT.pairs.tsv` (modal key, seed stability, replay codes, in-world codes)
  and `OUT.windows.tsv` (coverage).
- `validate.py DIR`: agreement with exec.tsv, coverage, stability, keys per founder and condition.
- `check_vs_react.py`: gate, smol-mech's products equal smol-react `--steptrace`'s.
- `run_conf.sh`, `gate.sh`: the aida launchers for the step 2 run and the gate.
- `mechpilot.py`: the first pilot (top 25 pairs, smol-react per call); superseded.

## Step 2 results: 560 confirmatory worlds (t2c, 0-2M, 500k windows, cap 1000 pairs)

Run on aida, `~/mechpilot/v1` (binary `~/smol-mech`, separate checkout), about 20 minutes.

| founder | condition | worlds | coverage | exact | code | stable | keys >= 1% |
|---|---|---|---|---|---|---|---|
| P16 | I2R0W2F2 | 40 | 0.690 | 0.964 | 1.000 | 0.868 | 11 |
| P16 | I2R1W2F2 | 40 | 0.635 | 0.959 | 1.000 | 0.889 | 6 |
| P16 | I2R2W2F2 | 40 | 0.642 | 0.955 | 0.999 | 0.829 | 5 |
| S16 | I2R0W2F2 | 40 | 0.729 | 0.957 | 0.998 | 0.830 | 7 |
| S16 | I2R1W2F2 | 40 | 0.632 | 0.969 | 0.999 | 0.916 | 5 |
| S16 | I2R2W2F2 | 40 | 0.625 | 0.965 | 1.000 | 0.903 | 3 |
| orig | I2R0W2F2 | 80 | 0.720 | 0.992 | 0.999 | 0.999 | 9 |
| orig | I2R2W2F2 | 80 | 0.696 | 0.991 | 0.997 | 0.999 | 12 |
| sr4 | I0R1W2F2 | 40 | 0.891 | 0.971 | 1.000 | 0.961 | 6 |
| sr4 | I2R0W2F2 | 40 | 0.914 | 0.955 | 1.000 | 0.910 | 8 |
| sr4 | I2R1W2F2 | 40 | 0.901 | 0.972 | 1.000 | 0.937 | 7 |
| sr4 | I2R2W2F2 | 40 | 0.903 | 0.974 | 1.000 | 0.941 | 7 |
| all | | 560 | 0.781 | 0.969 | 1.000 | 0.926 | |

- coverage: share of products in replayed pairs; exact: share of in-world products whose (kind,
  strand code) the replay also makes (copies with 1-2 substitutions count as exact copies); code:
  the strand code alone; stable: share of replayed products whose pair gives the same key on all
  5 seeds; keys >= 1%: keys with at least 1% of the pooled covered products.
- Role failures: none.
- The exact mismatches are mostly in-world products that are neither input nor a 1-2 substitution
  copy, where the replay makes an exact copy: mutated copies (mutation is off in the replay).
- Gate against smol-react: 2,157 of 2,160 reactions equal (12 worlds, one per founder and
  condition, 60 pairs, 3 seeds). The 3 differences are one mixed pair (two different species)
  whose outcome depends on the draws; smol-react seeds once per file and reacts a with a before a
  with b, so its draws for that reaction differ. Self-pairs and draw-free pairs match exactly.
- The 2-symbols-per-pass (unrolled) copy loop holds about 20-35% of products in every I2R1W2F2
  and I2R2W2F2 condition.

## Open points before the full run

- Coverage with 1000 pairs is only 63-73% for P16, S16 and orig (long tails of rare pairs). Raise
  the cap, or replay a product-weighted sample of the tail.
- Toggle variants split otherwise identical keys (e.g. `togF` vs `tog-`). Whether that is a
  different mechanism needs the knockout test (does removing the `^` change the product?).
- Stability 83-92% for P16 and S16: those keys depend on the random draws; report "sometimes" keys
  separately or key on the distribution over seeds.

## Changes of 28 Dec 2026 (for the open points; full run not started)

- **Uncapped.** `mechprobe.py --cap 0 --cover 1` replays every productive pair. Measured on aida: a
  world has 400-650k distinct pairs over 0-2M (the cap-1000 set is under 1% of them; the tail holds
  15-25% of products), and the tail replays at 0.1-0.5 ms per pair (5 seeds, with knockout), so a
  few minutes per world.
- **Knockout.** `smol-mech --knockout` adds a column `ko`: for each pointer a `^` moved, the same
  seed is replayed with those `^` suppressed (the pointer keeps its side, I advances), giving `X=same`
  (products and end unchanged) or `X=diff`. `mechprobe.py --knockout` then keeps only the `diff`
  pointers in the key's toggle part. A suppressed `^` can change later random draws (a `$` search
  now on the other strand), so `diff` is "changes the outcome", which includes changing the draws.
- **Seed distribution.** pairs.tsv has a new last column `keydist` (every key the seeds gave, with
  counts); `validate.py` also lists top keys seed-weighted (a pair's products split over its keys).
- Checks (aida, `~/smol-mech-ko`, one world per founder and condition, 300 pairs x 5 seeds):
  default output byte-identical to the v1 binary on all 12; with `--knockout` the first 15 columns are
  unchanged. Knockout tallies: sr4 `F` toggles almost all `same` (I0R1W2F2: 1215 same, 285 diff);
  orig I2R2W2F2 `R` toggles all `diff`; P16 mixed.

## Changes of 29 Dec 2026 (v2 settings; full run not started)

- **Deterministic replays.** `smol-mech --det` adds two replays per pair, `best` (every `$` goes to its
  best match) and `exact` (a `$` succeeds only if certain); `?` takes its likelier branch in both, so
  they differ only through `$`. Each seed row gets `det` (same products and end as each of the two?)
  and `soft` (uncertain `$` and `?` draws, and how many succeeded).
- **Smaller output, less memory.** `mechprobe.py` reads smol-mech's rows as they come; `--split`
  writes counts per window and mechanisms per pair to two gzipped files. `validate.py` reads both forms.
- **Launcher** `run_full.py OUT_DIR` (replaces run_full.sh): 100k windows, uncapped, knockout, det;
  8 at a time within a memory budget (the largest world needs about 26 GB); resumes if stopped.
- Checks (aida, `~/smol-mech-det`): on 15 pair sets (top pairs of 12 worlds, tail samples of 3), output
  without `--det` is byte-identical to the 28 Dec build; pairs with no uncertain draw give the same result in all 7
  replays. On P16 I2R2W2F2 WORLD1 RND01, the old-format output is identical to 28 Dec's, and the
  100k-window counts sum to its 500k counts with every pair column equal.

## v2 results: 560 confirmatory worlds (29 Dec 2026)

All 560 finished, every logged product covered (`~/mechpilot/v2` on aida, 5.1 GB). `validate.py` as in step 2; `soft.py` for the
rest. Shares of products, pooled over a founder and condition's worlds. how: same first four key parts on all 5 seeds; soft `$`:
the pair has an uncertain `$` search; best / exact: seeds whose products and end equal the deterministic replay's (every `$` takes
its best match / only certain `$` matches succeed).

| founder | condition | product + code | code | whole key stable | how stable | soft `$` | best | exact |
|---|---|---|---|---|---|---|---|---|
| orig | I2R0W2F2 | 0.990 | 0.998 | 0.999 | 0.999 | 0.052 | 0.999 | 0.976 |
| orig | I2R2W2F2 | 0.990 | 0.997 | 0.999 | 1.000 | 0.095 | 1.000 | 0.979 |
| P16 | I2R0W2F2 | 0.962 | 0.998 | 0.869 | 0.999 | 0.565 | 0.971 | 0.575 |
| P16 | I2R1W2F2 | 0.949 | 0.997 | 0.837 | 0.974 | 0.987 | 0.948 | 0.014 |
| P16 | I2R2W2F2 | 0.947 | 0.997 | 0.788 | 0.985 | 0.962 | 0.939 | 0.043 |
| S16 | I2R0W2F2 | 0.954 | 0.997 | 0.828 | 1.000 | 0.411 | 0.962 | 0.898 |
| S16 | I2R1W2F2 | 0.961 | 0.998 | 0.868 | 0.974 | 0.990 | 0.961 | 0.011 |
| S16 | I2R2W2F2 | 0.956 | 0.998 | 0.850 | 0.981 | 0.988 | 0.953 | 0.014 |
| sr4 | I0R1W2F2 | 0.969 | 0.999 | 0.958 | 1.000 | 0.099 | 0.990 | 0.984 |
| sr4 | I2R0W2F2 | 0.954 | 0.999 | 0.906 | 0.997 | 0.058 | 0.978 | 0.976 |
| sr4 | I2R1W2F2 | 0.967 | 1.000 | 0.926 | 0.999 | 0.054 | 0.973 | 0.972 |
| sr4 | I2R2W2F2 | 0.969 | 1.000 | 0.927 | 0.999 | 0.056 | 0.967 | 0.967 |

- How a reaction runs is stable over seeds for 97.4-100% of products; what varies is symbols per pass (a binned ratio). Path,
  copy modes and toggles are stable for >= 99.9%.
- P16 and S16 with R on side 1 or free: 1-4% of seeds give the same result when only certain `$` matches succeed, against
  94-96% when every `$` takes its best match. With R on side 0, S16 0.90 and P16 0.58, and P16's worlds differ widely (0.34-0.99).
  orig and sr4: 97-98%. This says the outcome needs an imperfect match to succeed, not that softness is an advantage.
- `keytable.py` makes the mechanism table for review.
- `keytable_1pct.tsv`: its rows with at least one world at >= 1% (the whole table: `~/mechpilot/v2val/keytable.tsv` on aida).
- **Knockout limit:** in a pair of identical molecules, suppressing a `^` on R can leave the products unchanged only because both
  strands read the same. P16's own self-reaction under I2R2W2F2 is an example (reads side 0 through a `^B`; knockout `same`). So
  one mechanism can appear both with and without `togR`. The copy modes still show which strand was read.
- Number of mechanisms (all / >= 1% in some world / >= 1% in 3 or more worlds of one founder and condition): as is 5,489 / 96 / 31;
  repeated code-path switches collapsed 833 / 72 / 28; toggles dropped as well 144 / 46 / 23. Not decided: for David.

## New mechanisms over time (30 Dec 2026)

David's decisions: path cut to no / one / two or more switches and toggles dropped; symbols per pass kept as 1 / 2 / 3+; copy,
fragment and longer are outcomes. That is the 144 / 46 above. (Worlds with >= 1% counted after merging gives 25 mechanisms in 3 or
more worlds of a group; the 23 above took the largest unmerged row.) `newmech.py` counts, per world and 500k window, when a
mechanism is first detected (any product from a pair that gives it; every pair is replayed), abundant (>= 1% of products) and
established (>= 1% in two windows in a row). New = first in a window after 0-500k. Outputs: `~/mechpilot/newmech` (events.tsv,
log), `newmech_groups.tsv`, `newmech_sensitivity.tsv` here. 367 worlds alive at 2M:

| | 0.5-1M | 1-1.5M | 1.5-2M | all |
|---|---:|---:|---:|---:|
| newly abundant | 168 | 128 | 94 | 390 |
| newly established | 122 | 112 | cannot be seen | 234 |

- The fall is not chance across worlds (first against last period, sign-flip test over worlds, p < 0.0001). It holds at 0.5% and 2%, with the merges
  undone, with symbols per pass dropped and with outcomes added.
- 364 of the 390 were already detected in 0-500k, and 241 differ only in symbols per pass from a mechanism abundant earlier in the
  same world. One mechanism, `Ia|aa|pp2` (side 1 copies itself, two symbols per pass), is 126 of the 390 and 107 of the 234.
  Without symbols per pass: 141 newly abundant (67 / 42 / 32), 81 newly established.
- 26 of the 390 (17 worlds) were not detected in 0-500k; 24 are in orig I2R2W2F2, 22 of them `Iapa|pa+aa`: code runs on both strands in
  turn and side 1 is written from both. It becomes abundant in 24 of that condition's 35 survivors, never in 0-500k, established in 22, up
  to 80% of a window, and abundant in no other condition's survivors.
- Newly abundant per 500k steps is highest in orig (0.77-0.84) and 0.18-0.50 elsewhere. S16 I2R0W2F2 has 4 survivors only.

Checks: worlds seen and worlds >= 1% equal `keytable.py`'s for all 7,346 rows; `test_newmech.py`. Limits: 5 seeds per pair (3 newly
abundant and 1 newly established would move within that error); newly abundant in the last window cannot be judged for
establishment; the set of merged mechanisms is small, so a fall is partly expected as a world uses them up; no comparison with
neutral drift.

### How `Iapa|pa+aa` arises in orig I2R2W2F2 (30 Dec 2026)

`lineage.py` traces the main carrier back to the founder by the reaction each species was first made in; `lineage_check.py` compares the
first molecule with the mechanism (new) and its template (old). All 24 worlds: `lineage_orig_I2R2.tsv`; three read step by step
(WORLD1 RND22, WORLD3 RND08, WORLD3 RND24).

1. The founder has one copy loop: `^B` moves R to side 0, which is copied. In the three worlds a mutation breaks that `^B`.
2. A broken, shortened molecule meets an intact one and copies onto its strand (or its own); the uncut join has two loops, one
   before the `^B` and one after. It then loses its front (52-56 to 30-33 symbols). It copies side 1, then side 0, and releases one copy.
   Every world's old molecule has this form (RND21's already has a third loop).
3. In 21 of 24 worlds a piece holding only the first loop, its `^B` turned into `^A`, is joined in front of a complete old molecule in one
   reaction. In RND28 and RND40 the `^A` is a small insertion; RND21's join came earlier in its lineage.

**What `^A` does** (traces, RND22): it moves I to side 0, which runs side 0's first loop to its own `^`. If that is `^A`, I returns to
side 1, which copies side 0 and releases the copy. If it is `^B`, side 0's code stays in charge, copies side 0 onto the end of side 1,
and its `%` cuts at the wrong place: nothing is released. So a new molecule finishes copying only a partner that has the `^A` too.

- Replay, 20 seeds, all 24 worlds: side 1 old, side 0 new gives a copy of new every time. Side 1 new, side 0 old gives no product in 23
  (in RND21 the roles never fall that way). Each copies its own kind.
- Logged in the worlds, 100k steps after new was made: old + new pairs released new and never old, and new + old pairs released nothing.
- It wins although it is longer and slower (RND22: 36 against 26 symbols, 282 against 197 steps per copy).

Limits: only the first new molecule and its template were compared, not the rest of the population; a species' parents are those of its
first birth; the takeover itself was not re-run with the `^A` removed.

### Takeover test (30 Dec 2026; written before the runs)

Does the handshake cause the takeover? Three worlds are restarted from the last checkpoint before their new molecule appeared (WORLD1
RND22 at 500k, WORLD3 RND08 at 500k, WORLD3 RND24 at 1.1M) with 20 molecules added in random empty cells, 20 replicates each, 200k steps,
all settings as in the original (mutation on). Groups, with the same cells and the same random state in replicate k:

- `none`: nothing added;
- `new`: the world's first molecule with the mechanism;
- `LA`: the same with `^A` written `LA`: same length and loops, copies itself, no handshake.

`^B` for `^A` was planned but that molecule can't copy itself, so losing would say nothing. By replay (10 seeds, all three worlds) `LA`, like
the old type, copies the old type and the short fragments that are common in these worlds; `new` copies neither, only its own kind. So
the test covers the handshake as a whole and can't say which refusal matters.

Measure: share of products in the last 50k steps that descend from the added molecule (a new species descends from the parent
nearer in edit distance) and are at least 80% of its length. Takeover = at least 10%. Prediction: `new` takes over in most
replicates, `LA` in few.

**Results** (`takeover_report.py`, `takeover_results.tsv`; all 180 runs finished; an unedited checkpoint repeats the original run exactly
over 10k steps):

| | takeovers (>= 10% at the end) | ever >= 30% (10k-step window) | >= 0.1% of products at 20-30k | mechanism >= 10% at the end, any origin |
|---|---:|---:|---:|---:|
| none | 0 of 60 | 0 | - | 24 |
| new | 7 of 60 (4, 2, 1 by world) | 9 | 9 | 26 |
| LA | 0 of 60 | 0 | 7 | 20 |

- The prediction for `new` ("most replicates") was wrong: 7 of 60. `LA` as predicted: none. new against LA: p = 0.013 (Fisher, two-sided).
- Most added molecules were lost early in both groups (51 and 53 of 60 below 0.1% of products by 20-30k steps). Of those that got past
  that, all 9 `new` went on to 46-73% of products and none of the 7 `LA` did (best 29%, then nearly or wholly lost). This split was made
  after seeing the data.
- Two of the 9 had fallen below 10% by the end, so a rise is not always lasting.
- With nothing added, the mechanism still reached 10% in 24 of 60 (10, 1, 13 by world), from other origins: it arises readily from these
  states. So adding `new` hardly changed how often the mechanism is there at the end.

Not settled: whether refusing the old type or refusing the fragments matters; and why most are lost early (20 molecules spread at
random seldom meet their own kind; not tested).

### Takeover test 2: a clump, with and without parasites (30 Dec 2026; written before the runs)

Same three worlds, checkpoints, settings, length and measure; 20 replicates of 4 groups (240 runs). The 20 molecules are added together: a
random 6 x 6 box is cleared and they go into it. Groups: `new` and `LA`, each with the population as it was, or (`-clean`) after removing every
molecule whose species can't copy itself (none of 5 replays against itself gives a copy). Replicate k has the same box, cells and
random state in `new` and `LA`. Removed types can form again, so the share of such molecules is followed at 10k, 50k and 200k steps.

Predictions: (1) more of the added molecules survive the first 20-30k steps than when scattered (16 of 120), if early loss comes from
not meeting their own kind; (2) `new` takes over more often than `LA`; (3) if refusing parasites is what matters, `new`'s advantage over
`LA` is smaller in `-clean`; if refusing the old type is, it is not smaller.

**Results of test 2** (`takeover2_results.tsv`; 240 runs, all finished; molecules that can't copy themselves were 59%, 51% and 50% of the three
starting populations):

| of 60 | takeovers (by world) | >= 0.1% of products at 20-30k | ever >= 30% | can't copy themselves, 10k / 50k / 200k |
|---|---:|---:|---:|---:|
| new | 51 (15, 18, 18) | 56 | 56 | 41 / 38 / 41% |
| LA | 3 (0, 0, 3) | 27 | 6 | 42 / 50 / 46% |
| new-clean | 33 (9, 11, 13) | 40 | 39 | 14 / 47 / 44% |
| LA-clean | 0 | 38 | 1 | 14 / 54 / 48% |

- (1) holds: a clump survives the first 20-30k steps far more often (new 56 of 60 against 9 scattered, LA 27 against 7).
- (2) holds: new against LA 51 to 3 (p < 1e-19), and 33 to 0 with the parasites removed (p < 1e-12; Fisher).
- (3) the advantage shrinks, 48 to 33 takeovers more than LA (p = 0.004, permutation within replicate pairs), as expected if refusing
  parasites is part of it. It does not vanish, but the parasites were back to about half by 50k steps, so this can't tell what is left of
  it without them. Removing half the molecules also frees space for the old type, which could itself make invasion harder.

So the handshake is enough to take over once the first few molecules are together. In the worlds it starts from one molecule, whose
neighbours' copies of it land nearby, which is closer to the clump than to the scattered start.

## Against drift (31 Dec 2026)

Plan, choices and results: `docs/mechanism_drift_null.md`; report: `drift_pilot_report.txt`. By the self-reaction measure, 12 worlds of the I2R1 and I2R2
groups had 11 newly abundant mechanisms, against 21.6 expected if all copiers that work were equal (p 0.02) and 33.6 under pure drift. So the number of new
mechanisms is not by itself evidence of innovation. The `^A` handshake does stand out from drift. No run over all worlds (David's decision). Scripts:
`selfmech.py`, `selfmech_check.py`, `selfmech_diag.py`, `driftnull.py`, `driftlabels.py`, `driftreport.py`.

## Why only orig I2R2W2F2 has the handshake (31 Dec 2026)

David's guess: orig is the only founder that can't replicate itself. Literally it can (200 of 200 self-reactions give a copy; the others 194-199), but
as "can't become a molecule that copies *itself* (side 1) rather than its partner (side 0)" it holds. `founder_break.py`, I2R2W2F2 settings, 5 or 20 seeds:

- sr4 and S16 copy side 1 from the start. P16 and orig copy side 0, because `^B` moves R there.
- Breaking `^B` (changed or deleted): P16 becomes a self-copier (19-20 of 20). Orig copies itself and never stops (about 1,940 symbols, nothing released).
- Reason: orig's loop has only the bare test `?>`. The copy is written on the end of the strand being read, so R never comes to an end. P16's loop has
  labelled tests (`?UBO>`). Orig with P16's loop and `^B` broken does stop and release (not yet a perfect copy: 63 of 79 symbols).
- All single-symbol changes: a self-copier (at least 3 of 5) from orig 0 of 4,184, from P16 33 of 5,418.
- In the worlds (products, survivors): P16 copies side 1 for 95% in 0-500k and 100% after; orig I2R2 is at 14% in 1.5-2M, 79% being read from both
  strands. Molecules that both read and write side 1 only never reach half of a window in any of its 35 survivors.
- In I2R0W2F2 all founders copy side 0 too, but R can't leave it, and the handshake reads both strands.

So orig I2R2 is the only group that keeps copying partners, and so copies whatever it meets, while having the pointers to make a handshake. Found after
the fact; it does not show that self-copying would have prevented the handshake.

**Not run:** adding the handshake to sr4 and P16 worlds. Replays showed it would not test this: in the pairs tried, new and `LA` both release nothing with the
commonest residents (one P16 resident copies itself off either), so they would win or lose for reasons other than the handshake.

### Takeover test 3: does copying yourself win in the orig worlds? (31 Dec 2026; written before the runs)

Test 2's three orig I2R2W2F2 worlds, before their handshake, with the same boxes, cells and random states, 200k steps, 20 replicates; the clump is
20 molecules of the P16 founder with `^B` changed to `LB` (`copies-itself`) or unchanged (`copies-partner`). One symbol apart, 83 symbols each; both
copy their own kind in 289 steps. Replayed with the 60 commonest residents as side 0 (90-100% of free molecules), `copies-itself` releases a copy of itself from
34-45% and `copies-partner` copies the partner in 0-4%. Residents never copy either.

Measure as before: descendants of at least 80% of its length make at least 10% of the products in the last 50k steps. As P16's molecules shorten in their own
worlds, also descendants of 20 symbols or more. Prediction, if self-copying is the escape orig can't reach: `copies-itself` takes over far more often than
`copies-partner`. Both losing would say only that a molecule this long can't invade. As residents copy neither, this does not test protection from parasites.

**Results of test 3** (`takeover3_results.tsv`; `takeover3_follow.py`, `takeover3_follow.tsv`; all 120 runs finished):

| of 60 | takeovers (by world) | median final share by world | at the end, most of the added line copies |
|---|---:|---:|---|
| copies-itself | 56 (20, 18, 18) | 0.76, 0.82, 0.40 | itself in 53 of 56 (3 mostly not classified) |
| copies-partner | 47 (20, 12, 15) | 0.72, 0.67, 0.29 | itself in 41 of 47, partner in 1 (5 mostly not classified) |

- The prediction ("far more often") does not hold as written: 56 against 47 (Fisher p 0.03; the same start in both: 9 pairs differ, all for
  `copies-itself`, sign test p 0.004).
- The reason is that `copies-partner` did not stay one. Its partner-copying descendants rose to 8% of products on average at 40-50k steps, then
  self-copying descendants replaced them (28% against 0.2% at 190-200k); these lead from between 20k and 100k steps on in all 47 runs. This was looked at after the result.
- So orig's own worlds favour self-copying once a molecule that can reach it is there. It fits the account above: orig lacks the way, not the advantage.
- Not settled: partner-copying P16 also spread at first, so P16 has some other advantage over the residents (which never copy it); whether self-copiers
  win by escaping parasites; whether the handshake would hold against self-copiers (51 of 60 for `new` in test 2, but against the old type, and it is
  under half as long).

### Takeover test 4: does copying yourself win against the handshake? (31 Dec 2026; written before the runs)

Test 3 again, same two molecules, boxes and random states, 200k steps, 20 replicates, but started once the handshake is established: the first checkpoint at which
it makes up at least 70% of the free molecules that can copy themselves (WORLD1 RND22 600k, 76%; WORLD3 RND08 600k, 70%; WORLD3 RND24 1.2M, 87%). In replay with
the 60 commonest residents `copies-itself` releases a copy of itself from 43, 42 and 23% (34, 41, 45% in test 3), `copies-partner` copies none.

Confound: two worlds hold more molecules than in test 3 (6,147 to 10,557; 7,404 to 6,479; 1,668 to 10,002 of 12,500 cells), which could make invasion harder by itself. So a
fourth set: WORLD1 RND22 at 1.0M (4,254 molecules, handshake 100%, copies itself from 24%).

Reading: if the handshake is as good an answer as self-copying, `copies-itself` takes over far less often than in test 3 (56 of 60), and also in the sparse
fourth set; if it is second best, about as often. The handshake's own share at the end is reported too.

**Results of test 4** (`takeover4_results.tsv`, `takeover4_follow.tsv`; fourth set `takeover4b_*`; all 160 runs finished):

| takeovers of 20 | molecules at start, test 3 / 4 | `copies-itself`, test 3 | test 4 | `copies-partner`, test 3 | test 4 |
|---|---:|---:|---:|---:|---:|
| WORLD1 RND22, 600k | 6,147 / 10,557 | 20 | 14 | 20 | 11 |
| WORLD3 RND08, 600k | 7,404 / 6,479 | 18 | 18 | 12 | 18 |
| WORLD3 RND24, 1.2M | 1,668 / 10,002 | 18 | 12 | 15 | 9 |
| all three | | 56 | 44 | 47 | 38 |
| WORLD1 RND22, 1.0M | 6,147 / 4,254 | (20) | 20 | (20) | 20 |

- The handshake does not keep self-copiers out: 44 of 60, and 20 of 20 where it was at 100% but the world sparse. Fewer than in test 3 (56, Fisher p 0.006), but the whole
  fall is in the two worlds that had become crowded (38 to 26 of 40); where the number of molecules had hardly changed it is 18 and 18. So the fall looks like
  crowding, not the handshake. The test was not built to separate the two within a world.
- In every takeover by either molecule in the main sets most of the added line copies itself at the end (44 of 44, 38 of 38; fourth set 19 of 20 in both).
- The handshake is pushed back, not always out: with a takeover by `copies-itself` its median share of products at the end is 4% (WORLD1 RND22), 10% (WORLD3 RND08), 24% (WORLD3 RND24) and 2%
  (fourth set), and in the first three the added line was still growing (140-150k to 190-200k). Whether both can last is not known after 200k steps.
- So by this measure the handshake is second best to self-copying: good against orig's own old type, not against a self-copier. The self-copier is P16's, so some of its advantage may be P16's
  other parts (`copies-partner` also spreads before it changes).
