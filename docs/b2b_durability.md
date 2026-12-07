# Spec: Part B candidate B2b, chemistry-coupled compartment durability (`V_DECAY_CHEM`)

Status: spec for implementation (7 Dec 2026). Branch `b2b` from main. Builds on B2a
(`docs/b2_vesicles.md`, its gates and Stage 1 tools in `experiments/b2/`) and on `docs/part_b.md`
(candidate B2, sub-variant B2b; class F8). Classic chemistry only. Built **in smol-gpu only**
(build policy, `CLAUDE.md`); the CPU `smol` rejects the new keys with `VESICLES 1`, as it rejects
`VESICLES 1` itself.

## 1. Question, and what B2a taught

B2a (summary.html, December findings 5-7): compartments stop parasites when communities are
inherited, survival flips to extinction with under 1% mixing per generation, and **no helper
evolved**. Everything that persisted without copying itself was a parasite or inert, and the one
short-term "helper" was a molecule producer that sped division only because a vesicle divides at a
molecule count. In B2a a non-copier had no job to do.

B2b gives one: **a vesicle's death rate depends on how tough its molecules are.** A tough
non-copier now protects the exact vesicle carrying it, while taking space a copier could use: a
trade-off between division speed and durability. This is also the fix part_b.md proposed for
Finding 11, where tough non-copiers smothered copiers on the open grid. Question: does evolution
answer the trade-off with **(a) a structural helper** (a tough non-copying species maintained in
vesicles with copiers, whose toughness raises its vesicles' lineage survival: F8), **(b) a
one-species compromise** (copiers evolving tough symbols themselves), or **(c) neither**?

## 2. The model change (everything else exactly as B2a)

- **Symbol weights:** the existing `DECAY_CHEM` table, `symbols::decay_weights(S, seed)` (weight
  S^u per symbol, u uniform in -1..1, normalised to mean 1; low weight = tough), written to
  `decay_weights.tsv`. A molecule's weight is the mean weight of the symbols of its current strand.
- **Vesicle weight** w_v = the mean of its molecules' weights, at the death roll (after the
  reactions, as in B2a), from the strands as they are then (bound pairs and nascent strands
  included as they stand).
- **Vesicle death:** probability `V_DECAY` x w_v / w_seed per step, where w_seed is the weight of
  the first `AGENT` sequence (so a vesicle of pure seed dies at exactly `V_DECAY`, B2a's setting;
  capped at 1). Same per-vesicle death stream as B2a.
- **Molecules decay at `DECAY` as now**, not weighted: toughness matters only through the vesicle,
  so this is a test of a compartment-level role. (Plain `DECAY_CHEM`, which weights molecule decay,
  stays rejected with `VESICLES 1`.)
- **Decoupled control (`V_DECAY_CHEM_DECOUPLE 1`):** each occupied vesicle's death probability uses
  the w of a **uniformly random other occupied vesicle** (drawn from its own stream; all w computed
  first, then donors read). The world's distribution of death rates is the same as under coupling,
  but a vesicle's own contents don't affect its own survival. Log the donor in `V_DEBUG`.

**Keys:** `V_DECAY_CHEM S` (0 = off, default; Stage 1 uses S = 10, as Part A's Finding 11),
`V_DECAY_CHEM_SEED k` (default 1), `V_DECAY_CHEM_DECOUPLE` (0/1). With `V_DECAY_CHEM 0` the code
must take exactly B2a's path.

**Knockout fillers get an explicit weight** (section 6): `smol-gpu knockout ... --filler SEQ
--filler-weight W|keep`: W is a fixed weight (1.0 = neutral, the table mean); `keep` gives each
filler the weight of the molecule it replaces. The filler's weight is stored with the molecule (a
per-molecule weight override, saved in checkpoints) and used for w_v; fillers still never react.

**Outputs:** `vesicles.tsv` gains mean, 10th and 90th percentile of w_v over occupied vesicles,
and the mean weight of copier and non-copier molecules is left to the census (it needs the copy
log). `vesmembers.tsv.gz` unchanged (weights follow from sequences and the table).

## 3. Gates (Stage 0, `experiments/b2b/`, as B2a's)

- **G0 default unchanged:** `V_DECAY_CHEM 0` byte-identical to main for B2a's gate configs
  (VESICLES with and without migration), base.conf and a B1 config; CPU `smol` unchanged.
- **G1 batch and card invariance, G2 resume and kill -9 recovery:** coupled and decoupled, as
  B2a's V1/V2.
- **G3 invariants and statistics** (an independent checker written from this spec, reading
  `V_DEBUG` dumps that now include every molecule's strand and any weight override, and the table
  from `decay_weights.tsv`): w_v recomputed independently matches the kernel's (log it) to 1e-9;
  death frequency against the predicted probability, binned by predicted probability (deciles),
  chi-square p > 0.01, coupled and decoupled; decoupled: donor is a different occupied vesicle,
  uniform over them (chi-square on donor rank), and own w_v does not predict death given the
  donor's w (logistic or binned test, report); fillers with `keep` and with W carry the right
  weight through divisions, migration and resume.
- **G4 survival check (no grid):** per table (seeds 1, 2, 3), coupled and decoupled, 10 worlds to
  500k at `V_DECAY 0.0005`: >= 8 of 10 alive in every arm. If an arm fails, lower `V_DECAY` to 0.0004
  for all arms of that table and repeat once; if it still fails, stop and report. Report w_seed
  per table, the w_v distribution over time, and the median division interval (V_DIVLOG).
- **G5 speed:** steps/s, batch of 30, per card.

## 4. Stage 1 (fixed in `experiments/b2b/B2B_PLAN.md` before any Stage 1 run)

- **Arms:** {COUPLED, DECOUPLED} x tables {1, 2, 3}: six arms, 30 worlds each (Part B seeds
  k = 0..29, the same in every arm), no mixing, `V_DECAY` from G4, to 2M; the first 10 alive per
  arm continued to 10M. `V_MEMBERS_EVERY 100000`, `V_DIVLOG 1`, checkpoints every 100k.
- **Census every 100k** (B2a's census.py, extended): world classes, parasite measures, w_v
  distribution, and the **mean weight of copier molecules and of non-copier molecules**.
  **Candidates:** B2a's rules (1), (3), (4') (per-arm null), with (2) widened: a non-self-copier
  that copied nothing exactly and was **made at least 20 times in the window, as an exact copy or as
  any reaction product** (a structural molecule could be a copier's by-product rather than
  copied). Copier-derived tag as in B2a.

## 5. Questions and decision rules

- **Primary (structural helper):** a confirmed structural helper (section 6) in >= 2 COUPLED
  worlds (any table) counts as "chemistry-coupled compartments produce a helper class"; one world
  is reported as a single case; none at 2M or 10M: negative. **Supporting contrast:** worlds with
  a confirmed structural helper, COUPLED vs DECOUPLED, pooled over tables (Fisher, one-sided,
  p < 0.05), reported with the per-table counts.
- **Secondary (one-species compromise):** mean copier-molecule weight at 2M, COUPLED vs DECOUPLED,
  per table (Mann-Whitney, one-sided: lower when coupled), and its time course. Toughening copiers
  without helpers = answer (b).
- **Also reported:** survival per arm at 2M and 10M, parasite measures, w_v over time, length, QNN,
  and any non-structural F8 (chemistry channel, section 6) as in B2a.

## 6. Knockout: two channels (B2a protocol v4, adapted)

As B2a's protocol v4 (fillers, sham reruns paired by seed, 80 replicates per candidate = 40 seeds
x 2 checkpoints, two-sided one-sample t on per-seed log ratios, Benjamini-Hochberg at q = 0.05
over all candidates, copier-derived tag), with these changes:

- **Readout: lineage fitness,** not divisions alone. Tracked vesicles as before (those holding the
  candidate at the knockout; daughters inherit the flag, via `V_DIVLOG`). Primary: **number of
  tracked-lineage vesicles alive at the end of the window**; divisions reported as secondary. A
  helper that works by survival would be missed by a division count.
- **Two knockouts per candidate, each at f = 1.0:**
  - **K_keep:** candidate molecules replaced by fillers carrying **their own weights**: removes
    the candidate's chemistry, keeps its toughness.
  - **K_neutral:** fillers of weight 1.0: removes chemistry and toughness.
  - **Chemistry channel:** K_keep vs sham (as B2a).
  - **Toughness channel:** K_neutral vs K_keep, paired by seed: the effect of the candidate's
    toughness alone, everything else equal.
- **Confirmed structural helper:** toughness channel BH-significant with fewer surviving lineages
  under K_neutral, candidate weight < 1 (tougher than the table mean), and not copier-derived.
  Chemistry channel reported alongside (a structural helper may be neutral or even parasite-ward
  there: that is the trade-off).
- **Window and power, from pilots run before any candidate knockout:** (1) the copier ladder
  (B2a's, lineage readout) and (2) a **toughness ladder**: in tracked vesicles of each candidate
  checkpoint, replace a random d in {10%, 25%, 50%} of non-copier, non-candidate molecules with
  `keep` vs neutral fillers (the toughness channel on random molecules). Choose the window from the
  ladders alone (best effect/SD among 1,000, 2,500, 5,000 steps; vesicle deaths are rarer than
  divisions, so a longer window than B2a's may win), and the replicate count for 80% power at the
  25% toughness dose, as in B2a. State both in B2B_PLAN.md before candidates are run.
- **Filler nulls:** neutral and `keep` fillers on random non-copiers vs sham, as B2a's mu0 pilot,
  under coupling and decoupling.

## 7. Watch-outs

- **Fast-division tyranny** (part_b.md): if bare fast copiers still win, report w_v and death
  rates; toughness can only pay where death is a real pressure.
- **Tough inert junk** (Finding 11's `RER` lid): a tough molecule copied by copiers is a parasite
  with a benefit; the two channels separate its costs from its protection.
- **Toughening without helpers** is a real answer (b), not a failure.
- **Division still at `V_CAP`** (B2a's limitation): kept so only one rule changes; any producer
  effect shows in the chemistry channel, not the toughness channel.

## 8. Deliverables

Branch `b2b`: the keys in smol-gpu (per-molecule weights, filler weight override, decoupling),
CPU rejection, `docs/switches.md`; `experiments/b2b/`: gate scripts, the checker, G4 survival,
pilots, census and knockout extensions, `B2B_PLAN.md`, results; a findings section. On aida: own
checkout (`~/smol-b2b`), leave validated builds alone, runs under `~/smol/runs/b2b/`. Stop and
report after Stage 0, after the pilots, after 2M and after 10M.
