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

## Stage 1 plan (fixed 6 Dec 2026, after D2, before any Stage 1 run)

This replaces the outline in spec section 6 (VES vs MIX at `m_ctl`). David's decision, made after
seeing D2.

**Why the change.** D2 shows that compartments survive only with near-perfect inheritance. With a
median of 245 steps between divisions (V5), N = 100 gives about 2.5 migration events per vesicle
generation, so the share of a vesicle's units swapped out per generation is about 0.025% at
m = 0.0001, 0.07% at 0.0003 and 0.25% at 0.001, and the lethal step (0.003) is under 1%. Every
survivable MIX arm therefore leaves inheritance more than 99% intact, so a VES-vs-MIX comparison
is a weak test of "inheritance matters", and at `m_ctl` = 0.001 the arm also sits next to the
extinction threshold. The primary question becomes whether a helper arises in compartments at
all; the comparison across m is secondary.

### Arms and runs

| Arm | Setting |
|---|---|
| M0 | `V_MIGRATE 100`, `V_MIGRATE_FRAC 0` (no mixing; identical to no migration, gate m1) |
| M03 | `V_MIGRATE 100`, `V_MIGRATE_FRAC 0.0003` |
| M10 | `V_MIGRATE 100`, `V_MIGRATE_FRAC 0.001` (`m_ctl`) |

All arms: `VESICLES 1`, 20 x 20, `V_CAP 40`, `V_DECAY 0.0005`, seed vesicles as Stage 0, classic
chemistry, Part B seeds k = 0..29 (RANDSEED 18018 + 1001 k), the same seeds in every arm.
30 worlds per arm to 2M; then the first 10 alive at 2M per arm (lowest k) continued to 10M.
Checkpoints and `vesmembers.tsv.gz` every 100k (`V_MEMBERS_EVERY 100000`), all other logs as in
D2. Before launching, estimate disk use per world from D2 and report it; aida's root has ~290 GB
free.

### Census (every 100k, from `vesmembers.tsv.gz`, copies.tsv and species.tsv)

- World classes and parasite measures exactly as in D1/D2 (`classify.py` rules): fraction of
  occupied vesicles holding a parasite, parasite share of molecules.
- **F8 candidates** (species level): a species that (1) cannot copy itself (`can_self_copy`, as in
  Part B), (2) was copied at least 20 times in the window and copied nothing itself, (3) has
  >= 20 molecules, (4) occurs in >= 25% of occupied vesicles, in vesicles that also hold a copier,
  for >= 3 consecutive 100k windows. Parasites also meet (1)-(4); the knockout separates them.
  Report the same at family level (`families.py` clusters) as a secondary view.

### Knockout (decides helper vs parasite)

For each candidate, from a checkpoint inside its qualifying windows (the middle one): (a) remove
every molecule of the candidate species; (b) control: remove the same number of molecules chosen
at random **from the same vesicles** (so location and dilution are matched). 3 reseeds of each,
run 5,000 steps (about 20 division cycles). Readout: divisions by the vesicles that held the
candidate at the knockout and by their daughters (tracked by slot and lineage; Claude Code to
choose the tracking, document it and test it on one D2 world before Stage 1 results are read),
and the number of those lineages still alive at 5,000 steps.
- **Helper:** (a) gives fewer divisions than (b) in >= 2 of 3 reseeds, and the pooled ratio
  (a)/(b) is <= 0.9.
- **Parasite:** (a) gives more divisions than (b) in >= 2 of 3 reseeds, pooled ratio >= 1.1.
- Otherwise neutral.

### Questions and decision rules

- **Primary (existence):** a confirmed helper (F8) in >= 2 M0 worlds counts as "compartments
  produce a helper class". A helper in exactly one world is reported as a single case. None in
  any M0 world, at 2M or 10M: B2a's answer is negative for F8.
- **Secondary (inheritance):** the fraction of worlds with >= 1 confirmed helper at 2M across M0,
  M03, M10, tested for a decreasing trend (Cochran-Armitage, one-sided, p < 0.05). Pre-stated
  caveat: no arm weakens inheritance by more than ~0.25% per generation, so a null here is weak
  evidence that inheritance doesn't matter.
- **Reported:** survival per arm at 2M and 10M (does M10, near the threshold, lose worlds over
  long runs?), the parasite measures over time, median length, QNN, whether self-scan arises (as
  Part A), and run speed at full occupancy.

### Order

1. Census and knockout tools, tested on D2 worlds (the m = 0 and m = 0.001 arms at 500k).
2. All three arms to 2M (both cards). Report survival, census and candidates; run the knockouts.
3. Continuations to 10M, census and knockouts again. Stop and report at each step.

## Stage 1 tools (Order step 1, 6 Dec 2026)

Built in a separate checkout (`~/smol-b2ko`); Stage 1's runs use the gated build (`~/smol-b2mix`),
unchanged. Gates (`ko_gates.sh`, `ko_results.txt`): all pass. With the new switch off the new build
is byte-identical to the gated one (5 D2-like worlds, 100k) and the CPU `smol` to main;
`V_DIVLOG 1` changes no other output; its log equals the V_DEBUG death and division records,
in order (3 worlds); an empty knockout leaves a checkpoint unchanged and resumes identically;
a species knockout removes exactly that species' molecules, frees their partners and changes
nothing else; the lineage replay passes hand-made cases.

- **`V_DIVLOG 1`** (smol-gpu): `divlog.tsv.gz`, every vesicle death and division (step, colour
  phase, vesicle, daughter B's vesicle, whether B replaced an occupied one), in the order they
  happen.
- **`smol-gpu knockout CKPT OUTDIR CELLS`**: removes the listed molecules with
  `World::knock_out` (a removed molecule's partner is freed, its reaction ended, as one member
  of a pair decaying under DECAY_INDEPENDENT; the partner is not removed, so knocking out a
  species does not also remove the copiers bound to it), and writes the checkpoint.
- **`smol-selfcopy`**: criterion (1), `World::can_self_copy` (the PARASITEFREE probe) on sequences.
- **`census.py`**: the census as specified above, per 100k window.
- **`knockout.py`**: (a) and (b) as specified (the control's random choice seeded from world,
  species and step), 3 reseeds (1, 2, 3; the same seed for (a) and (b)), 5,000 steps, `V_DIVLOG 1`.
  **Lineage tracking:** every vesicle slot carries a flag "in a tracked lineage", set at the
  knockout for the vesicles that held the candidate (the same set for (a) and (b)); the division
  log is replayed in order: a death clears the slot's flag, a division of a flagged vesicle counts,
  and daughter B's slot takes the dividing vesicle's flag (so a tracked lineage spreads to its
  daughters, and a daughter of an untracked vesicle replacing a tracked one ends that lineage;
  daughter A stays in its slot). Readout: divisions by flagged vesicles over the 5,000 steps, and
  flagged slots occupied at the end.

**Tested on D2 worlds (500k):** census on all 30 worlds of m = 0 and m = 0.001: no candidates in
either. Knockout controls on D2 checkpoints, verdicts as expected: the commonest copier of
m0/w0 (2975 molecules, 179 vesicles): divisions (a)/(b) 0.44, "fewer" in 3 of 3 (removing a
copier lowers division; criterion (1) keeps copiers out of the knockouts); a parasite of m0/w0
(50 molecules, 7 vesicles): ratio 6.8, parasite; a species meeting (1)-(4) in m0.001/w11 (`$OY`,
2982 molecules in 26% of vesicles, copied 298,675 times in the window): ratio 2.6, parasite.

**Two issues for David (found while testing; nothing changed):**
1. **Criterion (4) excludes nearly everything without mixing.** In D2's m = 0 worlds, of the
   2,283 window-species that meet (2) and (3) (non-copiers copied >= 20 times, >= 20 molecules),
   none meets (4): the most widespread reaches 6% of occupied vesicles (median of the per-window
   best 2%). Without mixing a non-copier spreads only with its vesicle lineages. Copiers do
   spread (the commonest occupies about 42% of vesicles at 500k), and with mixing (m = 0.001)
   non-copiers reach up to 42% (19 window-species meet (4)). So as written, (4) all but rules
   out F8 in M0, the arm of the primary question. The census is computed after the runs, so a
   change here needs no rerun.
2. **The control (b) cannot always match (a) in the same vesicles.** For an abundant species the
   vesicles that hold it have too few other molecules: the copier control above removed 1011
   against 2975 (shortfall 1964), `$OY` 560 against 2982. `knockout.py` reports the shortfall.
   It will matter for any candidate that makes up most of its vesicles.

## Changes to the census and the knockout (decided 6 Dec 2026, before any Stage 1 census or knockout)

David's decision, made after the tool tests on D2 worlds (the two issues above) and before any
Stage 1 output was examined: the three arms had reached 2M but no census, candidate list or
knockout had been computed from them. Neither change needs a rerun. These rules replace
criterion (4) and the knockout section above.

### (4') neutral-null prevalence, per arm (replaces (4))

Criterion (4) asked for >= 25% of occupied vesicles. Without mixing a non-copier spreads only with
its vesicle lineages (D2, m = 0: the most widespread copied non-copier reached 6%), so (4) all but
excluded M0, the arm of the primary question, and set different hurdles in different arms.
(4') asks instead whether a species is more widespread than a typical copied non-copier of the
same abundance **in the same arm**, so each arm is judged against its own spatial structure.

- **Prevalence** q of species s in a window: occupied vesicles holding s and a copier (a species
  that made an exact copy in the window), divided by occupied vesicles, at the window's step.
- **Reference set (the null) for arm A:** every (world, window, species) of arm A meeting (1), (2)
  and (3), pooled over the arm's 30 worlds and all its windows (100k ... 2M at the 2M census;
  recomputed over all windows to 10M, for the continued worlds, at the 10M census). These are the
  copied non-copiers that are not self-copiers, the class a helper belongs to; the null assumes
  most of them are not helpers (parasites or passengers), so a helper must stand out from it.
- **Abundance bins:** b = floor(log2(molecules)) (b >= 4, since molecules >= 20). A bin with fewer
  than 50 reference points is merged with the next lower bin (the lowest with the next higher),
  until every bin has >= 50.
- **Threshold:** theta_A(b) = the 95th percentile of q in the reference set's bin b.
- **(4'):** q > theta_A(b) for the species' own abundance bin.
- **Candidate:** (1), (2), (3) and (4') in >= 3 consecutive windows (unchanged).
- By construction about 5% of reference points pass (4') in any window, so the number of
  candidates is not itself evidence; persistence over 3 windows and the knockout decide.
  Reported per arm: the null (n and theta per bin), candidates per world, and the pass rate.
- The family-level view (secondary) applies the same rule with the family's members pooled.

### Knockout: matched-dose partial removal (replaces (a)/(b) above)

Removing every molecule of an abundant species cannot be matched by removing as many other
molecules from the same vesicles (D2 controls: 1011 against 2975, 560 against 2982), and an
unmatched control confounds the species' effect with the amount removed.

- **Fractions** f in {0.25, 0.5, 0.75}. In every tracked vesicle v (it held the candidate at the
  knockout step) with c_v candidate molecules, k_v = round(f * c_v) (halves rounded up):
  (a) removes k_v of v's candidate molecules, (b) removes k_v of v's other molecules, each chosen
  uniformly at random (seeded from world, species, step and f). The tracked set is unchanged
  (the vesicles that held the candidate), the same for (a) and (b).
- **Validity:** a fraction is a valid comparison only if every tracked vesicle has at least k_v
  other molecules, so (a) and (b) remove exactly the same number from every vesicle. An
  unmatched fraction is invalid: it is not run, and it is reported as invalid.
- Per valid fraction: 3 reseeds (1, 2, 3, the same for (a) and (b)), 5,000 steps, readout as
  before (divisions in the tracked lineages; lineages alive at the end), and the per-fraction
  verdict by the earlier rule (helper: (a) fewer than (b) in >= 2 of 3 and pooled ratio <= 0.9;
  parasite: more in >= 2 of 3 and ratio >= 1.1; else neutral).
- **Overall verdict:** untestable if no fraction is valid; helper if at least one fraction is
  valid, a majority of the valid fractions say helper and none says parasite; parasite likewise;
  otherwise neutral. The ratio at each valid fraction is reported (dose response).

## Knockout rules, revised (decided 6 Dec 2026, after the 2M census, before any knockout ran)

David's decision after the 2M report: the census and candidate list at 2M were known (20 species
candidates; which fractions could be matched, read from the checkpoints), but **no knockout had
been run**, so no verdict was known. These rules replace "Knockout: matched-dose partial removal"
above (fractions, removal and readout as there, except as below) and apply to all 20 candidates.

### (1) Unmatchable vesicles excluded (option 2)

At fraction f, a tracked vesicle v (it holds the candidate, c_v molecules of it, o_v others) with
o_v < k_v = round(f c_v) cannot be matched. Such vesicles are **excluded at that fraction from
both the removal and the tracked set, in (a) and in (b)** (their lineages are not counted), so the
readout covers only vesicles where (a) and (b) remove exactly the same number. The fraction is
valid if at least **80%** of the candidate's vesicles are kept; otherwise invalid (not run).
Reported per fraction: vesicles kept and excluded, and the candidate's share c_v / (c_v + o_v) in
each excluded vesicle (and the median share in the kept ones). Exclusion depends only on the
checkpoint, never on an outcome. It drops the vesicles where the candidate dominates, probably
where any effect is strongest, so it biases toward "no effect"; a verdict then applies to
vesicles where the candidate is not dominant.

### (2) Replicates, consistency and dose-response

- **Replicates:** 5 reseeds (1-5, the same seed for (a) and (b)) x **2 checkpoints** per
  candidate: the middle window of its qualifying run (as before) and the next window of the same
  run (the previous one if the middle is the run's last). Each (checkpoint, fraction) is prepared
  and validated separately.
- **Per cell** (checkpoint c, valid fraction f), from the 5 seeds' divisions in the tracked
  lineages: **helper-direction** if (a) < (b) in >= 4 of 5 seeds and the pooled ratio
  sum(a)/sum(b) <= 0.9; **parasite-direction** if (a) > (b) in >= 4 of 5 and ratio >= 1.1; else
  no direction.
- **Helper (confirmed F8 if not copier-derived):** (i) every checkpoint has at least one valid
  fraction; (ii) a majority of all valid cells are helper-direction, none is parasite-direction,
  and each checkpoint has at least one helper-direction cell (the direction holds across
  checkpoints); (iii) **dose-response:** at least 2 valid fractions at some checkpoint, and for
  every checkpoint with >= 2 valid fractions the ratio at its highest valid fraction is below
  the ratio at its lowest. A candidate meeting (i) and (ii) but with no checkpoint that has two
  valid fractions is reported as "helper-direction, dose-response untestable", not confirmed.
- **Parasite:** the same with the directions and the inequality in (iii) reversed.
- **Untestable:** no valid fraction at either checkpoint. **Neutral:** anything else.

### (3) Copier-derived candidates

A candidate is **copier-derived** if, at its knockout checkpoint (the middle window), in at
least half of the vesicles holding it, a co-resident copier (a species that made an exact copy in
that window) has a sequence containing the candidate's sequence as a substring. Copier-derived
candidates are knocked out like the others and reported separately; they do not count as F8
evidence for the primary or secondary questions. Note: a very short sequence (e.g. 3 symbols)
can be a substring of a copier by chance; the report gives each candidate's length and where
it occurs in the copier (prefix, suffix, inside).

## Knockout control corrected; positive-control calibration (decided 6 Dec 2026, after the 2M knockouts)

David's decision after seeing the 2M knockouts (`s1/knockout_2M.txt`: no helper, 1 parasite, 19
neutral).

### Bias correction: control (b) removes only non-copier, non-candidate molecules

In the 2M knockouts the control (b) removed k_v molecules chosen among all of a vesicle's other
molecules, copiers included. Removing copiers itself lowers division, so (b)'s divisions were
pushed down and the ratio (a)/(b) up for any candidate: a bias toward "parasite" and against
"helper" (most cells showed ratios > 1). **Corrected control:** (b) removes k_v molecules chosen
uniformly among the vesicle's molecules that are neither the candidate nor a copier (a species
that made an exact copy in the 100k window ending at the knockout checkpoint, as in the census).
Exclusion and validity as before, with o_v now counting only those molecules (a vesicle with
fewer than k_v of them is excluded; >= 80% kept for a valid fraction). Everything else (fractions,
5 seeds x 2 checkpoints, readout, verdict rule, copier-derived tag) is unchanged. The 2M
knockouts are rerun with the corrected control and both versions are reported (`s1/knockout_2M.txt`
the original, `s1/knockout_2M_corrected.txt` the corrected); the corrected version is the one
that counts, and is used at 10M.

### Positive-control calibration: knocking out copiers

To learn what the verdict rule can detect, the same protocol is applied with copiers as the
target. For each of the 20 candidates, at each of its two checkpoints, in its vesicles: the
target is the copier molecules (every copier species together), at doses d in {0.05, 0.1, 0.2}
in place of the fractions: in vesicle v with C_v copier molecules, k_v = round(d C_v) (halves up);
(a) removes k_v copier molecules, (b) k_v molecules that are not copiers (the corrected control;
there is no candidate here, so the candidate's own molecules are eligible); exclusion, validity,
5 seeds, readout and the verdict rule exactly as for candidates (doses in place of fractions).
Removing copiers should lower division, i.e. come out "helper". Reported: per dose, the share
of (candidate, checkpoint) cells that are helper-direction, and the overall verdicts, i.e. the
smallest dose the rule detects in these vesicles. This calibrates sensitivity; it does not change
any verdict.

## Knockout protocol v4: sham-paired, filler-replaced, powered (decided 7 Dec 2026, before any 10M knockout)

David's decision after the corrected 2M knockouts, the copier calibration and the sham pilot
(`s1/sham_pilot_2M.txt`). It replaces every earlier knockout rule (sections "Knockout",
"matched-dose partial removal", "Knockout rules, revised" and "Knockout control corrected")
for the 2M and 10M analyses; the earlier 2M results stay on record as superseded. The census,
candidates, (4') and the copier-derived tag are unchanged.

**Why.** The vote rule (4 of 5 seeds, both checkpoints, dose-response) detected a 5-20% copier
knockout in only 2 of 20 calibration targets: too little power for a negative answer to mean
anything. The non-copier-matched control left many cells invalid. And removal itself is not
neutral: a vesicle divides on reaching V_CAP, so taking molecules out delays division (pilot:
removing 75% of a candidate or of non-copiers gave ratio ~0.93 against the sham over 1,000
steps), an artefact about the size of the effect to be detected.

### Design

- **Filler instead of removal.** Every removed molecule is replaced, in the same place, by a free
  molecule `AA`. `AA` cannot bind: every alignment it takes part in has length <= 2, so P = 0
  (checked with `smol-pairprob` against the seed replicator, the 2M candidates, copier
  fragments, `NN` (its perfect complement: score 2, length 2, P = 0) and itself, both orders).
  So a knockout keeps every vesicle's molecule count and its time to V_CAP; the filler still
  occupies space, is inherited at division and decays at the normal rate, like the molecule it
  replaces. A removed molecule's partner is freed as before (`World::knock_out`).
- **Control: unperturbed sister runs (sham).** The checkpoint resumed unchanged with the same
  reseed. Knockout and sham differ only by the replacement.
- **Arms per candidate and checkpoint:** sham; **f = 1.0** (every molecule of the candidate
  replaced; primary); **f = 0.5** (in each vesicle round(0.5 c_v), halves up, chosen at random;
  secondary, dose-response, reported only). No vesicle is excluded: the tracked set is every
  vesicle holding the candidate at the checkpoint.
- **Positive control (copier ladder):** in the same vesicles, d = 5%, 10%, 20% of each vesicle's
  copier molecules (round(d C_v)) replaced by filler, against the same shams; copiers as in the
  census (a species that made an exact copy in the 100k window ending at the checkpoint).
- **Replicates:** **72 per candidate = 36 reseeds x 2 checkpoints** (the middle window of the
  qualifying run and the next, as before). If the 10M census adds about 20 candidates or more
  (40 in all), **80 = 40 x 2** for every candidate, 2M and 10M alike. Runs are 2,500 steps.
- **Readout:** per replicate, x = log((D_ko + 0.5) / (D_sham + 0.5)), D the divisions in the
  tracked lineages (lineage replay as before) in the **first 1,000 steps** after the knockout.
  The window was chosen from the copier ladder alone (pilot: the 10% copier dose gives the best
  effect/SD at 1,000 steps: delta -0.127, within-target SD 0.269, against 0.148/0.473 at 2,500 and
  0.191/0.672 at 5,000); the pilot also printed candidate arms, which played no part in the
  choice. 2,500 steps is reported as a secondary readout.
- **Test:** per candidate, a two-sided one-sample t-test of the 72 (or 80) x values at f = 1.0
  against mu0; **Benjamini-Hochberg at q = 0.05 across all candidates tested (2M and 10M
  together)**. Helper: BH-significant with mean x < mu0; parasite: BH-significant with mean
  x > mu0; else neutral. Confirmed F8 = helper and not copier-derived; the primary and
  secondary questions as before.
- **mu0, the filler null (pilot, run before any candidate knockout):** on each of the 27 2M
  knockout checkpoints, 50% of the non-copier molecules of the world (round(0.5 n_v) per vesicle,
  at random) replaced by filler, against the sham, 5 reseeds; x over the 1,000-step window,
  computed (i) over every candidate's tracked vesicles at that checkpoint and (ii) over all
  occupied vesicles. If the 95% CI of the mean x over (i) contains 0, mu0 = 0; otherwise mu0 = that
  mean (the candidates are tested against the filler's own effect rather than against 1).
- **Power (from the pilot):** 80% for a 10% copier-equivalent effect at alpha = 0.05/20
  (BH with one true effect among 20) needs 72 replicates; 80 for 0.05/40.
- **Reported:** per candidate mean x, 95% CI, p, BH q, verdict, f = 0.5 mean x, the 2,500-step
  readout; per ladder dose the share of targets BH-significant (the detection rate); the
  filler null; copier-derived candidates separately.

## Protocol v4 results (7 Dec 2026, `s1/knockout_v4.txt`)

57 tests (2M and 10M candidates), 80 replicates each (40 seeds x 2 checkpoints), mu0 = 0 (filler
null: ratio 0.981, 95% CI includes 1; `s1/filler_null_2M.txt`), BH over 57. **Positive control:**
copier ladder BH-significant (helper direction) in 26/57 targets at 5%, 56/57 at 10%, 57/57 at
20%: the design detects a 10% copier-equivalent knockout as powered. **Verdicts at f = 1.0:** 3
helper, 23 parasite, 31 neutral. Helpers: M03 w21 613553 (t 900k; ratio 0.64, q 2e-14; **not
copier-derived**), M0 w9 769672 and M03 w2 1004669 (both copier-derived prefixes). Independent
candidates: 613553 helper; M0 w9 819825 parasite (ratio 1.18); M10 w16 `$O$OY`, M10 w5 357769 and
1641916 neutral. **Primary question:** no confirmed F8 in any M0 world at 2M or 10M (the M0 helper
is copier-derived): by the pre-stated rule, B2a's answer is negative for F8. **Secondary:** worlds
with a confirmed helper at 2M: M0 0/30, M03 1/30, M10 0/30 (no decreasing trend).
Notes for interpretation (not part of the rule): `HHH` (M0 w13) gives exactly the sham's divisions
in every replicate, i.e. it never reacted: inert junk, and an exact check that the filler is
neutral. 613553 is not a passive passenger: in the 200k steps around its checkpoints it was the
active partner in ~61k reactions (half with itself) with non-exact products, and the template
of 14.5k exact copies; since division is triggered by reaching V_CAP, a heavy molecule producer
speeds division by itself, and its effect fades by 2,500 steps (x -0.08). At 2,500 steps most
copier-derived fragments turn parasite-ward (removal raises division).
