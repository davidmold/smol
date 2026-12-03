# Do parasites and replicator "complexity" cycle together? (plan, 3 Dec)

Claim (Stepney, talk on the 2021 paper): when defences are good enough parasites go extinct,
replicators then "evolve out" their defences and get simpler, parasites re-emerge, and
complexity rises again.

## Data

The paper's own reaction tables (`biopaperdata/rdata/runN/rprops0N.RData`): for each of the 8
published runs, every 20k steps, each observed reaction type with its observation count and the
York properties (`np_Parasite`, `np_Hypercycle`, `pp_SelfReplicator`, length, steps). No new runs.

## Series (per run, every 20k steps)

- **P(t)**: parasitic share of observed reactions (their measure: sum of `nobs` with
  `np_Parasite` over all `nobs`).
- **Replicator complexity**, two versions, both from self-replicating reactions only (so short
  parasites can't lower them mechanically): **L(t)** = `nobs`-weighted mean length of the active
  string, **T(t)** = `nobs`-weighted mean steps of the reaction.
- Also reported: hypercycle share of reactions (`np_Hypercycle`), and snapshots with P < 5%
  ("parasites nearly gone").

## Test (fixed before computing)

The cycle predicts that a change in parasite share is followed by a change of the same sign in
replicator complexity. For lag k = 5 snapshots (100k steps): r = Spearman correlation between
P(t) - P(t-k) and L(t+k) - L(t) over t, per run (same for T). Null: circular shifts of the L
series within the run (999). Combined statistic: mean r over the 8 runs, against the mean of the
same shifts. Supported if the combined r > 0 at p < 0.05 for L or T and positive in >= 5 of 8
runs; contradicted if the combined r < 0 at p < 0.05; otherwise not detected. Lags k = 2 and
10 reported as a sensitivity check, not for the verdict.
