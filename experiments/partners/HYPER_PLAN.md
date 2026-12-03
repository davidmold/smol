# Do hypercycles resist parasites better than a self-copier? (plan, 3 Dec)

Question (from Stepney's talk on the 2021 work: hypercycles were thought to protect against
parasites). Our only data: each of four evolved obligate pairs (two-member hypercycles,
copy-strand chemistry) coexists with its own parasite but holds ~30% of the grid against ~70%
(findings §13, batch 1). No copier-with-parasite control, so no comparison.

## Design (`hyper.sh`, `hyper_agg.py`; fixed before the runs)

- Copy-strand chemistry, 125x100, DECAY 0.0005, 200k steps, 10 seeds (18018 ... 27027),
  mutation 0 (primary) and 0.0002 (secondary). Current binary (smol-src), both arms.
- One 11x11 checkerboard block at the centre; host:parasite = 2:1 in every parasite condition.
- **Pairs:** s1, s2, s3, g1, each alone (`_none`) and with its own parasite from batch 1 (`_own`).
- **Copier:** the plain copier `RERERERE^BQQ$=?>%}` alone (`cop_none`) and with one of two
  parasites chosen by probe (`smol-react --strand`) to resemble the pair parasites: copied when
  the host initiates, never copying back, no trapping (the other orientation ends within
  10 steps):
  - `cop_trunc` `RERERERE^B`: copied in 43 steps against 67 for a self-copy (0.64; the pair
    parasites are copied in 0.62-0.65 of the time A takes to copy B in s2, s3, g1);
  - `cop_point` `RERERERE%BQQ$=?>%}`: full length, copied at the host's own speed (as s1's
    `FIO>`, ratio 1.0).
- 220 runs (11 conditions x 10 seeds x 2 mutation rates).

## Measure and test

Host level = mean molecules of the exact host sequences over 150k-200k, divided by the median of
the same host alone (same mutation rate); extinct runs score 0. Primary (mutation 0): each pair
with its own parasite against the copier with the matched parasite (trunc for s2, s3, g1; point
for s1), two-sided Mann-Whitney over runs.

**Reading:** "hypercycles protect" is supported only if at least 3 of the 4 pairs have a higher
host level than the matched copier condition at p < 0.05; "hypercycles are more vulnerable" by
the mirror condition; anything else is no detectable difference. Mutation 0.0002 is reported
alongside but not used for the verdict (pairs were displaced by new molecules there in batch 1).

Caveat: the parasites were matched on copy speed and pattern, not drawn from the copier's own
evolution, so this compares architectures against similar parasites, not evolved histories.
