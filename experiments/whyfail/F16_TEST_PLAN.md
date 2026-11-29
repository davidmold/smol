# Test of the findings-16 prediction: neighbourhood x genotype (plan, written before the runs, 29 Nov 2026)

**Scope.** This explains the barrier to *entering* the processive state (why spontaneous processive
lineages usually fail on arrival). It says nothing about whether anything lies beyond that state.

**Prediction (findings 16).** A new S21-family processive replicator establishes much more often
when it arrives among residents of its own broad family, which copy it faithfully into new
members, than among unrelated residents, which use it as a template and alter it. For an
unrelated processive replicator (E1) the same neighbourhoods should give no advantage, or the
reverse. The test is the interaction.

## Design

- **World:** seed21021 at 9.9M (`pr0xx/seed21021`; the live-species copy in
  `runs/natural/_src/s21_9.9M`), chemistry and mutation unchanged.
- **Newcomers:** W26 `Q>BO^$O%H>C$===?O>A$$T$TQ>` (S21 family) and E1
  `$>B$^>B$R$OG^B>C%TB$=E===?>ZNCOOO^H$$D$D>>` (unrelated, big-world processive), each as an
  adjacent pair at cells (x, y) and (x+1, y), replacing the residents there (no clearing), as in
  `natural.py` n=2.
- **Sites:** a pair site is two adjacent occupied cells; its neighbourhood is the 10 cells around
  the pair. A cell is "family" if its molecule carries the copy-core motif `>C$==` (the
  definition from findings 16, frozen here). Family site: >= 70% of the 10 neighbouring cells
  are family; non-family site: < 30%.
- **Sampling:** 60 family and 60 non-family sites drawn at random (fixed seed), with **minimum
  spacing**: Chebyshev distance >= 4 cells between any two cells of any two chosen pairs (across
  both groups), so no two sites share their initial neighbourhood.
- **Pairing:** each site gets W26 and E1 with the same random streams (ckpt_edit rng seed and
  resume reseed set by the site), so the two genotypes see the same site and the same chance.
- **Runs:** 120 sites x 2 genotypes = 240 runs of 200k steps, with the newcomers' lineage traced
  (TRACESEQ, as `natural.py`; TRACEMAX 100,000 lines).

## Readouts, fixed now

1. **Establishment (binary, primary):** processive share >= 10% at the last scan sample (200k
   after introduction; `transition_scan.py --every 20000 --min 2`), AND the introduced lineage
   still alive at the end by its trace (or the trace reached TRACEMAX, i.e. it spread). The
   second condition keeps a spontaneous native processive lineage (about 5% of runs) from being
   counted for the newcomer; both parts are reported.
2. **Mechanistic readout (copier compatibility):** in the first 5,000 steps, every placed
   product of a reaction in which an untagged resident is the maker and a tagged lineage member
   is the partner ("residents running their code on a newcomer"); per site, the number of such
   products and the share that are new lineage members (the trace's tag: an exact copy of the
   member, or a mutant closer to it than to the resident). This is a proportion over many copy
   events, so it has more power than the binary outcome. Sites with fewer than 5 such products
   are reported but left out of the share tests.

## Tests, fixed now

- **Interaction (primary).** D = (W26 family rate - W26 non-family rate) - (E1 family rate - E1
  non-family rate), for establishment. One-sided permutation test (10,000 permutations of the
  family / non-family labels across the 120 sites, keeping each site's W26 and E1 together);
  significant if p < 0.05.
- **W26 alone:** establishment, family vs non-family, one-sided Fisher exact, p < 0.05.
- **Mechanistic readout:** for W26, per-site member share at family vs non-family sites
  (one-sided Mann-Whitney, p < 0.05); the same interaction statistic on per-site shares (site
  means of W26 minus E1), permutation test as above. Pooled shares (all products together) are
  reported alongside, with effect sizes and bootstrap 95% CIs for every comparison.

## Readings, fixed now

- **Supported:** the interaction is significant (W26 gains at family sites, E1 does not) on
  establishment; the mechanistic readout agrees.
- **Mechanism real, effect smaller:** establishment does not reach significance but the
  mechanistic readout separates as predicted (W26 member share higher at family sites, more
  than E1's). The copier-compatibility mechanism operates; its effect on establishment is
  smaller than findings 16 suggested (about 30% vs 10%).
- **Account wrong:** W26 does no better at family sites on either readout (or E1 gains as
  much). Then copier compatibility does not explain why arrivals fail.
- Anything else is reported as inconclusive, with the effect sizes.

Scripts: `f16_test.py sites | setup | run | score`, `f16_pipeline.sh`. Results: `f16_*.txt`.
