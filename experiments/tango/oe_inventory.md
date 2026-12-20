# Open-endedness measures: Rstringmol (Stepney & Hickinbotham 2024) vs the Tango pipeline

Inventory only, no new runs (17 Dec 2026). Their code: uoy-research/Rstringmol (clone on aida,
`~/Rstringmol`, head 8d059be):
- Susan Stepney's `python/figures.py` and `oee_utils.py`, which plot and tabulate the paper's figures;
- Simon Hickinbotham's R package (`Rstringmol/R/*.R`) and vignette `stringmol-analysis-II.Rmd`, which
  make the CSVs that the Python reads: `species`, `sppcounts`, `popdy`, `oeeRunNprops`, `selfself` and
  `qnn`.

Paper: "On the Open-endedness of Detecting Open-endedness", Artificial Life 30(3):390–416.
The earlier side-by-side on the 2021 archive (`experiments/published/OE_SIDE_BY_SIDE.md`) already
reimplemented and checked several of these measures. This file maps each measure onto what the Tango
pipeline computes and what Tango runs record.

## Inputs on each side

| | Theirs | Tango worlds (`~/gpuruns/tango/t2b2_<name>/`, `t2c/<founder>/`) |
|---|---|---|
| Population | full state at record points every 20k steps (`out1_STEP.conf`); `sppcounts<T>.csv` per record point (species, n, unbound, active, passive) | `popdy001.dat(.gz)`: step, species, count every 1,000 steps |
| Species | `species<ON>.csv`: id, sequence, first and last record point, total n | `species.tsv(.gz)`: id, birth step, parent1, parent2, sequence (no last-seen; derive it from popdy) |
| Observed reactions | the bound pairs at each record point (REACTION blocks of the .conf) | the bound pairs at checkpoints every 100k steps (`checkpoint_STEP.txt.gz`; `experiments/published/oe_scan.py` reads them). Also every productive reaction in `copies.tsv` (act, pas, product, attempts, placed, per 1,000-step flush) and `exec.tsv` (I, R, W strands and cut, EXECLOG 1) |
| In-vitro reaction | their `runReactionFP` (C++ in the package), mutation off, 1001-step limit | `smol-react` (T2 build `~/smol-main-6bfeaaf`), `--pointers COND`, mutation off |
| Other | `selfself<ON>.csv` (each species reacted with itself); `qnn<ON>.csv` | `lives.tsv` (per species and window: deaths, mean lifetime, placed products, placed exact copies); `log.txt` |

The main structural gap is the reaction census. Theirs counts every bound pair at a record point,
productive or not, every 20k steps. Tango has that census only every 100k steps (checkpoints);
between checkpoints it logs only reactions that released a product.

## Measures in their code

"Equivalent" means a measure that computes the same thing (possibly with a different sampling or
engine). "Related" means a measure that answers a similar question differently. "Data" means
whether the Tango run outputs contain what the measure needs.

| # | Measure (their name, figure) | What it computes | Inputs it needs | Our equivalent, where | Data in Tango outputs? |
|---|---|---|---|---|---|
| 1 | QNN evolutionary activity, per record point and cumulative (`qa2` in `qnnhelpers.R`; `figures.qnn_plot`; Figs 1–2) | Per species i and record point t: p(i,t) = share of molecules; D = (p(i,t) − p(i,t−1))² if p rose, else 0. Summed over species per record point, and cumulatively over the run. Measures selective sweeps. | per-species counts at each record point (`popdy`) | **Equivalent:** `experiments/part_b/b1_qnn.py` (checked against the paper with SAMPLE=20000; drop the first sample to match). Not run in the Tango pipeline. | **Yes**: popdy every 1k steps. Sample every 20k to match theirs; values depend on sampling, so compare only at equal sampling. |
| 2 | Population size, min/max per half-run (`figures.pop_size`; Fig 3, Table 2) | Total molecules per record point; min and max over 40k–1M and 1.02M–2M | sppcounts n per record point | **Equivalent:** sum of popdy at a step (`tools/length_traj.py` N; t2_analysis death windows use the same series). Checked exact on the 2021 archive. No min/max table in the Tango report. | **Yes** |
| 3 | Species count and new species per record point; total unique species (`figures.species_count`; Fig 4, Table 3) | Number of species present per record point; number first seen at that point; total distinct species over the run | sppcounts rows per record point; species start times | **Equivalent** in the side-by-side (popdy + species.tsv; checked exact). Not in the Tango pipeline. Related: `families.py` effective species (exp Shannon). | **Yes**: popdy (present) and species.tsv birth (new). Their "new" is first seen at a 20k record point; species.tsv births are at the step a species is made, so many never reach a sample. |
| 4 | Stacked abundance by species; top 12 species: peak, start, time of max, end, sequence (`figures.species_12abundance`, `_table`; Figs 5–6, Tables A2–A9) | Abundance tracks of every species; the 12 with the highest peak, with their timing and sequence | popdy per record point, species sequences | **Partial:** `tools/replicators.py` (top replicators by role, late window); `length_traj.py` (top species length and share); `families.py` families.csv (per family: first and last abundant step, peak share). No per-species top-12 table. | **Yes** |
| 5 | String length vs species lifespan, size by sqrt(n) (`figures.length_lifetime`; Fig 7) | Per species with lifespan > 1 record point and length 3–150: lifespan (end − start in record points), length, total n | species start, end, n, sequence | **None** in the pipeline (listed as missing in the side-by-side). Related: `lives.tsv` mean molecule lifetime per species, which is a different quantity. | **Yes**: start, end and n from popdy, length from species.tsv. |
| 6 | String length density over time (`figures.string_length_diversity`; Fig 8) | Log count of molecules by length (≤150) per record point, as a heat map | sppcounts n and sequence | **Equivalent:** t2_analysis.py length heat maps (`length_heat.png` and `.json` in each founder's report: molecule length distribution every 20k steps). Also `length_traj.py` (median, p90). | **Yes**, and already in every Tango founder's report. |
| 7 | Self-replicators / no product / other among species present (`selfself` from `pairwise.properties` on act = pas; `figures.self_repl`; Fig 9) | Each species reacted once with itself in vitro: SelfReplicator (copies of it among outputs exceed the 2 inputs) or NoProduct. Count of species present in each class per record point (unweighted by abundance). | every species' sequence; species present per record point | **Related, different rule:** t2_analysis non-copier share and late viable share use T1's self-copy rule (`screen.py`: 20 seeds, 20,000-step limit, ≥15 of 20 seeds with an exact copy and ≥3 exact molecules), on the commonest species (to 90% of molecules or 500), weighted by molecules. Their rule exists as `oe_classify.selfrep` (published/), not run on Tango. | **Yes**: species.tsv sequences and popdy. Cost: one in-vitro reaction per species present (often thousands per point). The world's POINTERS must be used. |
| 8 | Observed reaction classes: parasitic (Parasite1/2), mutual, hypercycle, non-replicating, weighted by nobs (`pairwise.properties`, `network.properties` in `reaction_type.R`; `figures.repl_reactions`; Figs 10–11) | Each unique bound (act, pas) pair at a record point reacted in vitro, plus the flip reaction and the two self-reactions. Repl1/Repl2 = copies of act/pas among {final act, final pas, product} exceed the inputs. Parasite, Mutual and Hypercycle from those (see oe_classify.py). Counts weighted by how many times the pair is bound. | bound pairs at record points (all reactions, productive or not); in-vitro engine | **Equivalent with deviations:** t2_analysis.py reaction classes (the same definitions). The deviations: (a) the reactions come from copies.tsv, i.e. productive reactions weighted by products, not bound pairs weighted by nobs; (b) 5 seeds per pair, both directions, products split over classes by seed share; (c) all products counted, not only the first; (d) under the world's POINTERS; (e) coverage to 95% of products or 300 pairs per window. The exact replica on bound pairs is `experiments/published/oe_classify.py` / `oe_scan.py` (checked within 1% on the 2021 archive), not run on Tango. | **Partly:** bound pairs only every 100k steps (checkpoints), not 20k; productive reactions continuously (copies.tsv). Their nobs weighting includes non-productive reactions, which copies.tsv does not have. |
| 9 | Toggle-opcode executions per observed reaction (`ctogg` column; `figures.toggle_opcodes`; Fig 12) | Number of `^` executed in each observed pair's in-vitro reaction (reactions under 1001 steps), as a density over time weighted by nobs | bound pairs; in-vitro engine with an opcode counter | **Equivalent:** `oe_classify.py` toggle count (checked). Not in the Tango pipeline. Related: t2_analysis "^A bound" (share of late copies whose active carries `^A`; sequence-based, not executions); exec.tsv I/R/W strand codes. | **Partly:** bound pairs at 100k checkpoints; or productive pairs from copies.tsv. |
| 10 | Other pairwise properties (`pairwise.properties`: ActiveMod, PassiveMod, SelfMod, NewProduct, Jumper, ccopy, cmove, cover, bprob, nsteps, nprod, oneway; not plotted in the 2024 figures) | Per observed pair in vitro: whether each input is modified; whether the product is new; "Jumper" (an input changes and the product equals its original sequence); counts of copy, move and overwrite ops; binding probability; steps; number of products; deterministic binding | bound pairs; in-vitro engine | **Partial:** `oe_scan.py` "conversion" (a partner rewritten into a copy of the other: related to Mod and Jumper, not the same). The rmix probe's cut releases are a case of Jumper-like behaviour (the product is an unwritten piece of a reactant). bprob: `smol-pairprob` / smol-react `p=`. Steps and products: smol-react END and PROD lines. No per-reaction table. | **Partly**, as row 8. |
| 11 | Simpson's diversity D1 (`sdi.R`; package function, not in the 2024 figures) | Σ p² over species at a time | popdy slice | **Related:** `families.py` effective species = exp(Shannon), and effective families. Not Simpson. | **Yes** |
| 12 | Phylogeny, ancestry and community trees (`splist_stats.R` makephyl/anctable, `sp_ancestry.R`, `sp_community.R`; 2021 paper, not 2024) | Ancestor tree of species from the C++ species lists (parent ids), plotted by length; community trees | species list with parents and times | **Related:** species.tsv parents; `tools/who_copies_whom.py`, `experiments/partners/lineage.py`, families (sequence clustering, not ancestry). No phylogeny plot. | **Yes**: species.tsv parent1/parent2 and birth. |
| 13 | Replicator-to-parasite ratio and plots (`rpRatioPlot.R`, `figrepvpar`, `violinplots.R`, `diversityplot.R`, `rconf_lengthplot.R`, `opcodeFiringPlot.R`; 2021 paper) | Per record point: replicator vs parasite counts or ratio from the reaction properties; length and diversity plots; opcode firing counts | rprops (row 8), record points | **Related:** t2_analysis parasitic, self and mutual shares per window and the boom control; length heat maps. | **Partly**, as row 8. |
| 14 | `well.mixed.dynamics` (`reaction_type.R`) | A well-mixed ODE-style population model from binding probabilities: a model, not a measure of runs | bprob | None | n/a |

## Measures in our pipeline that theirs does not have

These are for orientation only.
- **Novelty against a neutral-drift null:** `window_novelty.py` (new families window to window);
  `neutral_null.py` (a Moran null with the run's own population, turnover and novelty rate); t2_analysis
  "novelty a_all", "point null", "a_all − null" and "above null".
- **Sequence families:** `families.py` (effective families, dominant family, rare share).
  `net_family.py`: family copy graphs, reciprocal pairs, cycles, measured self and hypercycle shares
  from exec.tsv (the C3 endpoints).
- **Death and boom analysis:** t2_analysis death windows, boom control (fatal vs survived first
  booms, CMH), parasite rise by peak.
- **Executed strands per copy:** exec.tsv (EXECLOG): I–R levels measured in the arena; the rmix
  probe's partner-copier and self-copier classes and cut releases.
- **Regimes:** replicator, network or collapsed, from viable share, exact share of births,
  cross-family copying and family cycles.

## What it would take to compute their full set on Tango runs

- **Rows 1–7 and 11–12** need only popdy and species.tsv, which every Tango world has. Rows 1–3
  and 6 already have checked code. Rows 4, 5 and 7 need a small script; row 7 is the costliest
  (in-vitro self-reaction of every species present).
- **Rows 8–10 as they define them** need bound pairs at record points. Tango worlds have them every
  100k steps (20 points per run, against their 100), through oe_scan.py on the checkpoints. The
  pipeline's copies.tsv-based classes are the productive-reaction version.

Matching their 20k spacing exactly would need a rerun with CKPTEVERY 20000 (no new runs here).
