# Does a processive ecology ever transition again? (plan, written before the runs, 29 Nov 2026)

**Part A close-out.** Findings 14-16 and 38 describe how the processive state is entered and why
arrivals usually fail. This asks the remaining question: once a processive ecology is established,
does anything lie beyond it within the run lengths we can afford?

## Worlds

- **Small (125 x 100):** the three worlds where a processive lineage established in the
  disturbance experiment (findings 15): `disturb/base/rep3`, `disturb/base/rep18`,
  `disturb/clustered/rep35`, each from its checkpoint at 10.3M (processive share 50%, 43%, 19% at
  that point). Each continued with 4 reseeds (1-4) for 10M steps, to 20.3M: 12 runs. Chemistry and
  mutation unchanged; disturbance off.
- **Big (400 x 300):** `big/classic_400x300` (restored from the S3 archive, SHA-256 checked
  against the manifest), the one world that has already made a second transition (at 3-4.5M,
  findings 10b), continued from its last checkpoint (about 9.8M) to 15M. One run.

## Readouts, every 200k steps (from checkpoints)

1. **Processive share** (`transition_scan.py --sample 1000`, as findings 15).
2. **Novel-family share (rolling):** a molecule is *novel* if its normalised Levenshtein distance
   is > 0.3 to every sequence of the species that together make up 90% of molecules 1M steps
   earlier. Rolling, so gradual drift within a family does not count; an invasion does.
3. For flagged samples: the 5 commonest novel species, each probed for self-copying
   (`smol-react --self`: an exact copy of itself within 5,000 steps) and for processive copying.
4. Length (molecule-weighted median) and population size, for context.

## Criteria, fixed now

- **Next transition:** novel molecules >= 10% for >= 3 consecutive samples (>= 400k steps), AND at
  least one of the commonest novel species at those samples copies itself (a new replicator
  family, not junk or parasites).
- **Loss of the processive state:** processive share < 1% for >= 3 consecutive samples (reported
  separately; a return to a non-processive ecology is not a "next transition").
- **Transient novelty:** samples where novel molecules reach >= 1% without meeting the criterion
  (reported, to show whether innovation keeps being tried).

## Readings, fixed now

- Any world meets the criterion: a further transition is possible from the processive state;
  describe it.
- None does: no further transition in 12 x 10M small-world steps and 5M big-world steps. With 13
  runs this bounds the rate rather than ruling it out: if transitions occurred at a constant rate,
  zero events in 125M small-world steps gives a 95% upper bound of about 3 per 125M steps (about
  one per 40M), stated as such. Not "nothing lies beyond".
- The processive state is lost in some runs: reported as a different outcome (the state is not
  stable), not as a transition.

Scripts: `cont_setup.py`, `cont_scan.py`, `cont_pipeline.sh`. Results: `cont_*.txt`.
