# Mechanism plots, mechanism classes, and property videos

Spec, 12 Dec 2026. Requested by Susan Stepney (project status notes, section 9 "Combining
analyses"): mechanism figures like Figure 4 of Hickinbotham, Stepney & Hogeweg (2021), videos like
their Figure 3, a classification of reactions by mechanism, and formal definitions in the style of
Stepney & Hickinbotham (2021), "What is a parasite?". **Start after Two to Tango T0/T1 are reported.**
Follow `CLAUDE.md`. Work on a branch `mech`.

## M1. Full reaction traces (Rust)

A tool `smol-trace A B [--seed N] [--maxsteps N] [--mutate M] [--old-rules] [--pointers abcd ...]`
that runs one reaction with smol's engine (A initiates; roles by alignment, as in the simulation)
and writes JSON:
- binding: P(bind), alignment, which string is string1 (active);
- per step: the instruction executed and which string it was read from; all four pointers (string,
  position) before and after; any symbol written (where, on which string, which symbol, and
  whether it was a mutation); any cut (string, position, the released or removed piece); the
  strings when they change;
- end: how it ended, final strings, released molecules.

It must use the same code path as the simulation (no reimplementation). Gate: for 1,000 random
pairs from existing runs, the final strings and releases equal `smol-react`'s. When Two to Tango
is merged, the pointer-condition switches pass through.

## M2. Mechanism plots (TikZ)

`tools/mechplot.py TRACE.json > fig.tex`: a standalone TikZ figure. **Match the layout of the 2021
parasite paper's Figure 4** (David will supply an image; ask for it before designing). Until then,
the content it must show:
- the two strings as rows of symbols (string1 above, string2 below), with the binding region
  marked;
- the paths of I, R, W and F through the reaction (distinct styles), including switches between
  strings;
- copied symbols (R to W) as arrows or a band, cuts as marks, released products;
- a compact time axis (reactions run 5 to 500+ steps: compress loops, e.g. show one pass of a loop
  and a repeat count, rather than every step).

Also an SVG/PNG output for quick viewing. Options: highlight a symbol range, hide pointers, label
loops. Check by compiling with `pdflatex` and looking at the result for: the seed self-reaction,
a classic parasite (seed + its 16-symbol head fragment), a `^A` handshake host with a parasite
that has `^A` and one without, a converter ("prion": partner rewritten into a copy of the active),
an obligate hypercycle pair, and a jumper.

## M3. Mechanism features and classes

From traces, per reaction, a feature vector, for example:
- which string executes, and how many times execution (I) switches string;
- loop structure (backward jumps, passes per loop, nesting);
- copy direction (string2 to string1's tail, onto string2 in place, string1 onto itself...), symbols
  copied, cuts and where;
- outcome classes from the 2021 definitions (repl1, repl2, self-modifying, null, new product,
  jumper) plus conversion (one reactant ends as a copy of the other's starting string);
- steps, and whether the outcome depends on the random draws (see M4).

Apply to the observed reactions at record points (2021 archive runs and smol runs; reuse
`experiments/published/oe_scan.py`'s parsing and the archive-format records). Cluster
(e.g. by exact match of a reduced signature first, then hierarchical on the full vector), and
report the clusters with counts per run and over time, one mechanism plot per cluster
representative, and which existing definitions each cluster satisfies. **Stop and report the
clusters before writing definitions.**

## M4. Formal definitions

`docs/definitions.md`: new properties in the notation of Stepney & Hickinbotham (2021), each with
an intuitive definition, an implementable equivalent, examples as reactions (as their eqns 9-59),
and the implementation. Candidates already seen: conversion (A m B -> [A, A] + L, B != A),
the `^A` gate (R replicates P, but not P with the gate symbols removed: a counterfactual over
string variants), eviction (A m B -> [A, bottom] with no copy of B released), stepping stone
(lineage level: a non-self-replicating ancestor of a new replicator architecture). Plus whatever M3
finds.

Two issues the definitions paper leaves open, to handle explicitly:
- **Stochastic reactions.** Searches and label tests succeed with probability; one in-vitro run
  can mislead, especially for counterfactuals ("P never replicates R"). Define properties over
  K seeds (e.g. 20) with "always", "sometimes" and an estimated probability, and report which.
- **All products.** Count copies over the whole product list (the definitions do; Rstringmol uses
  only the first product). Report where the two differ.

## M5. Property videos

Per run, a video (MP4, plus a contact sheet of stills like Figure 3): each frame is the grid at a
record point, each cell coloured by the property of its reaction (replicating, parasitic, mutual,
hypercycle, converting, jumper, free molecule; a fixed, documented palette), optionally with one
property highlighted and the rest grey. Inputs: archive-format records (every molecule and every
reaction in progress) for both the 2021 runs and smol runs (smol: checkpoints every 20k, as in
`runs/observe/pf3`). Also a population-by-property strip under the frame. Check on run 2 (the flood)
and run 6 (hypercycle takeover): the colouring should show what the 2024 paper's Figures 10-11
show.

## Order and stops

M1 -> M2 (stop: send example figures) -> M3 (stop: report clusters) -> M4 -> M5. M5 can run in
parallel with M3 once M1 exists.
