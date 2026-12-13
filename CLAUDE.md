# smol: notes for Claude Code

Rust Stringmol simulator (`src/`, CPU) and its CUDA version (`smol-gpu/`). Main run host is aida.
Specs for new work live in `docs/` (e.g. `docs/b2_vesicles.md`); follow the spec, and say so when
you deviate.

## Build policy (agreed with David, Dec 2026)

1. **Build each new feature once, where its runs will happen.** That is the GPU (smol-gpu) for
   anything with many worlds or long runs, which is most Part B work. Do not build a CPU version
   as a "reference" first: smol-gpu's chemistry is already proved byte-identical to the CPU
   (`experiments/gpu/accept/`), so new layers sit on a validated base.
2. **The CPU (`smol`) is for** features the GPU does not have (e.g. `PARASITEFREE`,
   `COMPAT_PARTNER`), quick one-off probes, and the analysis tools (`smol-react`,
   `smol-pairprob`, `tools/`).
3. **Check each new build against its own spec**, not against a second implementation:
   default settings unchanged (byte-identical to main), exact resume and crash recovery,
   identical output alone vs batched and on either card, and invariant and statistical checks
   from a debug output read by an independent checker written from the spec. A second,
   independent implementation is only worth building if a result is surprising enough to need
   it.

## Standing rules

- Any new switch must leave default output byte-identical (check md5 against main).
- Runs are deterministic from RANDSEED; keep them so (no unseeded randomness, no order effects).
- On aida, build in a separate checkout; leave the validated `~/smol-src` and `~/smol-gpu` builds
  unchanged, and never rebuild a binary a running job is using.
- Never `pkill -f` with a pattern that can match your own command line (over ssh it kills the
  session); kill by pid.
- Don't delete run data or archive copies (`/mnt/abackup`) without asking David.
- Leave `docs/Stringmol_project_status_notes-1.pdf` untracked. Simon Hickinbotham's molecules
  (e.g. his self-replicators) go in `designs/` like the others.
- Commit locally; push only when David asks.
