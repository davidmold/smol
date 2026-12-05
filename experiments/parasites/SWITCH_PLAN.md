# Does partner switching depend on parasites? Confirmation on new seeds (plan, 5 Dec)

Fixed before any run. Found after the fact in the dose-response runs (trace_flow_results.txt,
switchpath_results.txt): the top replicator moved execution to its partner (the `^A` gate) at some
traced snapshot in 4 of 8 runs with parasites unrestricted, 4 of 9 at q = 0.25, 1 of 10 at q = 0.5,
and 0 of 20 at q = 0.75 and 1. This tests it on seeds not used before.

## Runs

Same set-up as the dose-response runs (`~/smol/runs/pfree/ctl` and `pf2` configs: 125x100, the
paper's rules COMPAT_PARTNER, ENCOUNTER_TURN, COMPAT_DELETION, 2M steps, checkpoints every 100k
kept). Two arms, 25 new seeds each (RANDSEED 211-235): **q0** (PARASITEFREE 0) and **q1**
(PARASITEFREE 2: exact copies of molecules that cannot copy themselves are never placed). CPU,
`~/smol-src`, default update. 50 runs.

## Measure (the only test)

As before: `complexity.py` gives each run's top self-replicating species per 100k checkpoint;
`trace_flow.py` traces its self-reaction. A run **switches** if, at any checkpoint from 200k to
2M, the top replicator's self-reaction moves execution to the partner (switches > 0). Runs with no
traced checkpoint in that window are excluded and counted. **Test:** one-sided Fisher exact,
switching runs q0 > q1. Supported if p < 0.05. Reported alongside: the same counts from 1M on,
and the per-arm share of traced checkpoints that switch.
