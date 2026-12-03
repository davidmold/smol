# Do parasites shape the replicator's flow of control? (plan, 3 Dec)

Claim (Stepney's talk, Hickinbotham et al. 2021): the complex evolved flow of control in
Stringmol replicators (self-scan loops, jumps to the partner, checks before the copy loop) is a
behavioural result of interaction with parasites. Opcode counts (`dose_complexity.txt`) show
similar `?` and executable-opcode counts with and without parasite multiplication, but counts
are not behaviour. This traces execution.

## Data

The dose-response runs (`dose.sh`): seeds 201-210, PARASITEFREE 2 with blocking probability
q = 0 (controls), 0.25, 0.5, 0.75, 1, 2M steps. For each run and kept snapshot, the top
self-replicating species is already listed in `dose_complexity.txt`. No new simulation.

## Measures (`trace_flow.py`)

The top replicator's self-reaction (bound to a copy of itself), `smol-react --compat --self
--steptrace`, mutation off, 3 seeds, median over seeds; counted only if the reaction produces
an exact copy:
1. **switches**: changes of the side the instruction pointer is on (execution moving between
   the two strings);
2. **loop passes**: backward jumps of the instruction pointer on the same side;
3. **distinct loops**: distinct (side, from, to) backward jumps;
4. **coverage**: distinct (side, position) instruction-pointer positions executed;
5. **checks**: `?` instructions executed.
Also reported, not tested: steps, and steps per symbol of the copy.

## Test (fixed before computing)

Per run, the median of each measure over its snapshots from 1.0M to 2.0M (runs with none
dropped). Spearman correlation between q and the per-run medians across all runs (a negative
correlation means more of the measure when parasites can multiply). Holm correction over the
five measures. The claim is supported for a measure if its correlation is negative at
Holm-adjusted p < 0.05. If none is, the evolved flow of control shows no detectable dependence
on parasite multiplication in these runs. q = 0 against q = 1 (Mann-Whitney) reported alongside.

Caveats stated in advance: self-reaction only (not reactions with parasites); runs that died
before 1M drop out, so the q = 0 end has fewer runs; the self-scan loop itself is known to
arise without parasites (findings §27), so this tests the flow beyond its mere presence.
