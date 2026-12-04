# Speed baseline: smol vs the original C++ Stringmol

Status: done (4 Dec; findings section 43). Plan fixed before the runs; deviations in section 43. Script `run.sh`; results `results.tsv`, `log.txt`.

## Question

How fast is smol (CPU default update, CPU PHASED, smol-gpu) compared with Simon Hickinbotham's
C++ Stringmol (github.com/uoy-research/stringmol), on the same world?

## Design

**One state for every engine:** run 2 of the published runs (RSOS 8:210441) at step 2,000,000:
125x100, 9,078 molecules (1,702 free, 3,688 bound pairs mid-reaction), 822 species. The C++
restarts from its own snapshot (`out1_2000000.conf` + `RNGstate_2000000.txt`); smol from the same
snapshot converted by `tools/pub_to_ckpt.py` (every molecule, bond and pointer carried over).

**Engines** (all on aida, nothing else running; one world each):

| engine | build | rules | steps |
|---|---|---|---|
| C++ `dev` | upstream `dev` 109be57 (PRs #50-#52 merged), `make all` (-O3) | the paper's | 50 |
| C++ `dev+PRs` | `dev` + open PRs #55 (agent-list index), #53 (small speed-ups), #54 (copy bound fix) at their current heads | the paper's | 5000 |
| smol default update | main 3837ca4 (`~/smol-mainref`), THREADS n/a | paper's (COMPAT_PARTNER, ENCOUNTER_TURN, COMPAT_DELETION) | 5000 |
| smol default update | same | smol's (`--new-rules`) | 5000 |
| smol PHASED THREADS 1 | same | smol's | 5000 |
| smol PHASED THREADS 8 | same | smol's | 5000 |
| smol-gpu | branch `gpu` d3b0e57 (`~/smol-gpu`), one RTX 5060 Ti | smol's | 5000 |

PHASED and smol-gpu reject the paper's partner and turn rules, hence smol's rules for them; the
two default-update rows show what the rules alone change. Upstream `dev` walks its agent list
every step and runs at about 2 s/step at this population (Nov measurements), so it gets 50 steps;
its per-step cost is flat over such a window.

**Logging, kept light and alike:** C++: IMAGEEVERY off, a report (popdy + snapshot) only at the
end. smol: POPDYEVERY 1000, COPYEVERY 1000, SNAPEVERY/CKPTEVERY off, LIVEEVERY 0; species.tsv as
always. smol is reseeded (`--reseed 1`): its generator is not the C++ one.

**Timing.** Each run twice. CPU engines: wall time of the N-step run minus a short run's (C++:
NSTEPS one past the start; smol: 0 steps), which removes loading and the final write; per step =
difference / N. smol-gpu: its own loop time (subtracting a 0-step run's wall time was
noisy by up to a second for the GPU, findings 42). Reported: steps/s, ms/step and molecule-steps/s
(mean of the molecule counts at start and end, times steps).

**Checks** (a speed number only counts if the run is right): every run exits 0 and ends with
its final state written; smol-gpu's run from this state is checked against CPU PHASED every step
for 200 steps (`--check`); C++ `dev` and `dev+PRs` give the same popdy after 50 steps (#55 and
#53 are meant to be exact; #54 only changes a copy at the length limit).

**Caveats to state with the results.** The engines start from the same state but do not follow the
same trajectory (different generators; PHASED and the GPU have a different update order); this
is a speed comparison over a short window, not of dynamics. One state, one population size
(9k molecules on 125x100): the ratios will differ for other populations and string lengths.
The C++ is single-threaded; the like-for-like comparison is with smol THREADS 1.
