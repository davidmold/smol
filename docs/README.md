# Stringmol / smol: start here

Status as of **1 December 2026**. This folder is the one place to pick the project up from.
It summarises everything; the long design documents on claude.ai are linked at the bottom
and are not needed to follow what has been done. The section "Where things stood on 20 October"
is kept as it was written then; everything from findings 17 on is summarised in the verdict below.

## The question

Can a chemistry of self-copying strings keep producing new kinds of replicator, or does it
always settle into one ecology and stop? We use Stringmol (Hickinbotham, Stepney et al.,
University of York) because molecules bind by sequence and copy each other through explicit
opcodes, so parasites and arms races can arise without being designed in.

Working assumption (from the roadmap): **the ratchet is expensive, not just undiscovered.**
The useful experiments measure what makes a population escape a stuck state, rather than
waiting for complexity to appear.

## Part A closed (1 Dec): baseline Stringmol settles after its processive transition

Part A asked whether unmodified Stringmol keeps producing new kinds of replicator. The answer,
for the world sizes and run lengths we could afford, is no: it makes one or two structural
transitions, the last being the processive (amplifying) one, and then settles into churn
within it.

- **Entering the processive state** (findings 14-16, 38): processive forms arise again and again
  from the resident family but usually fail on arrival. Whether an arrival establishes depends
  on its fit to its neighbours: in a pre-registered test, the S21-family newcomer W26
  established more often among its own family and the unrelated E1 less often (interaction
  p = 0.005); the specific "relatives copy it faithfully" mechanism was not supported.
- **Beyond it** (findings 39): 12 small worlds x 10M steps and the big world for 5.2M more steps
  from established processive states. No new kind of replicator appeared. Small worlds bloated
  as longer variants took over their shorter relatives (the extra length mostly never executed),
  sometimes collapsing back to a non-processive ecology (3 of 12), or snapped down to a compact
  16-symbol processive optimum and stayed there; the big world stayed a stable, diverse
  processive ecology.
- **Parasitism** (findings 17-37, below): real and limiting, but turnover, not an escalating arms
  race, in every variant tried.
- A methodological note from findings 39: sequence-distance novelty measures cannot tell an
  invasion from churn in these populations, because unexecuted filler drifts fast; executed
  program, functional mode and head-to-head contests are what show the dynamics.

Part B (changing the physics rather than the opcodes) is designed in [part_b.md](part_b.md),
with the first candidate's implementation blueprint in [b1_sketch.md](b1_sketch.md).

## Verdict: baseline Stringmol and parasitism (findings 17-37, 15-25 Nov)

**Question.** Hickinbotham, Stepney & Hogeweg (2021, *R. Soc. Open Sci.* 8: 210441) argue
that parasitism drives the evolution of complex replication in Stringmol, through an arms race
between replicators and their parasites. Does the evidence, in their own worlds and in
variations built to give an arms race every chance, support that?

**Verdict. Parasitism in baseline Stringmol is real and limiting, but it produces turnover, not
an escalating arms race, and no variant tried changed that.** In detail:

- **Parasites hold the population down** (18): removing them at 1M raised the population in 8/8
  published runs. The simulator matches the C++ code reaction for reaction (17) and the published
  runs statistically at world level (29), so these are the paper's own dynamics.
- **Parasites shape which replicators win, but did not build them.** Self-scan beats its
  non-scanning contemporaries when parasites are present (24, 26), and its hold rises with how
  far parasites can multiply (30). But self-scan, shortening and a second `?` all arise in
  10/10 runs where no parasite lineage can exist (22, 23, 27), by a mutational route through
  parasite-like intermediates.
- **Hosts cope by stalling, not by discriminating** (20, 28): later replicators hold established
  parasites without copying them, but still copy their own fresh mutants about 2/3 as readily
  as kin, flat for 2M steps (clear improvement in 2 of 8 runs only).
- **Parasite lineages persist and adapt** (25, 26): about half of parasite species, and most
  parasitism, descend from other parasites; they adapt to a new defence.
- **No arms race in the published worlds** (19, 31): in a full time-shift matrix, parasites are
  most harmful to the world of their own time and less harmful the further they are moved, in
  either direction. That is turnover, fast in the first million steps and nearly settled in the
  second, not escalation.
- **No arms race when the conditions are made more favourable:**
  - richer recognition (QSEARCH, a password-like label test): still turnover (32);
  - gene separated from machine (TRANSLATE): one early improvement of the parasites, then static;
    the machine sits at a mutational optimum (33, 34);
  - gene and machine plus a designed-in recognition step (a tail check): a 10-run escalation (35)
    did not survive a 110-run confirmation with its tests and thresholds fixed in advance
    (`experiments/parasites/CONFIRM_PLAN.md`): no difference from the same rules without the
    check or with a dummy check of the same length and speed (36).
- **What the turnover is, where it could be dissected** (gene-and-machine worlds, 36, 37): host
  and parasite compatibility keep changing, but by machines moving to new translation-start
  labels (losing compatibility with old genes as well as old parasites), not by defences aimed
  at parasites. Later machine-gene pairs win without parasites (+0.21 gene share from an equal
  start); the label itself is close to neutral on both backgrounds and usually silent in
  translation; in lineage replays in the earlier worlds the evolved background helps a rare
  founder establish whichever label it carries. So the labels hitchhike on generally better
  machine-gene pairs. Any part played by parasites is at most a few percent and unresolved.

**What this settles, and what it does not.** It settles, for these chemistries and world sizes,
that parasites do not push Stringmol into an open-ended escalation; the mechanism that would
need to accumulate (defence and counter-defence) does not appear, because the host's main
response is a cheap change of compatibility that parasites, born as copies of current hosts,
inherit by descent. It does not settle what made the winning machine-gene backgrounds better,
whether a recognition step could evolve rather than be designed in, or whether a separate
parasite lineage (one the hosts cannot produce) would behave differently.

**Method notes worth keeping.** Two outside reviews shaped findings 35-37. The lessons: count
runs, not matrix cells, as the unit (35's pooled t overstated the evidence); fix tests and
thresholds before the runs; check completeness before scoring; verify that inputs to a contest
cannot contaminate it (37's first round had five parasite pools containing a competitor); and
keep superseded results on record rather than overwrite them.

Summary for outside readers: [parasitism.md](parasitism.md). Code and data are public at
github.com/davidmold/smol, archived on Zenodo (all versions: doi:10.5281/zenodo.24443699).

## Where things stood on 20 October (as written then)

Baseline Stringmol makes one large sequence transition early (the 64-symbol seed shrinks to
~30 symbols), after which lengths stay roughly stable. But ecological interactions keep
changing after that: past 1M steps parasitism falls and mutual copying rises, in the published
runs and, more weakly, in ours (findings 12). So "one transition, then nothing but churn" was
too strong; length alone misses this. In the big classic world a second transition did happen, at
~3-4.5M steps: a parasitic family displaced the replicators and processive (amplifying)
replicators, twice as long, evolved from it (findings 10b; one run). Once present they invade
most evolved small communities from 20 molecules, but in 38 small runs of up to 10M steps they
appeared only briefly, below 1%, in three, and never spread (findings 14); and three big replicates
ran to 10M without it, with 4-5 times the original's copying. So the transition is real but
chancy, and a small world can make it spontaneously (1 of 24 clean replays of seed21021 from
9.9M). Retired: "permissive versus resistant worlds" (an artefact of the cleared-patch
protocol). A genotype-blind ecological change, spatially clustered disturbance, did not make them
establish more often (findings 15, 29 Oct); the clean baseline from that state is ~5%. The earlier claim that
selection suppresses sequence-family novelty does not survive a correctly calibrated drift null
(findings 1). Every chemistry change tried since (strand
displacement, two-sided reactions, a binding rule, copying onto a separate strand,
translation from gene to machine, environmental damage, cells) has left the same pressure in
place: **short and fast wins whenever nothing stops it.** A 10x bigger world is sturdier and
more diverse but invents new families at the same rate per unit area. The one genuinely new
interaction is in the copy-strand chemistry: **obligate partnerships** (two-member hypercycles, in the York group's terms) where a tiny borrower
(e.g. `F^O>`) runs its partner's copy code. They are still "short and fast" in disguise.
The current exploratory thread is side-on (VERTICAL) worlds with support, light and
chemistry-dependent decay, aiming at tree-like structure; so far fragile molecules win and
the only stratification seen was a lid of stable junk smothering the copiers.

### Focus on 20 October

Side-on worlds are paused. The three priorities are:
1. **Partnership isolation**: do the evolved obligate pairs persist, invade from rarity, survive
   bottlenecks, and get rescued when a missing partner is added back? (`experiments/partners/`)
2. **Successful-offspring logging** (`OFFSPRINGLOG`): attempted vs placed copies vs offspring
   that go on to be copied themselves. Only ~4% of copy attempts are placed in a full
   copy-strand world (~39% in a filling classic one), so earlier "copies" figures are attempts.
3. **Published-behaviour comparison** with Hickinbotham, Stepney & Hogeweg (2021): matched
   configuration to 2M steps, our classic survivors extended to 2.5M, and their evolved strings
   in our probe once their data archive is in hand.
Aim: a precise account of when distributed reproduction emerges, what maintains it, and what
prevents the next transition.

## Files in this folder

| File | What it holds |
|---|---|
| [findings.md](findings.md) | Everything learned, experiment by experiment, with the numbers |
| [parasitism.md](parasitism.md) | Parasitism in Stringmol: what the evidence shows. Summary of findings 17-37 against the 2021 paper (snapshot of the Claude Doc) |
| [experiments.md](experiments.md) | Every run condition: where it is on aida, how it was configured, its outcome |
| [switches.md](switches.md) | Every config key of the simulator, its default and what it does |
| [tools.md](tools.md) | Machines, code locations, binaries, analysis scripts, dashboard, deploying, data handling |
| [next.md](next.md) | Open questions and candidate next steps (as of 29 Oct; the parasitism thread's open questions are at the end of the verdict above) |
| [part_b.md](part_b.md) | Part B design: breaking the single-resource ceiling (functional classes, candidates B1-B3, stop rules) |
| [b1_sketch.md](b1_sketch.md) | Candidate B1 (`CELL_ENERGY` + `LYSIS`): Rust diff sketch and Stage 0 sanity gates |

## Machines and code at a glance

- **chasca** (WSL, David's PC): the Rust simulator `smol` in `~/projects/smol` (git; public
  at github.com/davidmold/smol since 22 Nov, releases archived on Zenodo). Edit and test here.
- **aida** (`ssh aida`, Ubuntu, 12 threads, 2x RTX 5060 Ti): runs everything. `~/smol` is a
  deployed copy of the Rust code plus all runs in `~/smol/runs`. `~/stringmol` is the C++ fork
  and the Python analysis scripts (families, novelty, drift null).
- **Dashboard / live viewer:** http://<aida>:8095 (runs list) and
  `http://<aida>:8095/live?run=<condition>/<run>` (live grid while a run is going).

## Running right now (on aida)

Nothing (1 Dec). The Part A continuations (findings 39) finished on 1 Dec.

## The long-form documents (claude.ai)

These are living documents; this folder summarises them as of the date above.

- [Parasitism in Stringmol: what the evidence shows](https://claude.ai/artifact/1XnDH1UierZ44hP6AhUrtf):
  the working version of `parasitism.md` (findings 17-37).

- [Stringmol roadmap](https://claude.ai/artifact/UrRNvz3KaX2CGM7Jh71URX): purpose, tracks,
  dated results. Its "Where things stand" and checklists date from 16 Oct and are partly stale;
  the "What we've learned" section is current to 20 Oct.
- [Stringmol in Rust: specification](https://claude.ai/artifact/9r83UUx8AEroMoQtz1zF5u): the
  chemistry rule by rule, the old code's quirks and what was kept or fixed.
- [Granular copy: design note](https://claude.ai/artifact/3F4TKKy17b99AWYe2NfLBD):
  displacement, two-sided reactions, copy strand, with results.
- [Giving Stringmol a constructor](https://claude.ai/artifact/UQsfTrA3EH7NmMspE2NtdN): the
  von Neumann gene + machine design (TRANSLATE).
