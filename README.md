# smol

[![DOI](https://zenodo.org/badge/1459239374.svg)](https://doi.org/10.5281/zenodo.24443699)

A fast reimplementation, in Rust, of the spatial **Stringmol** automata chemistry
(Hickinbotham, Stepney et al., University of York;
[uoy-research/stringmol](https://github.com/uoy-research/stringmol)). It was written from a
description of the model rather than translated from the C++ code, and is used for long and
large evolution experiments: a full 125 x 100 world runs at roughly 200 steps per second on one
core, faster with the parallel update on several cores, and batches of hundreds of worlds on a GPU.

Project summaries: **[davidmold.github.io/smol](https://davidmold.github.io/smol/)**.

It reads Stringmol-style configs (`GRIDX`, `GRIDY`, `DECAY`, `MUTATE`, `RANDSEED`, `AGENT`,
`GRIDPOS`, ...), plus switches for the variations studied here (`docs/switches.md`).

## What it has been used for

The main study so far tests the account of parasitism in Hickinbotham, Stepney & Hogeweg (2021):
**[`docs/parasitism.md`](docs/parasitism.md)** summarises what the evidence shows, with
`docs/findings.md` and `experiments/` holding every script and raw result behind it. In brief:
parasites are real and limiting, but in the published setup they settle into a turnover rather
than an escalating arms race. A gene-and-machine variant whose machine checks a second tag on its
gene first looked like a continuing arms race, but a 110-run confirmation with its tests fixed in
advance did not support it (`docs/findings.md` section 36). All the gene-and-machine variants
show changing host-parasite compatibility. Contests of evolved before-and-after pairs suggest that
turnover is mostly hitchhiking: the machine's translation-start label changes with little effect
of its own, carried by machine-gene pairs that are better overall. Lineage replays in the earlier worlds
support this: evolved backgrounds helped rare founders establish whichever label they carried.
Any part played by parasites is small and unresolved (section 37).

The wider question, whether unmodified Stringmol keeps producing new kinds of replicator, is
answered for the world sizes and run lengths tried: it makes one or two structural transitions,
the last being to processive (amplifying) replicators, then settles into churn within that state
(`docs/README.md`, "Part A closed"; findings 38-39).

## How it relates to Stringmol

**The same chemistry, not the same program.**

- Matches: the opcode set and execution, binding by Smith-Waterman alignment, copying with
  point mutation, decay, a toroidal grid with Moore-neighbourhood reactions, products placed
  in an empty neighbouring cell. Our reaction probe reproduces the reaction times reported in
  Hickinbotham, Stepney & Hogeweg (2021, *R. Soc. Open Sci.* 8: 210441) for strings from their
  archived runs (184, 263, 225 steps against their 183, 262, 224), and over the first million
  steps runs of their configurations look statistically like theirs.
- Differs: a different random generator and update details, so it does not reproduce a C++
  run step for step and cannot continue one exactly. Two behaviours of the C++ code are
  switches, off by default: `COMPAT_PARTNER 1` (first free neighbour as partner) and
  `ENCOUNTER_TURN 1` (a failed binding attempt uses up the partner's turn). Alignment of an
  empty string scores 0 (as in uoy-research/stringmol#50).
- In their second million steps the published runs show parasitism falling and mutual copying
  rising; reruns of their configurations here show the same direction but weaker, even with
  the old-rule switches (few surviving runs, so not yet a measured difference; `docs/findings.md`
  section 12).
- It does not read the C++ code's `out1_*.conf` snapshots or write its log formats; its outputs
  are `popdy001.dat` (step, species, count), `species.tsv`, `copies.tsv` and gzipped checkpoints.

## Build and run

**Install Rust** (Linux or macOS; once): `curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh`,
then open a new terminal.

**Build** (about 30 seconds; no GPU or CUDA needed):

```
git clone https://github.com/davidmold/smol.git
cd smol
cargo build --release
```

The programs are in `target/release/`. The GPU version, `smol-gpu`, is a separate package that
this does not build (it needs an NVIDIA GPU and the CUDA toolkit; see
[How the GPU version works](https://davidmold.github.io/smol/gpu_summary.html)).

**Run a world:**

```
mkdir run && cd run
../target/release/smol run ../designs/base.conf      # the baseline 125 x 100 world
../target/release/smol resume checkpoint_500000.txt.gz [--reseed S] [--nsteps N]
```

- Configs are Stringmol-style: `GRIDX`, `GRIDY`, `DECAY`, `MUTATE`, `NSTEPS`, `RANDSEED`, and
  `AGENT` lines each followed by `GRIDPOS` lines. Every switch is listed in `docs/switches.md`.
- About half of all seeds die out early under the default settings, as with the C++ code. A run
  stops on extinction; change `RANDSEED` and run again.
- Outputs: `popdy001.dat` (species counts every 100 steps), `species.tsv` (every species, its
  parents and sequence), `copies.tsv` (who copied whom), `grid.snap`, and a gzipped checkpoint
  every 50k steps.
- For several cores, add `PHASED 1` and `THREADS 0` to the config: a parallel update whose output
  is identical for any number of threads (`docs/phased_update.md`).
- In a browser: [Stringmol live](https://davidmold.github.io/smol/live.html) runs a whole world
  with smol's simulator (compiled to WebAssembly; frames match native `smol` exactly), live and
  configurable. Source in `web/sim/`.

**Single reactions:**

- In a browser: the [reaction applet](https://davidmold.github.io/smol/applet.html) runs smol's
  reaction code (compiled to WebAssembly) and steps through one reaction instruction by
  instruction. Source in `web/applet/`.
- On the command line: a file of lines `R name SEQUENCE`, then
  `target/release/smol-react pairs.txt 5000` reacts every pair both ways (add `--self` for each
  molecule with itself only) and reports P(bind), who copied whom, the steps and the products.
  Add `--exact-p1` (config key `EXACT_P1 1` for world runs) to make `$` and `?` tests with
  probability 1 always succeed; by default about 1 in 33.5 million fails from float rounding, as in
  the C++ code.
- On Windows, without building anything: download
  [smol-react.exe](https://davidmold.github.io/smol/downloads/smol-react.exe) (64-bit, Windows 10 or
  later) and run `.\smol-react.exe pairs.txt 5000` in a terminal. It is unsigned, so Windows may
  warn about an unknown publisher. Built from commit 0ad9b5a.

**With Docker** (no Rust install needed):

```
docker build -t smol .
mkdir -p run
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/run:/work" smol smol run /opt/smol/designs/base.conf
docker run --rm -v "$PWD/run:/work" smol smol-react /work/pairs.txt 5000
```

The image holds the CPU programs, the example designs (`/opt/smol/designs`) and the Python
tools (`/opt/smol/tools`); the run directory is mounted at `/work`.

## Documentation

`docs/README.md` is the place to start: the research question, where things stand, and links
to the findings (`docs/findings.md`), experiment index, switches and tools. The notes are a
working lab book, so they mention the machines and storage the runs used.

**Terminology: side 1 and side 0.** The two molecules of a bound pair are **side 1** (mnemonic:
1 = Initial, the molecule execution and pointers start on) and **side 0** (0 = Other, the
partner), so toggling a pointer's side is a boolean not. Earlier work called them ‘active’ and
‘passive’, then ‘string1’ and ‘string2’, because after many mutations the ‘passive’ string is
often executed and the ‘active’ one read. Published pages use side 1 / side 0 (changed 22 Dec
2026). Older notes in `docs/*.md`, code identifiers and data codes keep the old names: `a` / `p`
in `exec.tsv`, the I–R levels `same/act`, `other/act`, `other/pas`, `same/pas`, and the rmix
classes `act` / `pas`. Check new published text for ‘active’ / ‘passive’ before it goes out.

## Licence

GPL-3.0-or-later (see `LICENSE`). smol is a separate program, not derived from Stringmol's code.
(Stringmol's repository ships the GPL v2 licence text, while its source headers say GPL v3 or
later.)
