# Two to Tango: plan and log

Spec: `docs/two_to_tango.md`. Branch `tango` (from main a66b488). aida: build `~/smol-tango`
(separate checkout), main's reference build `~/smol-tango-ref`, gate output `~/gpuruns/tango/t0`.

## T0: the switch (13 Dec 2026)

### What was built

- `POINTERS abcd` and `POINTERS_WEND` (`src/config.rs`), carried into the chemistry as
  `ChemParams::pin` (per pointer: the side it is fixed on, or none) and `wend`
  (`src/reaction.rs`). Default 3333 / 0 takes the old code path: every rule is a guard that is
  false when no pointer is fixed. Rejected with VESICLES, STRANDCOPY, TRANSLATE, TWOSIDED, DISPLACE.
- Binding: `Pointers::at_bind_with`, used at every bind (sequential `World`, PHASED, the
  PARASITEFREE probe, `smol-react`).
- `smol-react --pointers abcd [--wend]` (for the T1 screen).
- smol-gpu: a per-world word of PC_* bits (`ptr_rules` in `smol-gpu/src/main.rs`; null when every
  world of a batch has the default), the same rules in `phased.cu` (`pc_held`, the bind in
  `act_free`), so conditions mix in one batch.
- Tests: `tests/pointers.rs` (properties test and hand-made cases); gates:
  `experiments/tango/t0_gates.sh`.

### Decisions and deviations (for David to check)

1. **CPU and GPU both built**, as the spec says (the T1 screen needs `smol-react`), although
   CLAUDE.md's policy is to build once where the runs happen. The spec's CPU = GPU gate is run.
2. **POINTERS_WEND, "the end of its strand"**: position = the strand's length at binding (one past
   its last symbol), so the first write appends. The spec doesn't say which end position.
3. **Rule 5, every place that writes a side** (CPU `src/reaction.rs`, GPU `phased.cu` the same):
   - `^` (rule 2), `>` (rule 3), `$` no label and failed search (rule 4): constrained.
   - binding (`at_bind` -> `at_bind_with`): rule 1.
   - `cleave` when a cut empties a strand: unfixed pointers move to the surviving strand as before;
     fixed pointers now keep their side. The reaction ends at that instruction (ActiveDestroyed /
     PassiveDestroyed), so this changes nothing observable; it keeps property (a) exact.
   - checkpoint restore (`World::restore`): restores saved sides (sides only ever saved by the
     constrained code).
   - TWOSIDED's passive pointers, STRANDCOPY/TRANSLATE's codon path: rejected with POINTERS.
   - `clamp_ptrs` and the World-level code change positions only, never sides.
4. **Property (c), "positions stay within both strands"**: checked as every position <= maxl + 1
   (within the strand buffers). Positions past a string's end are normal Stringmol under 3333 too
   (I reaching the end reads 0 and the reaction ends; W at the end appends); the test records the
   largest distance past the end (1 in 61M steps).
5. **Property (b)** is checked by a shadow run, not a separate reference build: at every step the
   unconstrained (3333) interpreter runs from a copy of the same state and generator, and the
   expected constrained result is derived from it with rules 2-5 as written in the spec (coded
   again in the test, independently of `reaction.rs`); the constrained step must match it exactly
   (pointers, strings, products, outcome, generator state).

David approved decisions 1-4 (13 Dec 2026).

**POINTERS_FEND (added 13 Dec 2026, David):** a third start option, Susan's suggestion in the status
notes section 5.3 ("What if we init the write and flow pointers to the end?"). `POINTERS_FEND 1`
(default 0): at binding, a fixed F (digit 1 or 2) starts at the end of the strand it is fixed on; a
toggleable F is unaffected. Independent of `POINTERS_WEND`: all four combinations are valid. CPU
(`at_bind_with`), `smol-react --fend`, smol-gpu (PC_FEND, bit 0x200 of the per-world word).
**W and F "at the end" = one past the last symbol** (position = the strand's length, so copies
append): assumed from Susan's comment, not confirmed (see the question below).

**Question for Simon and Susan (T0 summary):** with `POINTERS_WEND 1` / `POINTERS_FEND 1`, a fixed W
/ F starts "at the end" of its strand: we take that as one past the last symbol (position = the
strand's length), so copies append to the strand. Please confirm that is what you meant.

### Gates (`t0_gates.sh`; results in `~/gpuruns/tango/t0/t0_gates.txt`)

- **G1 properties test** (`cargo test --release --test pointers`): PASS. 100,000 bindable
  reactions (random strings of 10-80 symbols, mutants of the designs, the designs; half with
  mutation 0.01), 61.0M steps, all 81 conditions x WEND 0/1 (at least 540 reactions each);
  every step matched the spec-derived expectation; fixed pointers always on their side; positions
  within the buffers; no panic. Rules fired: `^` held 396,702; `>` held 59,632; `>` on a fixed
  pointer allowed (F on its side) 13.8M; `$` held 34,178; destroyed-strand sides kept 2,936.
  Hand-made cases for rules 1-5 and WEND: PASS. Existing test suite: all pass.
- **G1 with FEND** (rerun after POINTERS_FEND): PASS. 100,000 reactions, 54.4M steps, 81 conditions x
  WEND 0/1 x FEND 0/1 (at least 258 reactions per cell), same checks; hand-made FEND cases (alone, with
  WEND, FEND on a toggleable F, a cut at an end-started F) PASS.
- **G0 default unchanged**: PASS (both builds: before FEND, `~/gpuruns/tango/t0`; FEND,
  `~/gpuruns/tango/t0f`). Against main's build, every output file and stdout identical: base.conf
  seed 20020 to 100k on the CPU (PHASED 0, PHASED 1) and the GPU, a GPU batch of 4 arena box worlds
  to 100k (18018 extinct at 80,674 in both); the same with `POINTERS 3333` / `POINTERS_WEND 0` /
  `POINTERS_FEND 0` written out (checkpoints compared without the config lines); `smol-react` on
  designs/*.txt x seeds 1-3, default and `--pointers 3333`: 30 of 30 identical.
- **G2 CPU = GPU, every condition**: PASS. Arena box world, seed 18018, 50k: a mixed GPU batch of all
  81 conditions (WEND 0) and one of the 54 W-fixed conditions with WEND 1: 81/81 and 54/54 worlds
  identical to their CPU PHASED 1 runs; `--check` 2,000 steps, both batches: identical every step.
  (105 of the 135 worlds were extinct by 50k; the batches took 37 s.)
- **G2F (FEND sample)**: PASS. 12 F-fixed conditions with FEND 1 (WEND 1 too where W is fixed), one
  mixed batch: 12/12 identical to CPU; `--check` 2,000 steps identical every step. 4 of 12 alive at 50k.
- **G3 mixed vs single-condition batches**: PASS, 27/27 worlds identical (9 conditions x 3 seeds).
- **G4 resume**: PASS after a script fix. First run: only `lives.tsv` differed, in all three arms at
  the same byte: OFFSPRINGLOG (on in the arena config) makes any resume inexact (findings 40), and
  gpu-paper's P3 runs with it off; rerun with OFFSPRINGLOG 0: I3R2W1F3 (WEND 0) and I2R1W2F2 (WEND
  1), CPU then GPU, GPU then GPU, GPU then CPU from 25k to 50k: all identical to the straight CPU
  run; the checkpoints carry POINTERS and POINTERS_WEND.

**T0 complete (13 Dec 2026).**

## T1: the screen (13 Dec 2026; `screen.py`, build `~/smol-tango-fend`, output `experiments/tango/t1/`)

Self-reaction of each seed (`smol-react --self`, seeds 1-20, mutation off) and the cross pair A/B
both ways, in all 81 conditions under each applicable start option: plain; WEND where W is fixed;
FEND where F is fixed; WEND+FEND where both are (the other combinations repeat the plain run).
Viable = P(bind) > 0 and an exact copy with net gain in >= 15 of 20 seeds. Seeds: the classic seed,
e57, e21, e32, e36, cross pair A/B. **Not yet screened:** Simon's self-inspecting self-copier and his
Hogeweg-paper replicator (to be supplied; kept out of the repository).

- **Plain start.** The classic seed, e21 and the cross pair (both ways) are viable in the same 16
  conditions: I in {1,3}, R in {2,3}, W in {1,3}, F in {1,3}. e57, e32, e36 in 8 of them (R3 only).
  The 3333 control is viable for every seed. Every cell is all or nothing (0 or 20 of 20 passes); the
  failures are "no product" in 421 of 479 molecule x condition cells, another product in 57, the
  step cap in 1.
- **Same reaction where viable:** each seed's steps per copy is the same in every viable condition
  (classic 231, e21 103, e57 172, e32 161, e36 126, A/B 145) and the smol-react output is identical:
  these replicators already keep I and F on their own strand, R on the partner and W on their own
  strand, so fixing those pointers changes nothing. Fixing any of them on the other strand breaks
  copying.
- **Behaviour groups** (identical output for every seed, plain start): 17 groups covering 58
  conditions, 23 unique. Largest: I1 = I3 and F1 = F3 (and W1 = W3 within some), as above. Candidates
  for symmetry only for these seeds, not general equivalences.
- **Start options.** WEND rescues e57, e32 and e36 (97 steps per copy) in 7 conditions where they
  fail plain: I1R2W1F1, I1R2W1F3, I3R2W1F1, I3R2W1F3 (R2) and I2R1W2F2, I2R1W2F3, I3R1W2F2 (R1). WEND+FEND
  rescues only where WEND alone does. **FEND alone rescues nothing and breaks nothing.** WEND breaks
  e57, e32, e36 in the R3 W1 conditions (I1R3W1F1, I1R3W1F3, I3R3W1F1, I3R3W1F3; also with FEND where
  F is fixed). The classic seed, e21 and A/B are unaffected by either option.
- **No viable seed:** 65 conditions with the plain start, 62 under any start; 19 conditions have a
  viable seed under some start.
- **R levels (primary hypothesis, R1 < R2 < R3):** with the plain start no seed is viable at R1 (no
  self-copying, Tierra-like, replicator among these). Only e57, e32, e36 reach all three R levels, and
  only with WEND at R1 and R2 (3 R1 conditions, all with I on the partner or toggleable and W fixed on
  the partner). As the spec foresees, the R comparison is then confounded by seed (and start option).
  Which seed(s) and start options T2 uses is for David, Simon and Susan (TANGO_PLAN fixes it before T2).

**Stopped here for David (and the table for Simon and Susan) before any evolution.**
