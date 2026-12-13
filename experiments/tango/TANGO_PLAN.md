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
- G0, G2, G3, G4: running (13 Dec) on the build before FEND; then G0 and a reduced G2 (G2F: 12
  F-fixed conditions with FEND 1, plus WEND 1 where W is fixed) on the FEND build
  (`~/smol-tango-fend`, output `~/gpuruns/tango/t0f`). FEND changes only the bind, so G3 and G4 are
  not rerun.
