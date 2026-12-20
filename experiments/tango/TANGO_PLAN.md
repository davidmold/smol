# Two to Tango: plan and log

Spec: `docs/two_to_tango.md`. Branch `tango` (from main a66b488). aida: build `~/smol-tango`
(separate checkout), main's reference build `~/smol-tango-ref`, gate output `~/gpuruns/tango/t0`.

## T0: the switch (13 Dec 2026)

### What was built

- `POINTERS abcd` and `POINTERS_WEND` (`src/config.rs`), carried into the chemistry as
  `ChemParams::pin` (per pointer: the side it is fixed on, or none) and `wend`
  (`src/reaction.rs`). Default 2222 / 0 takes the old code path: every rule is a guard that is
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
   (within the strand buffers). Positions past a string's end are normal Stringmol under 2222 too
   (I reaching the end reads 0 and the reaction ends; W at the end appends); the test records the
   largest distance past the end (1 in 61M steps).
5. **Property (b)** is checked by a shadow run, not a separate reference build: at every step the
   unconstrained (2222) interpreter runs from a copy of the same state and generator, and the
   expected constrained result is derived from it with rules 2-5 as written in the spec (coded
   again in the test, independently of `reaction.rs`); the constrained step must match it exactly
   (pointers, strings, products, outcome, generator state).

David approved decisions 1-4 (13 Dec 2026).

**POINTERS_FEND (added 13 Dec 2026, David):** a third start option, Susan's suggestion in the status
notes section 5.3 ("What if we init the write and flow pointers to the end?"). `POINTERS_FEND 1`
(default 0): at binding, a fixed F (digit 0 or 1) starts at the end of the strand it is fixed on; a
toggleable F is unaffected. Independent of `POINTERS_WEND`: all four combinations are valid. CPU
(`at_bind_with`), `smol-react --fend`, smol-gpu (PC_FEND, bit 0x200 of the per-world word).
**W and F "at the end" = one past the last symbol** (position = the strand's length, so copies
append). Confirmed by David (13 Dec 2026): "We can safely assume at the end means one past the last
symbol."

**LOCK_TOGGLE (13 Dec 2026, David; Simon's narrowed set, status document 3.3 item 2):**
`LOCK_TOGGLE <letters>` is another way to write `POINTERS`: the listed letters of I R W F are locked
on the own strand (1), the others toggleable (2); `-` = none locked. Error if `POINTERS` is also
given, or on an unknown or repeated letter. Its 16 conditions are also named `L_<letters>`
(`L_IRWF` = I1R1W1F1, `L_-` = I2R2W2F2). Parse test: `tests/lock_toggle.rs`.

**Digit scheme changed (13 Dec 2026, Susan):** the digits now match the code's side numbers: 0 =
fixed on side 0 (the partner's strand), 1 = fixed on side 1 (own), 2 = toggleable; default `2222`.
It was 1 own, 2 partner, 3 toggleable (default 3333). A 3 is rejected with a message saying the
scheme changed (config and `smol-react --pointers`). **Every condition name in this file uses the
new scheme**, including the results below obtained under the old one (old to new: 1 stays 1, 2
becomes 0, 3 becomes 2; e.g. old I1R2W1F3 = new I1R0W1F2). Changed: the parser, `smol-react`,
smol-gpu `ptr_rules` (the PC_* bits and kernel are unchanged: they hold sides, which did not
change), `tests/pointers.rs`, `t0_gates.sh`, `screen.py`, the docs and the T1 tables (names
regenerated). Gates rerun with the new build (`~/smol-tango2`, output `~/gpuruns/tango/t0d`): see
"Gates after the digit change" below.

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
  to 100k (18018 extinct at 80,674 in both); the same with `POINTERS 2222` / `POINTERS_WEND 0` /
  `POINTERS_FEND 0` written out (checkpoints compared without the config lines); `smol-react` on
  designs/*.txt x seeds 1-3, default and `--pointers 2222`: 30 of 30 identical.
- **G2 CPU = GPU, every condition**: PASS. Arena box world, seed 18018, 50k: a mixed GPU batch of all
  81 conditions (WEND 0) and one of the 54 W-fixed conditions with WEND 1: 81/81 and 54/54 worlds
  identical to their CPU PHASED 1 runs; `--check` 2,000 steps, both batches: identical every step.
  (105 of the 135 worlds were extinct by 50k; the batches took 37 s.)
- **G2F (FEND sample)**: PASS. 12 F-fixed conditions with FEND 1 (WEND 1 too where W is fixed), one
  mixed batch: 12/12 identical to CPU; `--check` 2,000 steps identical every step. 4 of 12 alive at 50k.
- **G3 mixed vs single-condition batches**: PASS, 27/27 worlds identical (9 conditions x 3 seeds).
- **G4 resume**: PASS after a script fix. First run: only `lives.tsv` differed, in all three test runs at
  the same byte: OFFSPRINGLOG (on in the arena config) makes any resume inexact (findings 40), and
  gpu-paper's P3 runs with it off; rerun with OFFSPRINGLOG 0: I2R0W1F2 (WEND 0) and I0R1W0F0 (WEND
  1), CPU then GPU, GPU then GPU, GPU then CPU from 25k to 50k: all identical to the straight CPU
  run; the checkpoints carry POINTERS and POINTERS_WEND.

**T0 complete (13 Dec 2026).**

### Gates after the digit change (13 Dec 2026; build `~/smol-tango2`, output `~/gpuruns/tango/t0d`)

- **G1**: PASS (100,000 reactions, 54.3M steps, 81 conditions x WEND x FEND, new digits). New
  `tests/lock_toggle.rs` (POINTERS digits, the rejected 3, LOCK_TOGGLE parsing and errors): PASS.
- **G0 default 2222 unchanged**: PASS, the same set as before (CPU PHASED 0/1, GPU, 4-world box
  batch, the same with `POINTERS 2222` written out, smol-react 30/30), all identical to main.
- **G2 sample**: PASS. 12 conditions (2222 0000 1111 1012 0102 2010 1201 0221 2100 1110 0012 2121) in one
  mixed batch and their 9 W-fixed conditions with WEND 1 in another: 12/12 and 9/9 identical to CPU
  PHASED 1; `--check` 2,000 steps identical every step. **G2F**: 12/12 identical, `--check` identical.
- All 33 sample worlds have the same outcome (extinction step, or molecules at 50k) as the same
  conditions under the old digits.

## T1: the screen (13 Dec 2026; `screen.py`, build `~/smol-tango-fend`, rerun with `~/smol-tango2`; output `experiments/tango/t1/`)

Self-reaction of each seed (`smol-react --self`, seeds 1-20, mutation off) and the cross pair A/B
both ways, in all 81 conditions under each applicable start option: plain; WEND where W is fixed;
FEND where F is fixed; WEND+FEND where both are (the other combinations repeat the plain run).
Viable = P(bind) > 0 and an exact copy with net gain in >= 15 of 20 seeds. Seeds: the classic seed,
e57, e21, e32, e36, cross pair A/B. **Not yet screened:** Simon's self-inspecting self-copier and his
Hogeweg-paper replicator (to be supplied; they go in `designs/`).

- **Plain start.** The classic seed, e21 and the cross pair (both ways) are viable in the same 16
  conditions: I in {1,2}, R in {0,2}, W in {1,2}, F in {1,2}. e57, e32, e36 in 8 of them (R2 only).
  The 2222 control is viable for every seed. Every cell is all or nothing (0 or 20 of 20 passes); the
  failures are "no product" in 421 of 479 molecule x condition cells, another product in 57, the
  step cap in 1.
- **Same reaction where viable:** each seed's steps per copy is the same in every viable condition
  (classic 231, e21 103, e57 172, e32 161, e36 126, A/B 145) and the smol-react output is identical:
  these replicators already keep I and F on their own strand, R on the partner and W on their own
  strand, so fixing those pointers changes nothing. Fixing any of them on the other strand breaks
  copying.
- **Behaviour groups** (identical output for every seed, plain start): 17 groups covering 58
  conditions, 23 unique. Largest: I1 = I2 and F1 = F2 (and W1 = W2 within some), as above. Candidates
  for symmetry only for these seeds, not general equivalences.
- **Start options.** WEND rescues e57, e32 and e36 (97 steps per copy) in 7 conditions where they
  fail plain: I1R0W1F1, I1R0W1F2, I2R0W1F1, I2R0W1F2 (R0) and I0R1W0F0, I0R1W0F2, I2R1W0F0 (R1). WEND+FEND
  rescues only where WEND alone does. **FEND alone rescues nothing and breaks nothing.** WEND breaks
  e57, e32, e36 in the R2 W1 conditions (I1R2W1F1, I1R2W1F2, I2R2W1F1, I2R2W1F2; also with FEND where
  F is fixed). The classic seed, e21 and A/B are unaffected by either option.
- **No viable seed:** 65 conditions with the plain start, 62 under any start; 19 conditions have a
  viable seed under some start.
- **R levels (primary hypothesis, R1 < R0 < R2; old R1 < R2 < R3):** with the plain start no seed is viable at R1 (no
  self-copying, Tierra-like, replicator among these). Only e57, e32, e36 reach all three R levels, and
  only with WEND at R1 and R0 (3 R1 conditions, all with I on the partner or toggleable and W fixed on
  the partner). As the spec foresees, the R comparison is then confounded by seed (and start option).
  Which seed(s) and start options T2 uses is for David, Simon and Susan (TANGO_PLAN fixes it before T2).

- **Simon's 16 LOCK_TOGGLE conditions** (each pointer locked on the own strand or toggleable; table at
  the end of `t1/summary.txt`): with the plain start, every seed (classic, e57, e21, e32, e36, A/B both
  ways) is viable in the 8 conditions where R is toggleable (L_IWF, L_IW, L_IF, L_WF, L_I, L_W, L_F,
  L_-) and none is viable in the 8 where R is locked (L_IRWF, L_IRW, L_IRF, L_RWF, L_IR, L_RW, L_RF,
  L_R), under every start option. WEND in the 4 W-locked, R-toggleable conditions keeps the classic
  seed, e21 and A/B but loses e57, e32, e36; FEND changes nothing.
- **Regenerated with the new names:** the T1 tables were regenerated under the new digit scheme by
  rerunning `screen.py` (10 s) with the new build `~/smol-tango2` (output `~/gpuruns/tango/t1d`): all
  1,576 rows identical to the old run once the names are mapped.

**Stopped here for David (and the table for Simon and Susan) before any evolution.**

## T2 batch 1 (14 Dec 2026; `t2_launch.sh`, build `~/smol-main-6bfeaaf` = tag `tango-v1`, output `~/gpuruns/tango/t2b1`)

The original seed replicator, plain start (no WEND/FEND), all 81 conditions x WORLD1 (box, 125 x 100)
and WORLD3 (slot, 250 x 50) x RND01-20 (RANDSEED 18018 + 1001 (nn - 1)), 2M steps, the arena's paper
rules, PHASED 1. 16 GPU batches, all status 0; 08:10-09:58 UTC (the viable batches of 160 took
32-57 min each, the others under 30 s each). Survival: `t2/b1_survival.tsv` (`t2_survival.py`).
To free space first, `~/gpuruns/lang` was archived to `/mnt/abackup` and released (David).

- **The 65 conditions where T1 found no viable seed: 0 of 2,600 worlds alive**, all extinct by step
  52,858 (WORLD1) / 35,672 (WORLD3).
- **The 16 T1-viable conditions: 71 of 640 alive at 2M** (WORLD1 35/320, WORLD3 36/320), in only 6
  conditions: I2R2W2F2 (control) 7+5, I1R2W2F2 6+5, I2R0W1F1 8+11, I2R0W2F1 7+11, I2R0W1F2 4+2,
  I2R0W2F2 3+2 (WORLD1 + WORLD3, of 20 each). The other 10 viable conditions: 0 of 400 alive (all
  extinct by 635k): every condition with I fixed and R on the partner (I1R0..), and every one with R
  toggleable and W or F fixed.
- Control I2R2W2F2 WORLD1 RND01 (seed 18018) goes extinct at 80,674, the same step as in the
  paper runs (`paper_box_ph`): a consistency check.

## Self-replicator for the R-locked-on-self conditions (14 Dec 2026; design only, no arena runs)

Task (David): a self-replicator for the R-locked conditions under the standard chemistry, from
Simon's `$$$OX$BLUBO>C$=?BLUBO>$$BLUBO=====%}OYHOB` (copies itself when bound at position 0 on both
strands; against a copy of itself the best alignment is its BLUBO, complemented OYHOB, on the
copy's OYHOB tag: s1 = 6, s2 = 36, score 5.0, and the reaction unbinds after 6 steps with nothing
made). Tools: `experiments/tango/selfrep.py` (alignment margins, stop-test probabilities,
reactions) and two analysis flags in `smol-react`: `--align` (print the binding alignment) and
`--at A,P` (force the start positions); default output unchanged.

**Two problems, two changes:**
1. **Binding position (front).** Letters never match themselves under complement, so an
   alignment starting at (0, 0) gets only non-letter self-matches (0.5 each) on the diagonal; it
   can reach a self-complementary letter run (RERE..., matching at shift 1) through one gap
   (-1.333). A run of `$` aligns with itself at every shift (the rival takes it at shift 1 with no
   gap), so the prefix cycles `$^$?`, which mismatches at shifts 1 and 2. `$`, `^` and `?` are safe
   to execute there (`$`: F to I; `^`: toggles F unless fixed, reset by the next `$`; `?` without a
   label: nothing while R is not at the end). Margin = anchored score minus the best alignment not
   starting on the main diagonal (an alignment starting at (k, k) is the anchored one with k pairs
   trimmed, always strictly lower, and is never the one reported).
2. **The stop test.** `?BLUBO` passes with P = (score/5)^5 of OYHOB against the 5 symbols at R;
   one position before the tag the window is `}OYHO` (score 4, P = 0.33), two before 0.08. A false
   stop gives a copy one or two short. Simon's original makes an exact copy in **133/200** seeds
   (66.5%) even when forced to bind at 0,0 (`--at 0,0`); analytic P(no false stop) ~0.61. Fix: the
   test four times in a row, `?BLUBO>?BLUBO>?BLUBO>?BLUBO>`; each failure jumps back into the copy
   loop (`>` + non-B/C moves I to F = the loop start), so a false stop needs four passes: 0.33^4 =
   0.012 one before the tag. Analytic P(no false stop) 0.988 (three tests: 0.964).

**Candidates (`designs/selfrep.txt`)**, against a copy of itself: best alignment at (0, 0) on both
(confirmed with `--align`, the real code); self-copy over 200 seeds under POINTERS 1111 (and 2222,
identical: the program never touches the partner):

| name | sequence | len | anchored / rival / margin | P(bind) | exact copy, 200 seeds | steps/copy |
|---|---|---|---|---|---|---|
| sr1 | `$^$?$^$?RERERE` + body | 76 | 8.42 / 5.76 / **2.67** | 0.566 | 198/200 | 251 |
| sr2 | `$^$?$^$?$^$?` + body (no letter run) | 74 | 7.50 / 5.00 / **2.50** | 0.541 | 198/200 | 250 |
| sr3 | `$^$?$^RERERE` + body | 74 | 7.42 / 5.76 / **1.67** | 0.577 | 198/200 | 249 |

body = `$$$OX$BLUBO>C$=?BLUBO>?BLUBO>?BLUBO>?BLUBO>$$BLUBO=====%}OYHOB` (Simon's, stop test x4).
The three-test version of sr1 (69 symbols) made 189/200 (94.5%): too close to 18/20.

**T1 rows** (`screen.py` with `designs/selfrep.txt`; `t1/selfrep_screen.tsv`, `t1/selfrep_simon16.txt`):
all three are viable in **all 16 of Simon's LOCK_TOGGLE conditions** (19-20/20 seeds), under every
applicable start option (WEND and FEND change nothing), including all 8 with R locked; 36 of 81
conditions overall: any R, with I, W and F not split across strands (I own or toggleable with W, F
own or toggleable: 24; I on the partner with W, F partner or toggleable: 12). The existing seeds'
T1 rows are unchanged.

### Robustness checks and a position-independent design (14 Dec 2026; CPU, smol-react only)

David agreed the real criterion is "an exact copy when bound to a copy of itself", not where binding
lands. **Position-independent design (pi1, pi2):** a self-complementary letter site `w comp(w)` at
the front (pairs with a copy at offset |w|: an exact letter match, P(bind) 1.0; two mirror-image
alignments tie, with the same outcome for a copy of itself), then code that finds its own start: `$Z`
searches for `M` (the complement of Z), which occurs nowhere in the molecule, and a search with no
match succeeds with probability 1 and sets F to position 0 (the standard search on an empty
alignment, `search_prob` with length 0); `>B` puts R there, `$BLU` / `>C` put W at the end, then the
copy loop (stop test x4) copies the whole molecule, site and start included. Rival alignment: 3.0
(the OYH tag); site 8.0 (pi1) or 6.0 (pi2). Weak point: a mutation that adds an `M` anywhere breaks
the start search (1 of ~120 such mutants stays viable).

**Single-point mutants** (`robust.py mutants`; every substitution, insertion and deletion, each
reacted with a copy of itself, 20 seeds, viable = T1 rule; `selfrep/summary.*.tsv`,
`selfrep/mutants.*.tsv.gz`). **Cross-reactions** (`robust.py cross`; `selfrep/cross.*.tsv`).
T1 rows for the new molecules: `t1/selfrep2_screen.tsv`.

| molecule | len | P(bind) self | exact copy (200 seeds, 1111) | steps/copy | viable: of 16 / of 81 | viable single mutants (1111) | front or site / code |
|---|---|---|---|---|---|---|---|
| sr1 | 76 | 0.57 | 198/200 | 252 | 16 / 36 | 37% | 59% / 33% |
| sr2 | 74 | 0.54 | 198/200 | 250 | 16 / 36 | 37% | 61% / 33% |
| sr4 (Simon's 3-letter body, fixed) | 51 | 0.56 | 199/200 | 173 | 16 / 36 | 35% | 48% / 33% |
| Simon's 3-letter original | 34 | 0.62 | 119/200 | 117 | 0 / 0 | 4.5% | - |
| **pi1** | 61 | **1.00** | **200/200** | 205 | 16 / 31 | **44%** | **93%** / 27% |
| pi2 | 57 | 1.00 | 198/200 | 191 | 16 / 31 | 41% | 93% / 28% |
| classic seed (2222; 1111: 0/200) | 64 | 0.72 | 200/200 (2222) | 231 | 8 / 16 | 69% (2222) | 83% / 52% |

(Simon's original passes ~60% of seeds, below the 15/20 bar, so 0-8 of 16 depending on the draws.
pi1/pi2 differ from the sr designs only in 5 conditions with I on the partner, outside Simon's 16.)

**Who copies whom** (1111 and 2222 alike): pairs of *different* designs bind with P = 1.0 on their
exact tags (BLU/OYH, BLUBO/OYHOB) and make nothing (the active pointer starts on the tag), except
sr1 with sr4 (shared `$^$?` front: the initiator copies itself). The seed makes nothing with any of
them. Within a family: sr molecules and their mutants: the initiator copies itself (symmetric). pi1
and a code mutant: the partner copies itself, symmetric over both orders; but pi1 with a site
variant (pi2, or a substitution in the site): the variant copies every time, either order (pi1
never), because the variant's site alignment is the later-starting one. In an arena that favours
site variants.

**Known property of the chemistry (David, 14 Dec 2026): the empty search.** pi1/pi2 find their own
start with `$Z`, whose complement `M` occurs nowhere in the molecule. A `$` search whose alignment is
empty succeeds with probability 1 and puts F at position 0 of the searched strand (`search_prob` of a
length-0 alignment; src/reaction.rs). This is how the standard chemistry behaves, not a bug to fix,
and the design relies on it. Consequence: any mutation that puts an `M` into the molecule gives the
search a real target, and the start is lost (about 1 in 120 such mutants stays viable).

## T2 batch 2: disk full, recovery and second chain (15 Dec 2026)

- **What happened.** At 06:44 UTC aida's root filled (0 bytes free). sr4's 3,240 worlds took 228 GB
  uncompressed (batch 1: 25 GB), and its analysis directory 43 GB. Consequences:
  - simon3's two running batches failed (135 of 1,620 worlds done);
  - pi1 failed within 70 s (0 of 3,240; its 18 "duplicate claims" were the full disk, not a race);
  - the sr4 analysis died in `run`, leaving a truncated last line in `cache_pairs_s5.tsv`;
  - the old analysis script then logged "analysis complete" for every founder regardless, and a
    byte check that never ran ("DIFFERENT" against missing files).
  - sr4's raw data was complete (18 batches, status 0).
- **David's recovery steps, in order:**
  1. **Compress in place** (`t2_compress.sh`: pigz, smallest files first) copies.tsv, species.tsv,
     lives.tsv and popdy001.dat in t2b2_sr4, t2b2_simon3 and t2b1.
     - First checked that the tools read .gz identically. `t2_equiv.py` and `t2_analysis.py`
       (duplicate md5, null check) were patched to read either form, hashing the decompressed
       bytes. families.py, lang_readouts.py, neutral_null.py, net_family.py and net_track.py
       already did.
     - Test: all 81 sr4 WORLD1 RND01 worlds (6.4 GB, in /dev/shm), plain then gzipped at the same
       paths: equiv, nulls, run, net_track (33 worlds), net_family; caches and figures. All
       outputs identical; only the line order of two progress logs differs (parallel workers).
     - Result: sr4 228 → 45 GB, simon3 25 → 5.0 GB, t2b1 25 → 5.2 GB; free 34 MB → 223 GB.
  2. **GZIPLOGS 1 in `t2_launch.sh`** (env GZIPLOGS, default 1; 0 gives the old run.conf, checked
     identical to sr4's).
     - GPU check, tango-v1 build, 6 viable P16 worlds x 30k: the four logs decompressed and
       grid.snap byte-identical to a GZIPLOGS 0 run.
     - The only other differences: the checkpoint's config copy (the GZIPLOGS line) and log.txt's
       steps/s timings.
  3. **Free-space guard in `t2_launch.sh`.** Before each batch a card waits until free space ≥
     max(MINFREE_GB 150, estimate). The estimate is worlds x max(EST_MB 300, the mean size of up
     to 10 finished worlds of the founder set). It logs "LOW SPACE" / "SPACE OK" in launch.txt and
     rechecks every 5 min. The watcher reports these as SPACE events.
  4. **sr4 analysis caches** (`t2b2_sr4_an`: nulls 41 GB, extract 1.1 GB, cache_*) are deleted once
     sr4's reports are committed. The truncated last line of cache_pairs_s5.tsv (75 bytes) was
     trimmed before the rerun.
  5. **Second chain** (`t2b2_chain.sh`, log `t2b2_chain2.log`): **P16 → S16 → padsr4 → pi1**, 20
     seeds each, plain start, batched by each founder's plain-start viable list
     (`t2b2/viable_P16.txt` 26 conditions, `viable_S16.txt` 28).
     - simon3 is not rerun (partial, compressed).
     - The failed pi1 folder was renamed `t2b2_pi1.failed15dec` (nothing deleted).
     - padsr4 = **sr4pad** (designed below, "Padded sr4"). The chain waits at that founder until
       `seq_padsr4.txt` and `viable_padsr4.txt` exist in ~/gpuruns/tango; both were written there
       on 15 Dec (copies in `t2b2/`).
     - S16 = P16 without its `^B`, screened first: viable in 16/16 of Simon's and 28/63 (adds
       I0R2W0F0 and I0R2W2F0 to P16's 26), exact copies 193/200 (P16 196/200 in the same run),
       edit 22 from the original.
  6. **Analysis v2** (`t2b2_analysis.sh`, log `t2b2_analysis2.log`): sr4 first, then each founder of
     the second chain. "analysis complete" only when every step exits 0, else "FAILED at <step>".
  7. **The byte check** is its own script (`t2b2_bytecheck.sh`, card 1, beside the chain). It
     compares decompressed contents, since sr4's logs are now gzipped.
     - **Outcome (15:49 UTC): SAME.** I0R0W0F0_WORLD1_RND01 and I0R1W2F2_WORLD1_RND04 were rerun
       alone on card 1 (status 0). Their popdy001.dat, species.tsv, copies.tsv, lives.tsv and
       grid.snap are byte-identical to the batched batch-0 output.
     - So the batch-0 duplicate-claim race (14 Dec) did not alter sr4's batch-0 worlds.
- Started 15:05 UTC: chain (P16 first), analysis (sr4), byte check.

### Keeping the disk from filling again (15 Dec 2026, David approved steps 1-4)

**Projection at 16:00 UTC.**
- About 180 GB is still to come from runs: four founder sets at roughly sr4's 45 GB each, compressed.
- About 170 GB is still to come from analysis, which the chain's guard does not cover: about
  43 GB per founder, 41 GB of it the neutral-drift nulls, which `neutral_null.py` writes uncompressed
  (about 34 MB per surviving world).
- The archive job had brought root's free space to 500 GB by 16:00 (228 GB at 15:10), but that
  would still have left little margin.

**The four steps.**
1. **Nulls gzipped** (`t2_analysis.py nulls`, env `NULLGZ`, default 1).
   - Once a null is made, its popdy001.dat and species.tsv are gzipped in place (fixed gzip
     header time); exact.tsv stays plain because `lang_readouts` reads it plain.
   - `neutral_null.py` is unchanged; its readers already open `.gz`.
   - This takes about 41 GB down to about 7 GB per founder.
2. **Per-founder cleanup.** After a founder's analysis reports are committed, delete that founder's
   `t2b2_<name>_an/nulls/`, `extract/` and `cache_*` (regenerable), as David's step 4 does for
   sr4. The watcher prompts carry this rule.
3. **Analysis free-space guard** (`t2_analysis.py`, env `MINFREE_GB` 100, `SPACE_POLL` 300 s).
   - `nulls` waits for 100 GB plus 0.05 GB per null to make; it checks once overall and again
     before each null.
   - `run` waits for 100 GB plus 5 GB.
   - Both log "LOW SPACE" and then "SPACE OK" to their step log.
4. **Early warning.** `t2b2_events.sh` emits:
   - DISK when root falls below 250 GB free, once per crossing (state in `.t2b2_disk_low`,
     history in `.t2b2_disk_low.history`), and again when it is back at 270 GB or more;
   - SPACE lines from each founder's analysis logs.

**Deployment.**
- aida's Python 3.14 starts ProcessPool workers with forkserver, which re-imports the script, so
  `t2_analysis.py` must not change while sr4's analysis is running.
- The new file waits as `t2_analysis.py.new`. `t2_analysis_swap.sh DIR sr4 P16` (log
  `t2_analysis_swap.log`) moves it into place once sr4's analysis has ended, unless P16's has
  started.
- The old file is kept as `t2_analysis.py.pre15dec-nullgz`.
- sr4's own nulls stay plain; it is cleaned up under step 2.

**Check** (`t2_nulltest.sh`; 8 sr4 worlds spread over the alive list; the new file in a scratch
directory):
- The new `nulls` step remade the 8 nulls; the nulls are seeded, so they can be compared directly.
- Decompressed popdy001.dat and species.tsv, and the plain exact.tsv, are byte-identical to
  sr4's existing plain nulls.
- The gzipped files are about 6 times smaller overall: popdy 4.8–5.3 times, species 4.9–12.3
  times (34 MB becomes 4.6 MB for the first world).
- `extract_alive` gives the same JSON for each world with the plain and the gzipped nulls, so
  the analysis reads both identically. Null novelty is 0, 0, 3, 13, 1, 0, 0 and 3, so non-zero
  values were checked too.
- Guard (`free_gb` stubbed):
  - it waits and logs LOW SPACE while free space is below the need;
  - it logs SPACE OK and returns once space is raised;
  - it does not wait when there is enough.
- On aida, `free_gb` agreed with df.
- A first guard test was wrong: it lowered MINFREE_GB, which `space_wait` reads only once, and
  left a test process waiting. That process (pid 2704986) was killed.

The waiter started at 16:37 UTC.

### Padded sr4: sr4pad (15 Dec 2026; CPU, smol-react only; `padsr4.py`, `padsr4/`)

David's spec: sr4 plus inert junk letters, so its copy time matches the original seed's
(231 steps per copy; sr4's is 173).
- **Placement:** inside the copied part, between `%}` and `OYH`.
- **Letters:** random, excluding B L U O Y H (the tag letters and their complements).
- **Binding:** unchanged.
- **Screen:** 5 random draws, each checked for alignment, 200-seed exact copies (≥ 98%), the same
  viable set as sr4, and single-mutant robustness. Keep the closest to sr4.

**The draws.**
- Draw k uses `random.Random(15122026 + k)` over the 20 allowed letters.
- Steps per copy depend only on junk length, and are the same for every draw: about 3 per
  letter, 204 at 10 letters, 264 at 30. 19 letters give 230.4 (1111 and 2222, 20 seeds), so
  every candidate is 70 symbols.

| draw | junk (19) | anchored / rival / margin | exact 200 (1111, 2222) | viable plain (36 = sr4's set) | viable mutants: all / core / junk / tag |
|---|---|---|---|---|---|
| sr4 | (none) | 5.5 / 3.0 / 2.5 | 199, 199 | 36 | 34.7% / 36.2% / - / 14.1% |
| d1 | SPGCQFMWEPIQQFPQVZP | 5.5 / 3.0 / 2.5 | 198, 198 | same 36 | 52.6% / 36.6% / 100% / 0% |
| d2 | VNJSVEFCPFNZJQMKCZF | 5.5 / 3.0 / 2.5 | 198, 198 | same 36 | 52.6% / 36.6% / 100% / 0% |
| d3 | TMDPWPXVIFNTQQFPFGE | 5.5 / 3.0 / 2.5 | 198, 198 | same 36 | 52.6% / 36.7% / 100% / 0% |
| d4 | FSKCXIAKIEZGGKFPSEX | 5.5 / **3.151** / **2.349** | 198, 198 | same 36 | 51.3% / 34.8% / 100% / 0% |
| **d5** | **KMDSDXCJDACRZCADTPW** | 5.5 / 3.0 / 2.5 | 198, 198 | same 36 | 52.5% / 36.5% / 100% / 0% |

How to read the table:
- **Alignment.** Every candidate binds front to front at (0,0), score 5.5, P(bind) 0.557, as sr4
  does. The ?BLU×4 stop test has P(no false stop) 0.9923, as for sr4: the only near-match is
  the real tag. **d4 fails**, because its junk makes a rival site of 3.151.
- **Exact copies.** Each molecule was run alone (`padsr4/run.sh`), so no RNG stream was shared.
  All five are at 99%, which passes the 98% bar.
- **Mutant regions.**
  - Core = sr4's first 48 symbols.
  - Junk = substitutions or deletions in the junk, plus insertions anywhere from the junk's first
    letter up to the tag.
  - Tag = OYH.
  - Every junk mutant stays viable, so the junk is inert.
  - The 33 sr4 "tag" mutants that are viable are its insertions between `}` and `O`; for the
    padded molecules these count as junk.
  - Core robustness matches sr4 to within noise. The padded molecules' higher overall figure
    comes only from the neutral junk.

**Choice: d5 = sr4pad**, `$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}KMDSDXCJDACRZCADTPWOYH`.
- d1, d2, d3 and d5 tie on every measure. d5's core robustness (36.5%) is the closest to sr4's
  36.2%; the differences are well within noise.
- Length 70, edit distance 19 from sr4.
- **Junk positions (0-based) are 48–66**: `KMDSDXCJDACRZCADTPW`, after `%}` (46–47) and before
  `OYH` (67–69). Later analysis can track trimming as loss of these letters.
- **T1 row:** `t1/sr4pad_screen.tsv`, from `screen.py` with sr4 in the same file.
  - sr4pad's viability matches sr4's in every condition × start option, and P(bind) is 0.557
    everywhere.
  - Steps per copy in its plain-viable conditions are 230.2–230.7.
  - sr4's rows reproduce `t1/selfrep2_screen.tsv`'s P(bind) and viability exactly. Only the
    per-seed counts and steps differ (±1 seed, up to 0.6 steps), because that file shared each seed's
    stream across four molecules.
- In `designs/selfrep.txt` as `R sr4pad`.
- **Queued** as the chain's padsr4 founder set (root `t2b2_padsr4`, after S16): `seq_padsr4.txt` and
  `viable_padsr4.txt` (= `viable_sr4.txt`'s 36 conditions).

## I-R level per seed, measured in vitro (15 Dec 2026; `irmap.py`, output `irmap/`)

David's correction before the v3 run: a toggleable pointer is not classified by its starting side.
Each condition's I-R level is measured per seed molecule from a reaction with a copy of itself.

- **Method (`irmap.py`):** `smol-react --self --steptrace --pointers COND`, MAXSTEPS 1001, no
  mutation, RNG seeds 1–5, all 81 conditions. At every executed `=` the trace gives I's side and
  R's side. The level is the majority (I, R) pair over all `=` of the 5 seeds:
  - same/act: I and R on the active (the active's code copies the active);
  - same/pas: both on the partner (the passive's code copies the passive);
  - other/act: I on the active, R on the partner;
  - other/pas: I on the partner, R on the active;
  - none: no `=` in any seed.
- **Unanimous:** in every viable condition of every seed, every `=` of all 5 seeds had the same
  (I, R) pair (majority share 1.000).
- **Files:** `irmap/irmap_<seed>.tsv` (condition, digits, level, n `=`, majority share, seeds
  copying, counts per pair), for orig, sr4, sr4pad, P16, S16, pi1 and simon3. They are deployed to
  `~/gpuruns/tango/irmap/`.
- **Use:** the analysis reads the file given as `IRMAP`. The v3 driver passes irmap_sr4 (sr4),
  irmap_orig (batch 1), irmap_P16, irmap_S16, irmap_sr4pad (padsr4) and irmap_pi1. Without `IRMAP`
  the scripts fall back to the starting-side rule and say so in the report.

**Mapping over each founder's analysed conditions, and where it differs from the starting-side rule:**

| seed | conditions | same/act | other/act | other/pas | same/pas | differs from starting side |
|---|---|---|---|---|---|---|
| orig (batch 1) | 16 T1-viable | 0 | 16 | 0 | 0 | the 8 I1/I2 R2 conditions (^B early: R reads the partner) |
| sr4 | 36 viable | 16 | 8 | 8 | 4 | none (no ^B) |
| sr4pad | 36 viable | 16 | 8 | 8 | 4 | none |
| P16 | 26 viable | 8 | 16 | 0 | 2 | the 8 I1/I2 R2 conditions (I1R2W{1,2}F{1,2}, I2R2W{1,2}F{1,2}): other/act |
| S16 | 28 viable | 16 | 8 | 0 | 4 | I0R2W0F0, I0R2W2F0: same/pas (not other/pas) |
| pi1 | 28 viable | 16 | 8 | 0 | 4 | I0R2W0F0, I0R2W2F0: same/pas |

- In all 81 conditions of the original, each I0R2 condition is same/pas and each I1/I2 R2 condition
  is other/act. Each I0R2 condition copies with I and R both on the passive.
- **Consequence for batch 1:** all 16 analysed conditions are other/act. The I-R factor cannot split
  batch 1, so its I-R tables have one level.
- **S16 and pi1:** in their two viable I0R2 conditions (I0R2W0F0, I0R2W2F0), R reads the passive's
  own strand, the strand whose code is executing.

## T2 batch 1 through the v3 code (15 Dec 2026; complete 23:01 UTC, report step rerun 23:08 UTC)

Same code as sr4 v3 plus one fix found here: batch 1's control has only 12/40 survivors, so no
condition had the 5 seed-matched pairs the Wilcoxon needs (every test cell was empty). The tests now
fall back to a two-sided Mann–Whitney of one condition's survivors against the control's (never
pooled), marked "U". sr4 is unaffected (all its 35 tests had >= 5 pairs). Output `~/gpuruns/tango/
t2an3`, `t2eq3`; reports in `experiments/tango/t2/b1v3/`. In-vitro map irmap_orig: all 16
conditions are other/act, so the I-R factor has one level in batch 1.

Compared with the post-fix v2 (t2an2/t2eq2):
- **Survival:** unchanged (I2R0 F1 > F2: W1 19/40 vs 6/40, McNemar p 0.0024; W2 18/40 vs 5/40,
  p 0.0044; from WORLD3; F1 vs control not significant).
- **Boom control:** still separates the fates, a little weaker with the new fatal rule and quartile
  strata. Fatal booms 509 (60 of 569 extinct worlds without one; 6 "fall", 1 "unresolved" excluded).
  - First booms, CMH by condition × quartile (edges 4489, 7077, 9245): 48 informative strata,
    parasitic rose 377/391 vs 102/152, MH OR 2.57, **p 0.021** (v2: OR 3.5, p 0.008). Cross-family
    rise OR 2.06, p 0.14; non-copier rise OR 3.7, p 0.07.
  - All booms: OR 3.87, p 4e-7 (v2: 4.1, p 2e-7); cross-family OR 3.65, p 5e-6.
  - The contrast sits in the top quartile (peak >= 9245): parasitic rose 40/41 fatal vs 10/49
    survived (descriptive Fisher p 8e-15). Lower quartiles: most survived first booms also rose.
- **Regimes:** R0 network 40, collapsed 7, replicator 1 (v2: 42 network); under the v2 rule 43, so
  3 R0 "networks" lack a family cycle. Control: replicator 7, collapsed 5.
- **Late survivors vs control (per-condition U tests):** each of the 4 testable R0 conditions has
  higher hypercycle/mutual share, cross-family copying, reciprocal family pairs and family cycles,
  and lower self and viable share (all 4/4). Parasitic share differs in only 1/4; novelty above
  the null in 0/4 (R0 a_all − null 4 vs control 15.5, not significant per condition).
- **Formation (net_track, cycle required):** 22/40 networks reach two-family onset (v2: 24/42),
  median 1.05M (v2: 1.22M). Order unchanged: self first 18, cross first 7, together 4.
- **^A bound** is uninformative for batch 1: the late abundant species carry ^A (the seed does not;
  corrected 16 Dec, the first version of this line said the seed did), so the share of late copies
  with ^A on the active is ~1 (median 0.9995; 56/59 toggleable-I worlds > 0.05; all 40 networks
  >= 0.41). In vitro (irmap_orig) I is on the active at every `=` in every condition for the seed;
  whether the evolved species execute with I moved is not known, so the copier attribution of the
  batch-1 networks is unverified (EXECLOG, 16 Dec, is built to measure it).
- **Coverage < 0.5:** 80 of 1420 survivor windows, 5 of 2050 boom windows, 0 death windows.

**sr4 vs batch 1 (both v3):** batch 1's fatal booms show the parasite rise (first-boom CMH
p 0.021); sr4's do not (p 1, 16 fatal first booms). Batch 1's R0 survivors are family networks
(40/48); sr4's R0 survivors are replicators (306/386, 2 networks).

## T2 batch 2, founder sr4: analysis results, v3 (15 Dec 2026; complete 22:47 UTC)

Code: commit 79a3eea (Gemini fix list + in-vitro I-R map `irmap_sr4`; for sr4 the map equals the
starting-side rule). Reports: `experiments/tango/t2b2/sr4/` (v2's moved to `t2b2/sr4/v2/`).
Same 1440 in-scope worlds (36 viable conditions × 40), 1345 alive, 95 extinct. Batch 1 is compared
with its post-fix t2an2 numbers below; batch 1's own v3 rerun (t2an3) is next in the driver.

**Survival by I-R level** (CMH over layout-seed units; every world):

| level | conds | WORLD1 | WORLD3 | all |
|---|---|---|---|---|
| same/act (self-copiers) | 16 | 320/320 | 320/320 | 640/640 |
| same/pas (I0R0) | 4 | 76/80 | 77/80 | 153/160 |
| other/act (I1/I2 R0) | 8 | 102/160 | 131/160 | 233/320 |
| other/pas (I0 R1/R2) | 8 | 159/160 | 160/160 | 319/320 |

- other/act is below every other level: vs same/act p 1e-43, vs other/pas p 3e-23, vs same/pas
  p 2e-9 (OR 8.9).
- Orientation matters, not only the strand: when the passive's code copies the active (other/pas),
  survival is 319/320.
- same/pas loses a few worlds: below same/act (p 1e-6) and other/pas (p 0.004).
- Same vs other strand pooled: 793/800 vs 552/640 (OR 19, p 2e-22), all of it from other/act.
- Within other/act: I1 = I2 (113/160 vs 120/160, p 0.42). WORLD3 > WORLD1 (131 vs 102 of 160,
  p 0.0004), in I1 (p 0.015) and I2 (p 0.017) separately.

**What changed from v2 (and why):**
- **Copier under I0.** Reaction-class shares (self, parasitic) are almost unchanged: the classes
  count copies of each molecule. The copy graph changes: cross-family copy share in I0R1/I0R2
  survivors was about 0 in v2 and is 0.02–0.37 in v3 (median per condition; I0R1W0F2 0.37). In
  net_track, cross_up rises 22 → 86 worlds, the 64 new ones all in other/pas. v2's "self_gone" in
  6 same/pas (I0R0) worlds was an attribution artefact; v3 has 0.
- **Network rule (family cycle).** R0 networks 14 → 2 (I2R0W1F2_WORLD1_RND14,
  I2R0W2F2_WORLD3_RND11; each 2 families, 1 reciprocal pair). The other 12 become collapsed.
  Under v2's rule the copier fix would also have made 73 other/pas worlds "networks"; none has a
  family cycle, so all are collapsed (other/pas: 215 replicator, 104 collapsed). Two-family onset
  (net_track) 22 → 2 worlds (I2R0W1F2_WORLD1_RND14 at 1.70M, I2R0W2F2_WORLD1_RND11 at 1.80M).
- **No dedup.** Late-window medians and survivor counts now use every world (R1 479, R2 480
  instead of 434/443). Medians barely move.
- **Per-condition tests vs control** (seed-matched Wilcoxon) replace the pooled Mann–Whitney.
  Group cells give how many conditions differ significantly. Late parasitic share: higher than
  control in all 8 other/act and all 8 other/pas conditions, in 10 of 12 R0 conditions; lower in
  12 of 15 same/act. Self share: higher than control in 12/15 same/act, lower in 3/8 other/act.
  Cross-family copy share higher in all 16 other-strand conditions. Novelty above the null
  (a_all − null) higher than control in 5/8 other/act and 3/8 other/pas, in no same-strand condition.
- **Fatal booms** (peak within 200k of extinction and no recovery above 50%): 55 fatal booms (v2:
  81, one per extinct world). 40 of 95 extinct worlds have no fatal boom. Excluded booms: 31
  unresolved (never recovered but peaked > 200k before extinction), 12 later booms inside a fatal
  fall. Only 16 fatal booms are the world's first boom (v2: 11).
  - First booms, CMH by condition × peak-size quartile of sr4's booms (edges 10489, 11918, 12201): 10 informative strata,
    parasitic rose 4/16 fatal vs 53/187 survived, MH OR 0.98, p 1 (v2: OR 1.63, p 0.70).
    Non-copier rose OR 3.0, p 0.45.
  - All booms: OR 1.42, p 0.45 (v2: 1.44, p 0.31).
  - **Still no boom control separation in sr4.** Batch 1 (t2an2) separated strongly (first booms
    CMH OR 3.5, p 0.008; all booms p 2e-7) with 384 fatal first booms against sr4's 16, so low
    power remains part of the reading.
- **Coverage < 0.5:** 74 of 26900 survivor windows, 4 of 7676 boom windows, 0 death windows
  excluded.
- **^A bound** (toggleable-I conditions, 440 worlds): share of late copies whose active carries ^A,
  median 0, max 0.20, 3 worlds > 0.05. The copier assumption for I2 (I starts on the active) is
  wrong for at most a small share of copies.

**Not significant / not supported:** boom-control separation (sr4); I1 vs I2; same/act vs
other/pas survival (640/640 vs 319/320). **Significant:** other/act deaths, WORLD3 > WORLD1 within
other/act, same/pas < same/act, higher parasitism and cross-family copying in every other-strand
condition. **Networks:** essentially absent in sr4 (2 of 1345 survivors; batch 1 R0 had 42).

## T2 batch 2, founder sr4: analysis results, v2 (15 Dec 2026; complete 17:04 UTC; corrected after Gemini's review; superseded by v3 above)

Source: the batch-1 analysis, run unchanged with scope = sr4's 36 viable conditions (script.md5:
t2_analysis.py 376360e5, the file before the NULLGZ swap; the swap at 17:05 changed only the nulls
step and the guard). Reports: `experiments/tango/t2b2/sr4/` (report.txt, eq/equiv.txt, net/, pngs,
tables gzipped). 3240 worlds (81 conditions × WORLD1/WORLD3 × 20 seeds), 2M steps.

**Gemini reviewed this section the same evening; David checked its main points.** The survival
counts stand. Several statements below were wrong or overstated and are corrected in place
(marked *corrected*). Three parts of the v2 analysis were defective, and their v2 numbers are
withdrawn:
- the copier attribution under I0;
- the boom control;
- the network regime.

The fixed analysis (v3, next section) reruns sr4 and batch 1.

**Survival** (equiv; every world counted).
- **All 45 non-viable conditions died, 1800 of 1800 worlds**, as T1 predicts.
- **Viable conditions: 1345/1440 alive (93.4%).** Batch 1's seed had 71/640. 24 of the 36 viable
  conditions are 40/40.
- Every death is in an R0 condition (R fixed on the partner), except one I0R1W0F2 world
  (WORLD1, 19/20).
- The R0 conditions:

  | group | alive | by condition |
  |---|---|---|
  | I0R0 | 153/160 | 39, 40, 37, 37 |
  | I1R0 | 113/160 | 26, 33, 27, 27 |
  | I2R0 | 120/160 | 29, 29, 31, 31 |

- I0R0 is 153/160 against 233/320 for I1R0 and I2R0 (Fisher 1.5e-10). I1R0 vs I2R0: p 0.45.
  - *Corrected:* these two tests and the layout tests below were computed by hand; equiv v2 does
    not produce them (v3 does).
  - *Corrected framing:* "I on the partner protects within R0" is misleading. In I0R0, I and R
    are both on strand 0, so the executing molecule copies its own strand: I0R0 is the mirror of
    I1R1, a self-copier, not a protected I1R0. The axis that matters is the I–R relation (v3's
    factor):
    - I and R on the same strand: 640/640 for I1/I2 with R1/R2, 153/160 for I0R0;
    - I on strand 0, R starting on strand 1 (I0R1, I0R2): 319/320;
    - I on the active's strand, R on the partner's (I1/I2 R0): 233/320.

    So copying the other strand does not by itself lower survival. Only the orientation with I on
    the active side and R on the partner side does.
- **Layout.** WORLD3 (slot) beats WORLD1 (box) for I1/I2 R0: 131/160 vs 102/160, Fisher 0.0004
  (I1R0 64/80 vs 49/80, p 0.015; I2R0 67/80 vs 53/80, p 0.017; I0R0 77 vs 76, p 1).
- **Versus the control** (I2R2W2F2, 40/40):
  - every I2R0 condition is lower over both layouts: Fisher 0.0004–0.0024; seed-matched McNemar
    0:11 and 0:9, p 0.001–0.004;
  - *corrected:* by layout, seed-matched McNemar is not significant for I2R0W2F1 in WORLD1 (0:5,
    p 0.0625) or I2R0W1F1 in WORLD3 (0:5, p 0.0625). Unmatched Fisher gives 0.047 in both;
  - the 8 layout tests are uncorrected for multiple testing.
- **F1 vs F2: no difference in I2R0.** 60/80 vs 60/80; per condition 29 vs 29 and 31 vs 31
  (McNemar 9:9, 7:7). The layouts lean opposite ways:
  - WORLD1 29/40 vs 24/40 (14:9, p 0.41);
  - WORLD3 31/40 vs 36/40 (2:7, p 0.18).

  *Corrected:* batch 1's F1 > F2 is not seen with sr4. With two seeds that differ in copying
  mode, speed and binding (confounds below), that is not evidence that the effect is
  "seed-specific".
- **sr4 vs the seed in the same conditions:** control 40/40 vs 12/40 (Fisher 4e-12); I2R0
  120/160 vs 48/160 (6e-16). Confounded (see below).
- **Distinct worlds** (equiv): 1894 of 3240; 53 condition classes; 96 byte-identical duplicates
  in scope.
  - In viable conditions, W1 = W2 only when F1, as in batch 1. Every identical pair has the
    toggle species present.
  - *Corrected:* when worlds diverge depends on the flip:

    | flip | median first difference |
    |---|---|
    | F flips | 6k–13k |
    | W flips without F1 | 5k–22k |
    | W flips with F1 | 207k–802k |
    | I1 vs I2 without F1 | 13.5k–17k |
    | I1 vs I2 with F1 | 114k–509k |
    | I0 vs I1/I2 | at once (1k) |
    | R between partner and own | at once (1k) |
    | R1 vs R2 under I1/I2 | 60k–98k |
    | R1 vs R2 under I0 | 9k |

**Deaths** (95 worlds, R0 median extinction 629k).
- At the midpoint of the fall, R0 deaths are parasitic: cross-family 0.56, same-family 0.06,
  self 0.30.
- *Corrected:*
  - the death table used distinct worlds only, and all 14 R0 duplicates are early deaths;
    dropping them inflated per-condition median t_ext by 56–96% (e.g. I2R0W1F1 546k with all 11
    vs 1.07M with 9);
  - 17 of 80 R0 deaths have no t_up50 (sr4 stays near capacity for long before crashing), so the
    "rose by" fractions are over 63.

**Boom control: withdrawn** (defective in v2). Fatal was the world's last boom anywhere, with no
check that its fall ended in extinction:
- 45/81 "fatal" booms are not the death peak, and 18/81 peaked more than 200k before extinction
  (up to 1.53M);
- 3 of the 11 fatal first booms were survived booms;
- the fixed peak strata put every first boom (P 11.4k–12.3k) into [10000, inf), so there was no
  stratification, and the first-boom trajectory plot was empty.

The numbers (first booms 4/11 vs 247/1321, CMH p 0.70; all booms OR 1.44, p 0.31) mean nothing.
The death table itself still shows a post-peak parasite rise (58/63 by t50). v3 redefines the
fatal boom.

**Survivors' late window (1.5–2M; v2: medians over distinct worlds; pooled Mann-Whitney vs control).**
- *Corrected:*
  - the pooled Mann-Whitney reuses the control's 40 seeds up to 12 times (pseudo-replication);
    v3 tests each condition against the control on seed-matched worlds;
  - the distinct-world dedup dropped 82 R1/R2 survivors, all I1/I2 (e.g. I2R1W2F1 kept 17 of 40).
- R0 (386) vs control (40), descriptive:
  - self 0.60 vs 0.74;
  - parasitic 0.17 vs 0.02;
  - *corrected:* the cross-family and same-family medians (0.02, 0.10) are separate medians and
    do not sum to 0.17;
  - mutual 0.08 vs 0.16; viable share 0.79 vs 0.90.
- *Corrected:* pooling by R hides the I–R structure:

  | group | late parasitic |
  |---|---|
  | I0R0 (self-copier) | 0.00–0.06 |
  | I0R1, I0R2 (copy the other strand) | 0.19–0.22; 0.50 in I0R1W0F2 |
  | I1/I2 R0 | 0.21–0.23 |

  The R1 and R2 medians of about 0 come from 8 same-strand conditions outvoting the 4
  high-parasitism I0 conditions.
- **Copier misattribution under I0 (v2 bug).** The tools credited every copy to the active
  molecule. Under I0 the executing molecule is the passive (`src/reaction.rs`: the code run is
  the one on I's side). So:
  - in I0R1/I0R2, a host copying a parasite was counted as the parasite self-copying
    (I0R1W0F2: cross share 0.00 despite cross-family parasitic reactions of 0.39);
  - in I0R0, self-copying was counted as cross-copying (spurious cross share 0.04, species-level
    reciprocal pairs 10–13).

  The copier-based measures for the 12 I0 conditions are therefore wrong in v2: cross share,
  family network, species SCC and network counts. The reaction classes are not affected.
- **Regimes (v2 rule):** R0 306 replicator / 14 network / 66 collapsed; R1 368/0/66; R2 373/0/70;
  control 31/0/9.
  - *Corrected:* 12 of the 14 "network" worlds have no family cycle (largest family SCC 0, no
    reciprocal family pair). They are one-way host-parasite coexistence:
    - late parasitic 0.52–0.80, nearly all cross-family;
    - mutual about 0 in 9 of 12;
    - self-copiers still 11–33% of molecules.
  - Only 2 of 386 R0 survivors have a family cycle: I2R0W1F2_WORLD1_RND14 and
    I2R0W2F2_WORLD3_RND11 (hypercycle 0.53 and 0.42).
  - v3 requires a cycle for "network".
- **Novelty, descriptive:**
  - R0 above its null in 193/386; control 16/40.
  - *Corrected:* R1 and R2's above-null worlds come mostly from the 8 I0R1/I0R2 conditions
    (19–28 of 40 each; 182 of the 231). The I1/I2 conditions with W1 or F1 give 0–1, and their
    W2F2 conditions 7–16 of 40.
- **Length:** median 43–44 (sr4 is 51).

**Formation** (`net_track`, v2: 1263 distinct surviving worlds).
- 22 worlds reached "two-family onset", including 1 control world. There was no cycle
  requirement; v3 adds one.
- *Corrected:* self_gone appears in 4 of the 14 network worlds, all I2R0W2F2: the 3 "cross
  first" plus I2R0W2F2_WORLD3_RND11 (self_gone 350k, no onset), one of the two worlds with a
  family cycle. It appears in 19 of the 1263 worlds overall.

**Confounds between sr4 and the seed** (Gemini). Comparisons between the two founders are not tests
of one factor:
1. **Copying mode.** The seed copies its partner (its `^B` puts R on the partner). sr4 has no
   `^B` and copies its own strand, so R2 behaves like R1 until a `^B` mutant arises. The control
   I2R2W2F2 is partner-copying for the seed but self-copying for sr4.
2. **Speed and saturation.** 173 vs 231 steps per copy. sr4 fills about 12,000 of the 12,500
   cells on its first boom: few deaths, late extinctions (about 629k vs about 75k), little power
   for boom tests. sr4pad, queued, controls the speed.
3. **Binding.** sr4 binds front to front at (0,0), which changes the viable set (36 vs 16, adding
   I0 and R1) and how mutants and truncated parasites bind.
4. **Mutational load.** 65% of sr4's single mutants are not viable. When I ≠ R, hosts copy such
   mutants and they are classed as same-family parasitic (about 0.09–0.14): load, not evolved
   parasites.
5. **Survivor bias in I1/I2 R0.** WORLD3 survives better, so those survivors are skewed
   56/44 towards WORLD3, and the most parasite-hit worlds are gone.
6. **The pre-registered primary test** (docs/two_to_tango.md: R1 < R0 < R2, Jonckheere-Terpstra
   + Holm) has not been run. sr4 is the first seed viable at all three R levels; qualitatively
   R1 ≈ R2.

**What v2 still supports.**
- Every non-viable condition dies.
- sr4 survives far better than the seed (confounded).
- The I1/I2 R0 orientation lowers survival: vs I0R0 1.5e-10; Gemini's comparison vs I0R1/I0R2,
  319/320, gives Fisher 7.5e-28.
- WORLD3 beats WORLD1 in I1/I2 R0.
- Each I2R0 condition is below the control (pooled over layouts).

Withdrawn, pending v3: the boom control, the regime/network counts, the copier-based measures in
I0 conditions, and the pooled survivor tests.

## Minimal modifications of the original seed (14 Dec 2026; CPU, smol-react only, no arena runs)

Task (David): the smallest change to the original seed replicator
`WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB` that self-copies in as many
POINTERS conditions as possible. The aim is all of Simon's 16 and as many as possible of the 63
(the 81 minus the 18 with I and F fixed on opposite strands), still replicating under standard
rules. Allowed changes:
- edits to the string (Levenshtein distance from the original);
- start options: WEND and FEND (existing), and a new one, marked as such: **ZERO**, where every
  pointer starts at position 0 of its strand (both sides) at binding, before WEND / FEND.

ZERO is prototyped only in the scratch worktree `~/projects/smol-pzero`, branch `pzero-scratch`
(`ChemParams::zero`, `smol-react --zero`). Its default output matches main's smol-react: 24 of 24
runs identical. It is not in main.

Tools:
- `minmod.py`: screens all 81 conditions (T1 rule, seeds 1-20) and gives exact-copy rates;
- `minmod_gen.py`: 640 candidates built from modules;
- `minmod_final.py`: exact-copy rate in every viable condition;
- `robust.py mutants` with `SR_FLAGS=--zero`.

Output is in `experiments/tango/minmod/`; the designs are in `designs/minmod.txt`.

**What limits the 63 (any program that never toggles I):** call the strand holding I the code
strand X, and the other Y.
- A copy must be written at the end of some strand and cut from that same strand at its old end.
  So W and F must be able to meet on one strand.
- That fails when W is fixed on one strand and F on the other: I1W0F1, I2W0F1 and I0W1F0
  (3 conditions each).
- I2F0 (9 conditions): with I toggleable but never toggled, I stays on X, so these behave like
  the excluded I/F-opposite conditions.
- Total: 18 of the 63 are out of reach without a `^A` (I toggle) trick, so **45 is the maximum**.
- With the plain start, two more are out of reach: I0R1W0F0 and I0R1W2F0. There R is fixed on
  Y at the alignment start (16), and only F on Y could move it to 0, but F is fixed on X.
  **Plain maximum: 43.**

**Modules that reach these limits:**
1. **Stop test `?UBO`, repeated k times, then `===`.** `UBO` is the complement of the tag's last 3
   symbols, `HOB`. It is cheaper than `?BLUBO` + `=====` and just as reliable. A false stop one
   symbol early has P = (2/3)^3 per test. The original `?` end test cannot work when R and W are
   on the same strand.
2. **R at 0.** ZERO does this. In plain-start (string-only) designs, `$Z>B` does it: an empty
   search puts F at 0, then R moves to F. The seed has no `M`, as in pi1.
3. **Both strands.**
   - `^D$BLUBO>C` after the first search: F also finds the other strand's end, and W follows it
     there if it may.
   - `%^D%` at the end: cut the code strand, then the other strand. The cut on the strand that
     did not grow does nothing.
   - Together these cover W fixed on the strand opposite to the code, and a toggleable F
     starting off the code strand.
   - With ZERO, `^B` is unnecessary.

**Results** (exact copies over 200 seeds in 1111 and 2222; the same in every viable condition,
since there the conditions run the identical reaction; viable single mutants under 1111, with the
split between the 36-symbol head and the code):

| design | start | edit | len | P(bind) | of 16 | of 63 (= of 81) | exact 1111 / 2222 | steps/copy (1111) | viable mutants: all (head / code) |
|---|---|---|---|---|---|---|---|---|---|
| original seed | plain | 0 | 64 | 0.72 | 8 | 16 | 0 / 200 of 200 | 231 (2222) | 69% (2222) |
| A1 (David's starting point) | ZERO | 10 | 74 | 0.72 | 0 | 0 | 13/20 (1111) | 267 | - |
| A4 (A1 + stop test ×4) | ZERO | 31 | 95 | 0.72 | 16 | 30 | 199 / 199 | 333 | 51% (88 / 29) |
| B4 (A4 + `$Z>B`) | plain | 35 | 99 | 0.72 | 16 | 26 | 197 / 197 | 334 | 51% (92 / 28) |
| **Z16** | ZERO | **16** | 79 | 0.72 | **16** | 30 | 197 / 197 | 289 | 60% (88 / 37) |
| Z16x4 | ZERO | 21 | 84 | 0.72 | 16 | 30 | 198 / 198 | 303 | 58% (88 / 35) |
| Z36 | ZERO | 19 | 83 | 0.72 | 16 | 36 | 194 / 194 | 303 | 63% (88 / 44) |
| **Z45** | ZERO | 27 | 91 | 0.72 | 16 | **45** | 195 / 195 | 338 | 65% (88 / 51) |
| Z45x4 | ZERO | 32 | 96 | 0.72 | 16 | 45 | 199 / 199 | 352 | 63% (88 / 48) |
| **P16** | plain | **20** | 83 | 0.72 | **16** | 26 | 199 / 199 | 288 | 59% (92 / 35) |
| P16x4 | plain | 25 | 88 | 0.72 | 16 | 26 | 199 / 199 | 305 | 57% (92 / 33) |
| **P43** | plain | 31 | 94 | 0.72 | 16 | **43** | 192 / 192 | 331 | 63% (92 / 46) |
| P43x4 | plain | 36 | 99 | 0.72 | 16 | 43 | 197 / 197 | 349 | 61% (92 / 43) |

**Annotation (20 Dec): the "exact 1111 / 2222" column depends on which molecules shared the run.**
`minmod.py exact` writes all the molecules it is given into one file, and smol-react runs their
self-reactions on one RNG stream per seed. So each molecule's count depends on the others in the
file, not on its seed alone. The plain rows above are what you get when the five plain designs run
together (B4, P16, P16x4, P43, P43x4; seeds 1–200, T1 rule): rerun on 20 Dec, both with the build
of the commit that added this table (8264c95) and with the current one, giving 197 / 199 / 199 /
192 / 197 in both conditions. **P16 run alone gives 196 / 196** (seeds 1–200, either build, local
or on aida). That is the figure used for the S16 screen (P16 196/200, S16 193/200, same in 1111 and
2222). The difference is sampling, not a change in P16: 196–199 of 200 are all ≈ 98%. All 4 of
P16's failures alone (seeds 44, 49, 93, 200) come from the `?` label draw: the copy loop's three
`?UBO` stop tests all pass one symbol early (R at 79, reading `YHO`), so the product is 82 symbols
long and lacks the final `B`. Every `$` search succeeds in all 200 seeds. The ZERO rows were not
rechecked: they need the scratch-branch ZERO build. The per-molecule rate (each molecule alone, as
in `padsr4/run.sh`) is the one to quote. `minmod/final.tsv` (P16 = `z.orig.UBO3.one-`, exact
0.970) is P16 alone over seeds 1–100, the same in every viable condition: 97/100, reproduced on
20 Dec.

Sequences (code after the unchanged 36-symbol head `WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE`):
- Z16 `$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB`
- Z36 `$BLUBO^B>C$=?UBO>?UBO>?UBO>$$BLUBO===%^D%}OYHOB`
- Z45 `$BLUBO>C^D$BLUBO>C$=?UBO>?UBO>?UBO>$$BLUBO===%^D%}OYHOB`
- P16 `$Z>B$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB`
- P43 `$Z>B$BLUBO>C^D$BLUBO>C$=?UBO>?UBO>?UBO>$BLUBO===%^D%}OYHOB`
- x4: a fourth `?UBO>`.

**Notes:**
- **WEND / FEND buy almost nothing.**
  - ZERO+WEND reaches 45 at edit 26, against 27 with ZERO alone.
  - Plain+WEND reaches 43, the same as plain alone.
  - FEND never helps (as in T1).
  - ZERO+WEND would let the 3-edit end fix `%^D%` alone reach 39.
- **The binding is unchanged.** P(bind) and the alignment (own 16, partner 0) are the original's:
  the head is untouched. Under ZERO the binding position is irrelevant.
- **ZERO applies in every condition, including 2222.** I starts at 0 and runs the head letters
  as no-ops. It is a chemistry change to discuss with Simon and Susan, not a seed property.
- **Mutational robustness is lower than the original seed's.** Head mutants are mostly neutral,
  and the original's 69% is measured in 2222. Code mutants are 35-51% viable: the extra machinery
  is fragile.
- **The search was over modules, not exhaustive**, so smaller edits may exist. The condition
  limits above are structural, though: 45 (ZERO) and 43 (plain) cannot be beaten without toggling I.

## T2 batch 1: distinct worlds and survival recounted (14 Dec 2026; `t2_equiv.py`, output `~/gpuruns/tango/t2eq`)

Worlds are the same if popdy001.dat, species.tsv and copies.tsv match (matched layout and seed only).
- **3,240 worlds, 1,510 distinct; 52 condition classes** (all 40 matched worlds identical). T1-viable
  conditions: 640 worlds, 491 distinct, 15 classes (only I1R2W1F1 = I1R2W2F1 merges completely);
  survivors at 2M: 71 worlds, 70 distinct. Partly identical viable pairs: I2R2W1F1 ~ I2R2W2F1 39/40,
  I1R0W1F1 ~ I1R0W2F1 36/40, I2R0W1F1 ~ I2R0W2F1 22/40 (diverging at a median 180k), and 1-3/40
  between I1 and I2 versions of the same R, W, F.
- **Why W1 = W2:** W leaves its strand under W2 by an executed `^C`, or by `>C` (move W to F) when F
  is on the partner's strand (POINTERS rule 3); F gets there only if toggleable (F2) or by falling
  back to I's strand after I has toggled. So with F1 only an executed `^C` separates W1 from W2, and
  every identical W pair is F1. `^C`-carrying species appeared in every identical world (carried,
  never executed with an effect); F2 pairs almost never match, and 14/40 of I1R2W1F2 ~ I1R2W2F2
  diverge with no `^C` species born by the first difference (the `>C` route). Carrying is not executing: an
  execution counter would need a rerun.
- **Survival, each distinct world once (Fisher exact, two-sided):**

| contrast | raw | distinct worlds | p (distinct) |
|---|---|---|---|
| I2R0 F1 vs F2 (W pooled) | 37/80 vs 11/80 | 36/58 (0.62) vs 11/80 (0.14) | 5.2e-9 |
| I2R0 F1 vs control I2R2W2F2 | 37/80 vs 12/40 (raw p 0.12) | 36/58 vs 12/40 (0.30) | 0.0022 |
| I2R0 F2 vs control | 11/80 vs 12/40 | 11/80 vs 12/40 | 0.048 |
| I2R0 W1 vs W2 (F pooled) | 25/80 vs 23/80 | same | 0.86 |
| I2R0 (4 conditions) vs control | 48/160 vs 12/40 | 47/138 vs 12/40 | 0.71 |

  Pooling the R0 conditions hides opposite effects: F1 (F fixed on the own strand) survives about
  twice as often as the control, F2 about half as often. Counting duplicates understated this.
- Note: a `--dry` check of the extended launcher on `t2b1` (every run.conf regenerated identically,
  0 batches) appended one line to `t2b1/launch.txt` (16:00:57 UTC).

## T2 batch 2 (14 Dec 2026; David: no start rule needed, sr4 and pi1 work under standard binding)

Separate founder sets, run in this order, each all 81 conditions x WORLD1 (box) + WORLD3 (slot), the same
seeds as batch 1 (RANDSEED 18018 + 1001 (nn - 1)), 2M steps, the paper rules, PHASED 1, normal start
(no WEND/FEND), the same build (`~/smol-main-6bfeaaf`, tag tango-v1), the same 121-copy block with
the seed sequence replaced (`t2_launch.sh` with `SEEDSEQ`; batching by `VIABLE`, the T1 plain-start
viable list, `t2b2/viable_*.txt`):
1. **sr4** `$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH` (51), RND01-20, `~/gpuruns/tango/t2b2_sr4`
   (T1-viable in 36 conditions).
2. **pi1** `RAKEDQWGENXRQDJT$Z>B$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH` (61), RND01-20,
   `~/gpuruns/tango/t2b2_pi1` (T1-viable in 28 with the plain start).
3. **simon3**, Simon's 3-letter original `$$??$$OX$BLU>C$=?BLU>$$BLU===%}OYH` (34; `designs/selfrep.txt`),
   the smaller founder set: RND01-10 (extendable to 20 later, matched; the launcher skips finished worlds),
   `~/gpuruns/tango/t2b2_simon3`. T1: viable nowhere by the 15/20 rule (passes 9-13 of 20 where it
   binds), so all 81 batched as possibly alive (`viable_all.txt`, batches of 160).

## T2 batch 1 analysis results (14 Dec 2026; `t2_analysis.py`, output `~/gpuruns/tango/t2an/report.txt`)

Definitions in the script's docstring. Medians over distinct worlds (149 of the 640 duplicate another
condition's matched world). Reaction classes are in-vitro 2021 classifications of observed productive
pairs (one run each, seed 1, cap 1001), coverage 0.92-0.95 near deaths, 0.70-0.94 in survivors.

**Death run-up** (569 extinct worlds, 421 distinct; groups A I1R0, B R2 with W or F fixed, C I2R0's
extinct, D I2R2W2F2 + I1R2W2F2's extinct):
- A-C alike: extinction at a median 75-78k steps, first-boom peak ~5,000 molecules, 12-14k steps from
  peak to half. Non-copier share 0.09-0.10 at up50, 0.43-0.47 at the peak, 0.77-0.81 at t50,
  0.93-0.94 at t20; parasitic share 0.16-0.18, 0.45-0.50, 0.72-0.76, 0.86-0.88. At t50 the parasitic
  reactions are cross-family 0.69-0.74, same-family 0.02. Parasitic share rose by the peak in
  116/122, 136/158, 79/85; by t50 in all but 1-2.
- D dies later and slower (median 104k; 28k from peak to half) with lower shares at each point;
  parasites rose by the peak in 35/54.
- **Boom control** (first booms only, one per world, peak 4,000-10,000): parasitic share rose by the
  peak in 222/242 fatal vs 34/54 survived first booms (p 6e-7); cross-family 228/242 vs 38/54;
  non-copier 235/242 vs 47/54 (p 0.006). The median trajectories (`boom_trajectories_first.png`)
  are nearly the same up to the peak (parasitic 0.18 -> 0.46 fatal, 0.24 -> 0.39 survived) and part
  after it: at +20k parasitic 0.83 vs 0.55, population 0.23 vs 0.49 of the peak. **Reading:** a
  parasite rise accompanies almost every first boom, fatal or not; it is somewhat more frequent and
  steeper in the fatal ones, but the outcome separates after the peak. The post-peak rise is partly
  the collapse itself (as copiers die, the share left is parasitic), so it is not shown to be the
  cause. All booms (not only first): survived booms are mostly later booms of established worlds
  (higher, starting from ~65% of the peak) and rarely show the rise (68/444).
- Same-family parasitism peaks ~10k before the peak (~0.10-0.13) in fatal and survived first booms
  alike, then falls.

**Surviving worlds** (70 distinct): R0 (I2R0W*F*, 47) vs control I2R2W2F2 (12), late window
1.5-2M, Mann-Whitney two-sided:
- R0 worlds become **mutual-copying networks without self-copiers**: hypercycle share 0.55 vs 0.00
  (p 1e-7), self-replication 0.01 vs 0.32 (p 0.004), late abundant molecules that can copy themselves
  0.01 vs 0.63 (p 5e-4), cross-family copying of abundant species 0.66 vs 0.15, reciprocal copy pairs
  71 vs 4.5, largest strongly connected copy component 28 vs 2. Regimes (L2 rules): R0 network 41,
  replicator 2, collapsed 4; control replicator 6, collapsed 6. Time course: R0 self-replication
  0.35 at 100k -> 0.16 at 500k -> 0 by 1M while hypercycle rises 0.03 -> 0.36 -> 0.55.
- Parasitic share: R0 0.26 (cross-family 0.24, same-family 0.00) vs control 0.20 (0.12 / 0.02);
  the control's falls from 0.50 at 100k to 0.15 at 2M.
- Novelty (a_all, late window): R0 6 vs control 21 (p 0.053); point null 3 vs 6; real minus null 4
  vs 15.5 (p 0.19); above null 34/47 vs 8/12. Median length at 2M 29 vs 24.5 (p 0.08).
- I1R2W2F2 behaves like the control on every measure (11 worlds).
- Length heat maps: `length_heat.png`.

## T2 batch 2: launch log

- 16:09 UTC: chain started sr4 after the analysis's ALLDONE. **Anomaly:** launch.txt has "batch of
  144 (I0R0W0F0_WORLD1_RND01 ..) card 0 status 1 wall 1 s" at 16:09:35, while batch 0 runs normally
  on card 1 and batch 1 on card 0 (queue: batches 0 and 1 claimed once each; one launcher, two
  workers). The failed attempt's stderr was overwritten by the live run (same file name); cause not
  found. File heads of batch-0 worlds are intact (no NUL holes from a truncating second writer).
  Check after the founder set: rerun two batch-0 worlds alone and compare byte-for-byte (deterministic).
- Investigation (14 Dec, afternoon). Was batch 0 launched more than once, and by the chain or by the
  launcher? There was one chain and one launcher (ps, chain log). The queue directory held one claim
  per slot: queue/1 was created at :34.652 and queue/2 at :35.134, so card 0 claimed slot 2 *after*
  its failed attempt. The failed process found popdy001.dat already present and exited (status 1)
  before opening any output, so it wrote nothing. I could not reproduce it: over 10 launches against a fake
  GPU that refuses a world with output gave correct claims every time (ext4, same launcher, same
  queue size). Cause still unknown; most likely the two workers' `mkdir` slot claims raced in a way
  that this filesystem should not allow.
- Hardening (`t2_launch.sh`, installed atomically by `mv` at about 16:55 UTC, so the running sr4
  launcher kept the old file; pi1 and simon3 use the new one; old copy kept as
  `t2_launch.sh.pre14dec`):
  - slot claims are made under `flock` and logged to `claims.txt` (card, slot, pid);
  - every world in a batch is claimed (`mkdir world/.claim`) before the GPU starts; if any is
    already claimed, the batch is skipped ("DUPLICATE CLAIM");
  - a claimed batch that has any world already `done` is skipped ("ALREADY DONE"). Without this, a
    second launcher re-ran finished worlds and moved their output to `interrupted_*`. The first
    collision test caught this: 16 batches were re-run;
  - GPU stdout and stderr now go to `batch_<first>.card<dev>.out/.err`, so a failed attempt's
    stderr is not overwritten.
  - Fake-GPU tests: 4 normal launches gave 18 batches, 0 refused, 0 moved. Two launchers started
    at once on the same root, twice: 18 batches between them, 16 duplicate claims and 2
    "already done" skipped, 0 refused, 0 moved, all 3240 done, no stale claims.
  - Conf generation is unchanged. With the new env vars unset the launcher still regenerates every
    t2b1 run.conf.
- 19:20 UTC: batch 0 finished on card 1, status 0 (wall 11480 s); batch 1 had finished on card 0 at
  18:36 (8838 s). About 2.5 to 4 h per batch per card, so each 20-seed founder set takes about 30 h.
- ~19:40 UTC, **order changed to sr4 → simon3 → pi1** (David: pi1 may be dropped, depending on
  Simon and Susan). The sr4 launcher was not touched. Both waiting scripts were replaced: the
  old chain (pid 1366295) and old analysis (pid 2758421) were killed by pid; old copies were kept
  as `*.pre-reorder`. The new `t2b2_chain.sh` does not relaunch a founder set the log shows as started;
  it waits for that founder's launcher and then logs its end. The old chain's log fd is not
  O_APPEND, so the new chain writes nothing until the old chain's `tail` (pid 2839354) has exited.
  To drop pi1, `touch ~/gpuruns/tango/t2b2_skip_pi1` before simon3 ends; the chain then logs
  "arm pi1 skipped", the analysis skips pi1, and the byte check runs after simon3. The analysis
  logs "arm <arm> analysis complete" per founder. Cosmetic: the "arm end" line's world count also
  counts the `batch_*_WORLD*` log files.
- Watcher: `t2b2_events.sh` (on aida) prints FAIL, CLAIM, CHAIN, ANALYSIS and DEAD events.
  `t2b2_watch.sh` (local) shows only new ones. Claude checks every 15 min and reports at once on a
  failure or a completed founder analysis, plus a daily status. This only runs while the Claude session
  is open.

## T2 batch 1 analysis, revised after Gemini's review (14 Dec 2026; David verified the main points)

Output: `~/gpuruns/tango/t2an2` (report.txt; the old `t2an` is kept), `t2eq2/equiv.txt` (survival),
`t2net/` (family networks, formation tracking, `t2_vs_l2.txt`). No new runs.

- **Survival.** Every world is counted now; the distinct-world dedup was biased, because identical
  W1/W2 pairs are mostly early deaths. Results are per condition and per layout, with Fisher and
  exact McNemar on seed-matched worlds.
  - I2R0 F1 > F2 holds within each condition:
    - W1: 19/40 vs 6/40, Fisher 0.0033, McNemar 15:2, p 0.0024;
    - W2: 18/40 vs 5/40, Fisher 0.0026, McNemar 16:3, p 0.0044.
  - It comes from WORLD3 (11/20 vs 2/20 in both). WORLD1 gives 8/20 vs 4/20 and 7/20 vs 3/20, p ≈ 0.3.
  - F1 vs control is not significant per condition: 19/40 and 18/40 vs 12/40, Fisher 0.17 and 0.25,
    McNemar 0.21 and 0.29.
  - Pooled F1 vs control: 37/80 vs 12/40, Fisher 0.12.
  - **This withdraws the earlier "R0 F1 vs control 36/58 vs 12/40, p 0.002"; it was an artefact of the dedup.**
- **Classifier.**
  - 5 seeds, both directions per seed, counting all products.
  - Mutual requires the observed reaction to replicate.
  - A pair's products are split by the share of seeds giving each class.
  - Shares are normalised by coverage.
  - Regime: replicator if >= 50% of the late abundant molecules belong to self-copiers.
  - Effects:
    - Parasitic shares rise a little everywhere. Death run-up at the peak: 0.50 → 0.61 (A),
      0.45 → 0.55 (B), 0.48 → 0.59 (C), 0.39 → 0.48 (D).
    - Control survivors: self 0.32 → 0.45, parasitic 0.20 → 0.28, so the R0-vs-control parasitic
      difference is gone (0.28 vs 0.28, p 0.35).
    - R0 hypercycle 0.55 → 0.62 (control 0.00).
    - Regimes move by one world each: R0 network 41 → 42, replicator 2 → 1; control replicator
      6 → 7; I1R2W2F2 replicator 8 → 9.
    - Death-analysis conclusions unchanged.
- **Boom control.** One definition now applies to both fates: an extinct world counts as 0 for 50k
  steps after extinction, so its last boom can be confirmed; that last boom is the fatal one.
  - First booms: parasitic share rose by the peak in 367/384 fatal vs 60/107 survived, Fisher p 6e-22.
    Under the old definition it was 362/392 vs 42/99.
  - **The earlier reading ("the rise accompanies almost every first boom") was wrong. The rise
    separates the two fates.**
  - It survives stratification by condition x peak size (CMH):
    - first booms: 34 informative strata, 195/206 vs 56/91, MH OR 3.5, p 0.008;
      cross-family OR 2.8, p 0.05;
    - all booms: OR 4.1, p 2e-7.
  - Contrast is strongest for large peaks (>= 10k: 19/21 vs 5/37) and weakest at 6-8k (69/79 vs 15/19).
  - The rise starts alike in both fates. The fates part after the peak: at +20k, 0.87 (fatal) vs 0.61 (survived).
  - Trajectory plot: an offset is drawn only where >= 80% of the group's booms have a value
    (this removes the early-boom censoring at -30k/-40k).
- **Networks by family** (`net_family.py`):
  - Method: exact copies only (product identical to a reactant), families at 0.25, single time
    points 1.5M/1.75M/2M, median over the three.
  - The old species-level "28-species SCC, 71 reciprocal pairs" in R0 is mostly the members of two
    families copying each other.
  - R0 networks: largest cycle 2 families [2, 3], 39/42 have >= 2, 14/42 have >= 3. It holds
    12.5 species and 55% of molecules; 1 reciprocal family pair [1, 2]; cross-family share of
    exact copies 0.49. Control: no family cycle (0 [0, 0]).
  - L2 networks: **corrected the same day.** The first pass measured L2 at T2's 1.5M-2M steps,
    before the late window of the fine-copy languages. It gave "36/53 with a cycle, none >= 3, none
    in 2100", which is superseded.
    - At L2's own late window (matched generations, copy window scaled to 2% of it), with L2
      re-classified by the same viable-share rule (55 networks): cycle 2 [2, 2].
    - 53/55 have >= 2 families, 1 has 3 (1021 w9), 1 has none (2001 w63).
    - Cross-family share of exact copies 0.79.
    - Details in LANG_PLAN (branch lang), "Networks at the family level".
  - So both are two-family cycles. R0 more often has a third family (14/42 vs 1/55; cycle size
    p 0.0014). Its copying is less cross-family (0.49 vs 0.79, p 7e-10), with half the abundant
    species (180 vs 359).
  - R0 has far less novelty: a_all - null 2.5 vs 31 (p 1e-15; same readout and point null).
- **Formation** (`net_track.py`, L2's 50k-bin rules):
  - L2 (55 networks, viable-share rule): all reach two-family onset (median 1.1M). Self-copying is
    high until the network appears (median 0.48 in the 4 bins before cross_up), then cross takes over
    within a bin: cross first 32, together 12, self first 11. The population dips below half in 10.
  - R0 networks: 24/42 reach onset (median 1.22M), and 13 never pass the 4-bin cross >= 0.5 run.
    Self-copying is usually already gone (median 0.04 before cross_up): self first 18, cross first
    7, together 4. The population hardly dips (1 below half).
  - Self first: R0 18/42 vs L2 11/55, Fisher 0.024.
  - Reading: L2 networks replace a self-copying population. R0 networks form in worlds where
    self-copying has already gone, as R locked on the partner makes self-copy rare. They are the
    same shape (two families) but a different route.

## EXECLOG: execution logging (16 Dec 2026; step 1 after the independent v3 review)

David: record, for every product, whose code I was executing, which strand R read and which W wrote
during the copy instructions that built it, with a "mixed" value. Built as switch `EXECLOG 1`
(docs/switches.md) on the CPU (default and PHASED) and smol-gpu: `exec.tsv`, per (active, passive,
product, code): I R W cut as a/p/m/-, products, placed. "The copy instructions that built it" = the
`=` that read a symbol since the reaction's binding or its previous product; cut = the strand `%`
cut. Rejected with TWOSIDED, STRANDCOPY, LYSIS, VESICLES. The analysis is not changed yet.

Gates (`experiments/tango/execlog/`, logs gate_cpu.log, gate_gpu.log; sr4 in the box layout,
RANDSEED 18018, 200k steps, POINTERS 2222, 2022, 0122, 0022):
- default byte-identical to main 6431777: CPU PHASED 0 and 1 (8 runs), GPU (4), smol-react (5
  invocations incl. --steptrace): all SAME; unit tests pass.
- EXECLOG on changes no other output (checkpoints compared without the x= tokens and the config
  block's EXECLOG / CONFIG-count lines): all 12 SAME. exec.tsv's product total equals copies.tsv's.
- CPU = GPU with it on: every file, exec.tsv and checkpoints included, 4/4 SAME (also the local
  CPU's exec.tsv against aida's GPU).
- resume from the 100k checkpoint: exec.tsv and copies.tsv rows identical (CPU 8/8, GPU 4/4).
- hand-made bound pairs (`mk.py`, pointer state written into a checkpoint): toggled I (^A) ->
  I m R p W a cut a; jump to F after ^D toggles F -> I m R p W a; I0 (0122) -> I p R a W p cut p;
  R toggled mid-copy (^B) -> R m. All PASS on CPU PHASED 0/1 and GPU, CPU = GPU.
- sr4 sanity: 2222 aaaa 99.9%; 2022 apaa 99.99%; 0122 papp 99.7% (the in-vitro levels).

## Measured executors: analysis from exec.tsv, and batch 1 / sr4 survivors remeasured (16 Dec 2026)

David: use the log in the analysis, then measure batch 1's networks retroactively (all 71
survivors resumed 1.5M -> 2M with EXECLOG 1), and 20 sr4 other-strand survivors as a comparison.

Analysis (commit 3d696e0): `net_family.copy_rows` reads exec.tsv when a world has one. The copier
is the molecule on I's strand (a active, p passive). An exact copy is a product equal to the
molecule on R's strand; when R is mixed, it is a product equal to either reactant. Copies with I
mixed (m) or with no copy instruction (-) get no copier: they are left out of the copier shares
and graph edges, and reported as shares. net_family, net_track and t2_analysis.extract_alive use
it, and otherwise fall back to the old rule. Without exec.tsv the outputs are byte-identical to
before (6 worlds, b1 and sr4, I0/I1/I2; `t2x/cmp_noexec.log`).

Resumes (`t2x/t2x_launch.sh`, `t2x_b1.sh`; execlog build, `--set EXECLOG=1`, new directories
`~/gpuruns/tango/t2x/{b1,sr4}`):
- Confirmed first on 3 worlds (2 b1, 1 sr4): copies.tsv and popdy rows after 1.5M are identical to
  the originals; the 2M checkpoint matches, normalised; placed totals in exec.tsv equal those in
  copies.tsv (`t2x/t2x_confirm.log`).
- All 91 worlds: popdy rows after 1.5M are identical to the originals.
- The sr4 set: 10 other/act + 10 other/pas, round-robin over each level's conditions in name order.

Analysis (`t2x_analysis.py`, `t2x/t2x_summary.py`; results in `t2x/results/`): late window
(1.5M, 2M], placed copies of the late abundant species. Family networks are measured at 1.75M and
2M only, because the 1.5M point's 10k window is before the resume. Each measure is computed under
the old rule and measured, from the same rows.

Execution codes (I R W, pooled placed copies, by condition):
| set | cond | I-R | n | main codes | I mixed med / max | I none med | R mixed med |
|---|---|---|---|---|---|---|---|
| b1 | I2R0W1F1 | other/act | 19 | apa .981, --- .016, mpa .002 | .0001 / .034 | .0006 | 0 |
| b1 | I2R0W1F2 | other/act | 6 | apa .814, ppa .131, --- .031, mpa .024 | 0 / .139 | .003 | 0 |
| b1 | I2R0W2F1 | other/act | 18 | apa .974, --- .026 | .0001 / .0005 | .004 | 0 |
| b1 | I2R0W2F2 | other/act | 5 | apa .714, --- .286 | 0 / 0 | .215 | 0 |
| b1 | I1R2W2F2 | other/act | 11 | ama .741, aaa .101, apa .090, --- .057 | 0 / 0 | .002 | .88 |
| b1 | I2R2W2F2 | other/act | 12 | ama .651, mmm .106, aaa .087, mma .082 | .005 / .994 | .0001 | .88 |
| sr4 | I1R0 x4, I2R0 x4 | other/act | 10 | apa ~1.000 (one I2R0W1F2 world: mpa .999) | 0 / .999 | 0 | 0 |
| sr4 | I0R1/I0R2 x8 | other/pas | 10 | pap .85-1.00 (I0R2W0F0: ppp 1.00; I0R2W0F2: pmp .14) | 0 / 0 | 0-.009 | 0 (.14 one) |

- I mixed: b1 median 0; 6/69 worlds above 1% (3 controls I2R2W2F2 at .39, .59, .99; I2R0 worlds
  at .034, .139, .023). sr4: one world, I2R0W1F2_WORLD1_RND01, at .999 (an executed ^A in
  practically every copy). Two b1 worlds (WORLD3_RND17 of I1R2W2F2 and I2R2W2F2) placed no copies
  of their late abundant species.
- So the old rule (the active for toggleable I, the passive under I0) gives the right executor for
  the R0 conditions and for sr4 other/pas: I is on the active's strand in >= 97% of copies in
  every R0 condition except I2R0W1F2 (.81 active, .13 passive).
- New: `---` products, placed products of abundant species with no copy instruction since the
  bind or the previous product. Up to 61% of them in I2R0W2F2 (WORLD1 RND05 .61, RND09 .57, RND15
  .22, WORLD3 RND01 .20). Checked in RND05 (>1.95M): most are product = passive, cut on the
  active's strand, with the active's sequence ending in the passive's whole sequence (569354 =
  ...PYH + 569452 LVW$VT^A>C$=?B>$EBLU>ONYH). The active cuts off a copy carried on its tail,
  written in an earlier reaction. The old rule counted these as copies by the active; measured,
  they have no copier.

Two-family cycles, b1 (old 3-point analysis: family_cycle 41 worlds, network regime 40):
- Cycle at both 1.75M and 2M: 38 rule, 38 measured; at either point: 44 rule, 42 measured.
- The rule and measured results differ at only 2 points: I2R0W2F2_WORLD1_RND05 and RND09 at 2M, a
  cycle under the rule and none measured. Both are `---`-heavy worlds, and neither is one of the 41.
- All 41 original cycle worlds keep the same cycle at both points when measured; the cross share
  changes by a median of .0017.
- net_track bins 1.55M-2M (710): family-cycle bins 407 -> 403, two-family bins 177 -> 190.
  Removing `---` copies raises the cross share in 6 R0 worlds, e.g. I2R0W2F1_WORLD1_RND07: two-family
  bins 4 -> 9.
- So the batch-1 two-family cycles hold with measured executors. The ^A caveat in the batch-1 v3
  section is settled for the late window: ^A is carried but rarely executed (I mixed <= .14 in R0
  worlds).

sr4 comparison (20 other-strand survivors): no family cycle at any point or bin under either
attribution (0/200 bins), as in the sr4 v3 report. The old rule's executor matches the measured
one (cross share changes by at most .008).

## T2 batch 2, founder P16: analysis results, v3 (16 Dec 2026; complete 10:52 UTC)

Same v3 code as sr4 and batch 1 (exploratory, like every T2 founder set; docs/tango_confirmatory.md);
in-vitro map irmap_P16. Reports: `experiments/tango/t2b2/P16/`. The founder set ran 3240 worlds; 1040 are
in scope (26 viable conditions × 40), 810 alive at 2M. 80 of the 2200 non-viable worlds are also
alive and are out of scope.

- **Survival by I–R level** (measured in vitro):
  - same/act 320/320, same/pas 79/80, other/act 411/640.
  - Every death is in R0 (I1R0 and I2R0, other/act). Every R1 and R2 condition is 40/40,
    including the 8 I1/I2 R2 conditions, which are other/act for P16.
  - same/act vs other/act: CMH p 3e-33. same/pas vs other/act: OR 45, p 2e-9.
  - Within other/act, I1 vs I2: 170/320 vs 241/320, OR 0.37, p 2e-8.
  - Layout: WORLD3 vs WORLD1 no difference (other/act 202/320 vs 209/320, Fisher p 0.62).
- **Per R0 condition** (40 each):

  | condition | survivors |
  |---|---|
  | I1R0W1F1 | 4 |
  | I1R0W1F2 | 0 |
  | I1R0W2F1 | 3 |
  | I1R0W2F2 | 3 |
  | I2R0W1F1 | 26 |
  | I2R0W1F2 | 11 |
  | I2R0W2F1 | 26 |
  | I2R0W2F2 | 18 |

  - Each I2R0 condition is below the control I2R2W2F2 (40/40): McNemar p 1e-4 to 4e-9.
  - I2R0 F1 > F2: W1 26 vs 11 (McNemar p 0.006); W2 26 vs 18 (p 0.13); pooled 52/80 vs 29/80
    (p 0.0014).
  - W1 vs W2: no difference (p 0.34).
- **Death:** 230 extinct, all R0, median at 82k steps. At t50 the parasitic share is 0.93,
  cross-family 0.92. Parasitic share rose by the peak in 223/228.
- **Boom control:** 225 fatal booms (5 of 230 extinct worlds without one).
  - First booms, CMH by condition × peak quartile: 9 informative strata; parasitic rose 211/212
    fatal vs 88/95 survived; MH OR inf, **p 0.015**. Cross-family rose: p 0.029. Non-copier rose:
    p 1.
  - All booms: OR 88, p 6e-24.
  - Every fatal boom lies in the lowest peak quartile (< 10,195 molecules), so the contrast comes
    from low peaks only.
- **Regimes:**
  - R0: network 38, replicator 77, collapsed 55. Under the v2 rule (no cycle required): network 45.
  - R1 and R2 replicators, 297/320 and 298/320. Control: replicator 40/40.
  - Networks by condition: I2R0W1F1 12, I2R0W1F2 4, I2R0W2F1 9, I2R0W2F2 11, I1R0W2F2 2.
  - Family cycle: 58 worlds, all R0.
- **Late survivors vs control** (Wilcoxon on seed-matched worlds; R0, 6 testable conditions):
  - self share lower in 6/6 (median 0.06 vs 0.76);
  - mutual + hypercycle higher in 6/6 (0.57 vs 0.05);
  - parasitic lower in 4/6 (0.09 vs 0.17);
  - cross-family copying higher in 4/6;
  - families fewer (1 vs 3);
  - novelty above the null in 16/170 R0 worlds vs 2/40 control.
- **Formation** (net_track, cycle required): 22/170 R0 worlds reach two-family onset, 19 of them
  among the 38 networks. Median onset 1.35M. Order: self first 14, cross first 8, together 8. Self
  share before cross_up: median 0.06.
- **^A bound:** 81 of 401 toggleable-I worlds > 0.05 (median 0, max 0.9999). In batch 1 nearly
  every world carried ^A. P16's seed carries `^B`, not `^A`.
- **Coverage < 0.5:** 1108 of 16200 survivor windows, 175 of 3332 boom windows, 1 of 918 death
  windows.

**P16 vs batch 1 (original seed):**
- **Same:** deaths only in R0; I2R0 F1 > F2; first-boom parasite rise separates fates (batch 1
  p 0.021, P16 p 0.015); R0 survivors form family networks with a cycle (batch 1 40/48, P16
  38/170).
- **Different:**
  - P16 R0 survival is much higher (I2R0: P16 81/160; batch 1 48/160).
  - P16's R1 and R2 conditions are viable and survive at 40/40. Batch 1's control survived 12/40.
  - Most P16 R0 survivors are replicators (77) or collapsed (55), not networks.
  - Network onset is later (1.35M vs 1.05M).
- **sr4** remains the outlier: its fatal booms show no parasite rise (p 1), and it has 2 networks.

## T2 batch 2, founder S16: analysis results, v3 (17 Dec 2026; complete 03:02 UTC)

Same v3 code as the other founders (exploratory; docs/tango_confirmatory.md); in-vitro map irmap_S16.
Reports: `experiments/tango/t2b2/S16/`. The founder set ran 3240 worlds; 1120 are in scope (28 viable
conditions × 40), 829 alive at 2M. 33 of the 2120 non-viable worlds are also alive and are out of scope.

- **Duplicates:** many S16 R0 worlds are byte-identical across conditions. I1R0W1F1, I1R0W2F1,
  I2R0W1F1 and I2R0W2F1 share 34 of 40 worlds. The four F1 R0 conditions are therefore close to one
  condition counted four times. Every world is still counted in every condition (no dedup, 15 Dec
  rule), so tests pooling these conditions overstate the evidence.
- **Survival by I–R level** (measured in vitro):
  - same/act 640/640, same/pas 157/160, other/act 32/320.
  - Deaths: 288 in other/act (all I1/I2 R0) and 3 in same/pas (I0R0W2F0 1, I0R2W2F0 2). Every
    R1 and R2 condition is 40/40; for S16 they are all same/act, including the control I2R2W2F2.
  - same/act vs other/act: CMH by layout p 1e-179. same/pas vs other/act: OR 471, p 4e-89.
  - Within other/act, I1 vs I2: 15/160 vs 17/160, p 0.85 (no difference).
  - Layout: other/act WORLD1 14/160 vs WORLD3 18/160, Fisher p 0.58 (no difference).
- **Per R0 condition** (40 each):

  | condition | survivors |
  |---|---|
  | I1R0W1F1 | 6 |
  | I1R0W1F2 | 1 |
  | I1R0W2F1 | 6 |
  | I1R0W2F2 | 2 |
  | I2R0W1F1 | 6 |
  | I2R0W1F2 | 1 |
  | I2R0W2F1 | 6 |
  | I2R0W2F2 | 4 |

  - Each R0 condition is below the control I2R2W2F2 (40/40): McNemar p 1e-10 to 4e-12.
  - I2R0 F1 vs F2: W1 6 vs 1 (McNemar p 0.13); W2 6 vs 4 (p 0.75); pooled 12 vs 5 discordant
    (p 0.14). **Not significant**; the direction matches P16 and batch 1.
  - W1 vs W2: no difference (p 0.38).
- **Death:** 291 extinct, median at 84k steps. At t50 the parasitic share is 0.91, cross-family
  0.90. Parasitic share rose by the peak in 282/288 R0 deaths.
- **Boom control:** 284 fatal booms (7 of 291 extinct worlds without one).
  - First booms, CMH by condition × peak quartile: 8 informative strata; parasitic rose 269/269
    fatal vs 50/51 survived; MH OR inf, **p 0.039**. Cross-family rose and non-copier rose give the
    same p, because within these strata nearly every survived boom rose too.
  - Four of the 8 strata are the duplicated F1 conditions (identical 30/30 | 10/10), so the same
    worlds count four times and this p overstates the evidence (not recomputed without them).
  - All booms: OR 26, p 8e-20 (booms of one world are not independent).
  - Every fatal boom lies in the lowest peak quartile (< 10,866 molecules).
- **Regimes:**
  - other/act survivors (32): network 15, collapsed 16, replicator 1. Family cycle: 18, all
    other/act. Under the v2 rule (no cycle required): R0 network 17.
  - same/act and same/pas: replicators 590/640 and 144/157, no networks. Control: replicator 36/40.
  - Networks by condition: I1R0W1F1 3, I1R0W2F1 3, I1R0W2F2 1, I2R0W1F1 4, I2R0W2F1 2,
    I2R0W2F2 2 (F1 counts share duplicated worlds).
- **Late survivors vs control** (Wilcoxon on seed-matched worlds; other/act, 4 testable conditions):
  - self share lower in 4/4 (median 0.02 vs 0.75);
  - mutual + hypercycle higher in 4/4 (0.71 vs 0.05), almost all of it hypercycle (0.71);
  - cross-family copy share 0.52 vs 0.00 (higher in 4/4);
  - parasitic: 0.17 vs 0.17 (lower in 1/4);
  - families 2 vs 3;
  - novelty above the null in 8/32 other/act worlds vs 2/40 control.
- **Formation** (net_track, cycle required): 10 R0 world entries reach two-family onset, 8 of them
  networks. They are fewer distinct worlds, because WORLD3 RND11 and RND15 repeat across the
  duplicated F1 conditions. Median onset 1.08M. Order: self first 8, together 2.
- **^A bound:** 5 of 337 toggleable-I worlds > 0.05 (median 0, max 0.70).
- **Coverage < 0.5:** 1068 of 16580 survivor windows, 128 of 3484 boom windows, 0 of 1161 death
  windows.

**S16 vs P16 and batch 1:**
- **Same:**
  - Deaths are (almost) only in R0, which is other/act for S16 (3 same/pas deaths are the exception).
  - The first-boom parasite rise separates fates (batch 1 p 0.021, P16 p 0.015, S16 p 0.039, the
    last weakened by duplicated strata).
  - R0 survivors form family networks with a cycle (15 of 32).
- **Different:**
  - S16 R0 survival is far lower: I2R0 17/160 (P16 81/160, batch 1 48/160).
  - I2R0 F1 > F2 is not significant in S16 (pooled p 0.14; P16 p 0.0014).
  - S16's R2 conditions are same/act (P16's are other/act), and all R1/R2 survive 40/40 as in P16.
  - Among S16's few R0 survivors, networks are the commonest outcome (15/32). In P16 they are a
    minority (38/170).
- **sr4** remains the outlier: its fatal booms show no parasite rise (p 1).

## T2 batch 2, founder padsr4 (sr4pad): analysis results, v3 (17 Dec 2026; complete 20:16 UTC)

Same v3 code as the other founders (exploratory; docs/tango_confirmatory.md); in-vitro map
irmap_sr4pad. It gives the same I-R level per condition as sr4. Reports:
`experiments/tango/t2b2/padsr4/`. The founder is sr4 with 19 inert junk letters, so a copy takes about
231 steps, as for the original seed (sr4: 173). There are 1440 worlds in scope (36 viable
conditions × 40): 1388 alive at 2M and 52 extinct. No non-viable world is alive. 85 worlds are
byte-identical to the matched world of another condition (mostly F1 pairs differing only in W);
they are flagged, not removed.

**Survival by I-R level** (CMH over layout-seed units; every world):

| level | conds | WORLD1 | WORLD3 | all | sr4 (all) |
|---|---|---|---|---|---|
| same/act (self-copiers) | 16 | 320/320 | 320/320 | 640/640 | 640/640 |
| same/pas (I0R0) | 4 | 79/80 | 74/80 | 153/160 | 153/160 |
| other/act (I1/I2 R0) | 8 | 134/160 | 142/160 | 276/320 | 233/320 |
| other/pas (I0 R1/R2) | 8 | 160/160 | 159/160 | 319/320 | 319/320 |

- other/act is still the lowest level: vs same/act p 9e-22, vs other/pas p 2e-11 (OR 0.009),
  vs same/pas p 0.002 (OR 3.4). Same vs other strand pooled: 793/800 vs 595/640 (OR 8.4, p 8e-10).
- same/pas is below same/act (p 1e-6) and below other/pas (p 0.004), as in sr4.
- Within other/act: I1 = I2 (137/160 vs 139/160, p 0.86).
- **Layout: no significant difference.** In other/act, WORLD3 vs WORLD1 is 142 vs 134 of 160
  (p 0.26); I1 p 0.65, I2 p 0.35. sr4's WORLD3 > WORLD1 (p 0.0004) is not repeated.
- **More other/act worlds survive than in sr4:** 276/320 vs 233/320 (Fisher p 3e-5, OR 2.3). The
  rise is in WORLD1 (134 vs 102 of 160, p 7e-5; WORLD3 142 vs 131, p 0.11). The two founders share
  layout-seed units, so the Fisher test, which treats them as independent, is descriptive only.
  Padding the copy time (the only difference) goes with fewer R0 deaths. Why is untested.
- **Per R0 condition** (40 each): I1R0W1F1 34, I1R0W1F2 36, I1R0W2F1 37, I1R0W2F2 30,
  I2R0W1F1 37, I2R0W1F2 35, I2R0W2F1 34, I2R0W2F2 33.
  - I2R0 vs control I2R2W2F2 (40/40), McNemar per condition: W1F1 p 0.25, W1F2 p 0.063, W2F1
    p 0.031, W2F2 p 0.016. Two of four are below 0.05 (uncorrected). The pooled p of 1e-6 reuses
    control worlds and is optimistic.
  - I2R0 F1 vs F2: pooled 71/80 vs 68/80, 9 vs 6 discordant, McNemar p 0.61. **Not
    significant** (sr4 not tested this way; P16 p 0.0014, S16 p 0.14).
  - W1 vs W2 (F pooled): 72/80 vs 67/80, p 0.27.
- **Death:** 52 extinct, median at 0.90M steps (range 0.12M–1.96M): 44 other/act, 7 same/pas, 1
  other/pas. R0 deaths at t50: parasitic share 0.72, cross-family 0.67. Parasitic share rose by
  t50 in 30/32 R0 deaths, but by the peak in only 9/32.
- **Boom control:** 31 fatal booms; 21 of 52 extinct worlds have none (22 unresolved and 3 fall
  booms excluded). Only 9 fatal booms are the world's first.
  - First booms, CMH by condition × peak quartile (edges 10864, 11710, 12052): 8 informative
    strata, parasitic rose 0/9 fatal vs 4/150 survived, MH OR 0, **p 1**. Non-copier rose 4/9 vs
    53/150, OR 2.1, p 0.59.
  - All booms: 19 strata, parasitic rose 10/31 vs 66/981, OR 7.4, p 9e-7; cross-family rose OR
    13, p 4e-11; non-copier OR 2.8, p 0.014. Booms of one world are not independent, so the
    first-boom test is the clean one, and it shows nothing. The power is low: 9 fatal first booms.
- **Regimes** (cycle rule):
  - other/act survivors (276): replicator 247, collapsed 29, **network 0**.
  - padsr4's only network is same/pas, I0R0W2F2_WORLD3_RND03.
  - other/pas: replicator 242, collapsed 77. same/act: replicator 621, collapsed 19. Control:
    replicator 35, collapsed 5.
  - Under the v2 rule (no cycle): other/act network 8, other/pas 51; none has a family cycle.
- **Late survivors vs control** (seed-matched Wilcoxon; 8 testable other/act conditions):
  - self share lower in 8/8 (median 0.59 vs 0.76);
  - parasitic higher in 8/8 (0.19 vs 0.02), mostly same-family (0.14; cross-family 0.04);
  - cross-family copy share higher in 8/8 (0.03 vs 0.00);
  - abundant families higher in 7/8 (3 vs 2);
  - mutual + hypercycle lower in 4/8 (0.10 vs 0.16; hypercycle about 0);
  - novelty a_all − null: no condition higher than control, 1/8 lower. Above the null in 138/276
    other/act worlds vs 21/40 control.
- **Formation** (net_track, cycle required): no world reaches two-family onset (0 of 1388; sr4: 2).
- **^A bound** (459 toggleable-I worlds): median 0, max 0.98, 10 worlds > 0.05 (sr4: max 0.20,
  3 worlds).
- **Coverage < 0.5:** 175 of 27760 survivor windows, 76 of 6546 boom windows, 0 of 188 death
  windows.

**padsr4 vs sr4 and the other founders:**
- **Same as sr4:**
  - Deaths are concentrated in other/act; same/act and other/pas almost all survive.
  - same/pas loses a few worlds.
  - I1 = I2.
  - No boom-control separation on first booms (sr4 p 1, padsr4 p 1).
  - Networks are essentially absent (sr4 2, padsr4 0 in other/act).
  - Every other-strand condition has more parasitism and cross-family copying than the control.
- **Different from sr4:**
  - Fewer other/act deaths (276 vs 233 of 320 survive).
  - WORLD3 > WORLD1 is gone.
  - The all-booms parasite rise separates fates (p 9e-7; sr4 p 0.45). That test is not the clean
    one.
- **Against P16, S16 and batch 1:** padsr4 is, with sr4, the founder whose fatal first booms show no
  parasite rise (batch 1 p 0.021, P16 p 0.015, S16 p 0.039). R0 deaths still show the parasitic
  share rising by t50. The rise comes after the peak, not before it.

**Not significant:** first-boom control; I2R0 F1 vs F2; I1 vs I2; layout within other/act;
I2R0W1F1 and I2R0W1F2 vs control. **Significant:** other/act deaths (vs every other level),
same/pas < same/act, I2R0W2F1 and I2R0W2F2 below control (uncorrected), higher parasitism and
cross-family copying in every other-strand condition, higher other/act survival than sr4
(descriptive).

## T2 batch 2, founder pi1: analysis results, v3 with 36 conditions (18 Dec 2026; rerun complete 20:06 UTC)

This supersedes the 28-condition section below. The rerun (`t2b2_pi1_rerun.sh`) used the same v3 code,
with script md5 unchanged, and `viable_pi1.txt` with 36 conditions: the 28 T1-viable conditions plus the
8 I0 conditions added after the check in "pi1: the 8 T1-non-viable I0 conditions" below. Reports are in
`experiments/tango/t2b2/pi1/`, replacing the 28-condition ones (still in git history). Survival statistics
were computed with a one-off script (Fisher's exact test; worlds treated as independent).

**Scope:** 1440 worlds, 36 conditions × 40. At 2M, 1319 are alive and 121 extinct. The same 53 worlds as
before are byte-identical to the matched world of another condition (flagged, not removed); none involve
the 8 added conditions.

**Survival by I-R level** (every world in scope):

| level | conds | WORLD1 | WORLD3 | all | padsr4 | sr4 |
|---|---|---|---|---|---|---|
| same/act (self-copiers) | 16 | 320/320 | 320/320 | 640/640 | 640/640 | 640/640 |
| same/pas (I0R0, and I0R2 with W0) | 6 (was 4) | 114/120 | 115/120 | 229/240 | 153/160 | 153/160 |
| other/act (I1/I2 R0) | 8 | 113/160 | 100/160 | 213/320 | 276/320 | 233/320 |
| other/pas (I0R1; I0R2 with F2) | 6 (new) | 119/120 | 118/120 | 237/240 | 319/320 | 319/320 |

- The added same/pas conditions are I0R0W1F2 (33/40) and I0R0W2F2 (38/40). The added other/pas conditions
  are I0R1W0F0, I0R1W2F0, I0R1W2F2, I0R2W2F2 (40 each), I0R1W1F2 (39) and I0R2W1F2 (38).
- **Level comparisons** (Fisher; matched worlds treated as independent):
  - other/act is the lowest level: vs same/act p 8e-58; vs same/pas p 1e-18; vs other/pas p 4e-26 (OR 0.025).
  - same/pas vs same/act: 229/240 vs 640/640, p 5e-7 (was p 0.04 with two deaths; 7 of the 11 deaths
    are in the added I0R0W1F2).
  - other/pas vs same/act: 237/240 vs 640/640, p 0.02. other/pas vs same/pas: p 0.054.
- **Within other/act:** unchanged from the 28-condition analysis (same conditions and worlds): I1 = I2;
  no layout effect; every I2R0 condition below control; F1 vs F2 and W1 vs W2 not significant.
- **Death.**
  - 121 extinct: 107 other/act (as before), 11 same/pas (0.89M–1.97M), 3 other/pas (1.05M–1.22M).
  - other/act deaths at t50 are as before: parasitic share 0.86, cross-family 0.83, non-copier molecule
    share 0.83; parasitic share rose by t50 in 81/81 resolvable deaths.
- **Boom control.** 86 fatal booms (77 the world's first); 35 of the 121 extinct worlds have none
  (59 unresolved and 28 fall booms excluded). Peak quartile edges 10649, 11660, 11917.
  - **First booms**, CMH by condition × peak quartile, 21 informative strata: parasitic rose 28/77 fatal
    vs 28/201 survived, MH OR 3.7, **p 2e-4**; cross-family OR 8.9, **p 4e-5**; non-copier OR 2.0, p 0.15.
  - All booms (23 strata): parasitic OR 5.0, p 1e-11; cross-family OR 8.5, p 4e-12; non-copier OR 3.1,
    p 3e-5.
  - So the result stands: the clean first-boom test separates fates (28 conditions: OR 3.6, p 9e-5).
- **Regimes** (cycle rule):
  - other/act: network 51, replicator 14, other (neither rule met) 148, as before.
  - same/act: replicator 630, other 10. same/pas: replicator 157, other 71, network 1.
  - **other/pas: other 218, replicator 19, network 0** (v2 rule: network 4). The replicator rule uses T1's
    self-copy test, which these conditions fail by construction (they replicate through a dimer or a
    truncated copy), so most land in "other" while alive.
- **Late survivors vs control** (seed-matched Wilcoxon, per condition):
  - other/act: unchanged (lower self share, late viable share and length in 8/8; higher mutual +
    hypercycle, cross-family and cross-family copying in 8/8).
  - **other/pas** (6 conditions): lower self share (median 0.00), late viable share (0.00), exact share of
    copies (0.84 vs 1.00) and top species length (50 vs 57) in 6/6; higher nonrep (0.61 vs 0.03) and
    cross-family copy share (0.02 vs 0) in 6/6, cross-family share 5/6. Hypercycle 0.01. Their productive
    reactions are mostly classed non-replicating in vitro; not explained here.
  - **same/pas** (6): lower self share (0.57 vs 0.74), same-family parasitism and length in 6/6; higher
    mutual + hypercycle (0.30 vs 0.04) in 6/6.
  - Novelty above the null: other/pas 123/237, same/pas 73/229, other/act 65/213, control 2/40.
- **Formation** (net_track, cycle required): unchanged. 43 worlds reach two-family onset, all other/act
  (35 of them networks); none in the 8 added conditions.
- **Share of copies whose active carries ^A** (426 toggleable-I worlds): unchanged (the added conditions
  are all I0).
- **Coverage < 0.5:** 1449 of 26380 survivor windows, 210 of 6058 boom windows, 1 of 445 death windows.

**What changed with the 8 conditions:** pi1 now has an other/pas level, and it survives almost completely
(237/240), as in sr4 and padsr4 (319/320 each). same/pas loses more worlds than before (229/240, mostly in
I0R0W1F2). Everything about other/act, the boom control and formation stands.

**Significant:** other/act deaths (vs every level); same/pas < same/act (p 5e-7); other/pas < same/act
(p 0.02, 3 deaths); first-boom parasite and cross-family rises (CMH). **Not significant:** other/pas vs
same/pas (p 0.054); non-copier rise on first booms.

## T2 batch 2, founder pi1: analysis results, v3, 28 conditions (18 Dec 2026; runs ended 05:09 UTC, analysis complete 09:54 UTC; superseded by the 36-condition section above)

This is the last founder set of chain 2. It uses the same v3 code as the other founders (exploratory;
docs/tango_confirmatory.md) and the in-vitro map `irmap_pi1`. Reports are in
`experiments/tango/t2b2/pi1/`. Survival statistics beyond the report were computed with a one-off
script (Fisher's exact test; exact McNemar over layout-seed units).

**Scope:** 1120 worlds, from 28 T1-viable conditions × 40. At 2M, 1011 are alive and 109 extinct.
53 worlds are byte-identical to the matched world of another condition (mostly F1 pairs that
differ only in W, or I1 vs I2). They are flagged, not removed.

**Out of scope but alive: 308 worlds in 8 T1-non-viable conditions.** That is far more than in the
other founders (P16 80, S16 33, padsr4 0, sr4 0). The conditions are all I0, and almost all are fully
alive (followed up in the next section; the 8 were added and the analysis rerun):

| condition | alive of 40 |
|---|---|
| I0R1W0F0, I0R1W2F0, I0R1W2F2, I0R2W2F2 | 40 each |
| I0R1W1F2 | 39 |
| I0R0W2F2, I0R2W1F2 | 38 each |
| I0R0W1F2 | 33 |

They include the I0 R1/R2 conditions, which are the other/pas level in sr4 and padsr4. So pi1 has
no other/pas level in scope, and T1's screen (one seed, short run) missed these conditions.
**Not analysed here.** Bringing them in would need David's call (a VIABLE file change and a
rerun of the analysis).

**Survival by I-R level** (every world):

| level | conds | WORLD1 | WORLD3 | all | padsr4 | sr4 |
|---|---|---|---|---|---|---|
| same/act (self-copiers) | 16 | 320/320 | 320/320 | 640/640 | 640/640 | 640/640 |
| same/pas (I0R0) | 4 | 79/80 | 79/80 | 158/160 | 153/160 | 153/160 |
| other/act (I1/I2 R0) | 8 | 113/160 | 100/160 | 213/320 | 276/320 | 233/320 |
| other/pas (I0 R1/R2) | — | out of scope (see above) | | | 319/320 | 319/320 |

- **Level comparisons.**
  - other/act is again the lowest level: vs same/act p 8e-58; vs same/pas p 2e-19 (OR 0.025).
  - same/pas vs same/act: 158/160 vs 640/640, p 0.04 (two worlds).
  - These Fisher tests treat matched worlds as independent.
- **Within other/act.**
  - I1 = I2: 107/160 vs 106/160, p 1.
  - **Layout: no significant difference.** WORLD3 vs WORLD1 is 100 vs 113 of 160 (p 0.15; I1
    p 0.5, I2 p 0.24).
- **Per R0 condition** (40 each): I1R0W1F1 29, I1R0W1F2 27, I1R0W2F1 27, I1R0W2F2 24, I2R0W1F1 29,
  I2R0W1F2 25, I2R0W2F1 29, I2R0W2F2 23.
  - I2R0 vs control I2R2W2F2 (40/40), exact McNemar per condition:
    - W1F1 p 0.001;
    - W1F2 p 6e-5;
    - W2F1 p 0.001;
    - W2F2 p 2e-5.

    **All four are below control** (uncorrected; each would survive a ×4 Bonferroni).
  - F1 vs F2:
    - I2R0: 58/80 vs 48/80, discordant 22/12, p 0.12;
    - I1R0: 56/80 vs 51/80, p 0.49.

    **Not significant.** F1 is ahead, in the direction of batch 1 and P16.
  - W1 vs W2 (I2R0, F pooled): 54/80 vs 52/80, p 0.84.
  - pi1 has the most other/act deaths of the batch-2 founders. Its 213/320 is below sr4's 233/320 and
    padsr4's 276/320. Not tested: the founders share layout-seed units.
- **Death.**
  - 109 extinct: 107 other/act, 2 same/pas. Median extinction at 0.23M (other/act); the 2
    same/pas deaths come at 1.3M and 1.97M.
  - R0 deaths at t50: parasitic share 0.86, cross-family 0.82, non-copier molecule share 0.83.
  - The parasitic share rose by t50 in 81/81 resolvable R0 deaths, and by the peak in 29/81.
- **Boom control.** There are 84 fatal booms. 25 of the 109 extinct worlds have none (45
  unresolved and 27 fall booms are excluded). 76 fatal booms are the world's first.
  - **First booms**, CMH by condition × peak quartile (edges 11215, 11721, 11925): 20 informative
    strata.
    - Parasitic rose 28/76 fatal vs 26/211 survived: MH OR 3.6, **p 9e-5**.
    - Cross-family rose: OR 8.1, **p 2e-5**.
    - Non-copier rose: OR 1.8, p 0.25.
  - All booms (21 strata): parasitic OR 5.3, p 3e-12; cross-family OR 8.2, p 1e-12; non-copier
    OR 2.9, p 0.0002. Booms of one world are not independent, so the first-boom test is the clean
    one.
  - **Here the clean test separates fates**, as in batch 1 (p 0.021), P16 (p 0.015) and S16
    (p 0.039), and unlike sr4 and padsr4 (both p 1). pi1 has the most power of any founder: 76 fatal
    first booms (padsr4 9).
- **Regimes** (cycle rule):
  - other/act survivors (213): **network 51**, replicator 14, collapsed 148. 65 have a family
    cycle. Under the v2 rule (no cycle): network 89.
  - same/act: replicator 630, collapsed 10.
  - same/pas: replicator 108, collapsed 50.
  - Control: replicator 40/40.
  - No network outside other/act.
- **Late survivors vs control** (seed-matched Wilcoxon; 8 testable other/act conditions).
  - Lower in 8/8:
    - self share (median about 0.01 vs 0.74);
    - same-family parasitism (about 0.05 vs 0.17);
    - late viable share (about 0.02 vs 0.94);
    - top species length (47–50 vs 57).
  - Higher in 8/8:
    - mutual + hypercycle (0.51–0.72 vs 0.04);
    - cross-family share (about 0.11 vs 0.004);
    - cross-family copy share (about 0.42 vs 0);
    - nonrep (about 0.07 vs 0.03).
  - Total parasitic share is higher in only 2/8 (about 0.19 vs 0.18).
  - Novelty a_all − null: higher than control in 7/8, never lower. Above the null in 65/213
    other/act worlds vs 2/40 control.
  - So pi1's R0 survivors are hypercycle-dominated family networks, not replicator-plus-parasite
    worlds.
- **Formation** (net_track, cycle required): 43 R0 worlds reach two-family onset (sr4 2, padsr4
  0), 35 of them networks. Median onset 1.5M. Order: self first 31, cross first 3, together 4,
  no self-loss 5.
- **^A bound** (426 toggleable-I worlds): median 0, max 0.999, 10 worlds > 0.05.
- **Coverage < 0.5:** 1042 of 20220 survivor windows, 183 of 4690 boom windows, 0 of 408 death
  windows.

**pi1 vs the other founders:**
- **Like batch 1, P16 and S16, unlike sr4 and padsr4:**
  - the parasite rise separates fatal from survived first booms;
  - R0 survivors form family networks with a cycle, and some reach two-family onset;
  - every R0 condition is below control.
- **Like all founders:**
  - other/act is the only level with many deaths;
  - same/act always survives;
  - I1 = I2;
  - no layout effect within other/act;
  - higher cross-family copying in every other-strand condition.
- **New:** every I0 condition that T1 called non-viable for pi1, apart from I0R0W1F2 (33/40),
  survives almost completely at 2M. The screen's viability call is wrong for this seed. That
  matters for any statement that sets T1 viability against arena survival.

**Significant:** other/act deaths (vs every level); every I2R0 condition below control;
first-boom parasite and cross-family rises (CMH); more hypercycle and cross-family copying, and
less self-copying, in every other/act condition; same/pas < same/act (p 0.04, two worlds).
**Not significant:** F1 vs F2; I1 vs I2; layout within other/act; W1 vs W2; non-copier rise on first
booms.

### pi1: the 8 T1-non-viable I0 conditions (18 Dec 2026; probe in `t2b2/pi1_nv/`)

The 8 conditions are I0R0W1F2, I0R0W2F2, I0R1W0F0, I0R1W1F2, I0R1W2F0, I0R1W2F2, I0R2W1F2 and
I0R2W2F2. Between them they have 308/320 worlds alive at 2M.

**Checks** (David asked for them before the viable file was changed):

1. **Arena** (`pi1_nv/worlds.py` on copies.tsv, placed products; two worlds per condition, WORLD1
   and WORLD3). This batch has no exec.tsv, so executors come from in vitro (check 3).
   - Exact copies (product = a reactant) are 65–85% of placed products by 10k steps in every F2
     world, and 26–61% in the F0 worlds.
   - At 2M they are 33–98%: the I0R1 F2 worlds 33–67%, most others 64–98%.
   - Late in the run, the dominant reactions are exact self-pairs of evolved pi1 relatives
     (lengths 47–66) or monomer × dimer pairs. Some WORLD3 worlds end with short (3–32)
     cross-copying pairs.
   - **These worlds are replicating.**
2. **T1's screen reaction rerun** (smol-react --self --final, seeds 1–3, the T1 step cap of
   20,000).
   - Same result in every seed: P(bind) 1.000, ends normally (189–213 steps).
   - F2 conditions: no product. I0R1W0F0 and I0R1W2F0: a 53-symbol product.
   - So it is **not the step cap, not the seeds and not binding.** The self-reaction itself never
     makes a released exact copy. That is what T1 tests, and it is not what sustains these worlds.
   - Why, from the step traces (`pi1_nv/trace_self_*.txt`):
     - **F2 conditions** (shown for I0R0W1F2): I runs on the partner (the passive's code). The
       label-less `$` sets F to I's position, so F moves to the partner strand. The copy loop reads
       the partner and writes onto the active's tail (W 61..121). The final `%` cuts the partner at
       its own end (F = 61), so nothing is released. The active is left as a 122-symbol dimer (pi1
       twice).
     - **F0 conditions** (I0R1W0F0, I0R1W2F0): R is locked to the active and `>B` cannot move it
       to F on the partner, so R stays at its start, position 8, past the 8-letter site. The copy
       written on the partner's tail is pi1 without `RAKEDQWG`. The `%` cuts it off as a 53-symbol
       truncation `ENXRQDJT…`.
3. **What sustains the worlds** (in vitro, smol-react --compat --steptrace, `pi1_nv/pairs_*.txt`).
   - **F2: pi1 + dimer.** In dimer × pi1 (pi1 is string1), the dimer's code copies (I on the
     partner): one full pi1 is released, pi1 becomes the dimer, and the old dimer is left as pi1.
     pi1 units go from 3 to 4 per reaction. This is copies.tsv's top early reaction,
     "pi1 × dimer → pi1".
   - **F0: pi1 + its truncation copy each other.**
     - pi1 × truncation gives pi1 (205 steps).
     - truncation × pi1 gives the truncation (190 steps).
     - In both, the passive's code copies the active (other/pas).
     - The truncation cannot copy itself (it runs to the 1001-step cap).
   - `irmap_pi1` (the self-reaction) already puts these conditions at **same/pas** (I0R0W1F2,
     I0R0W2F2) or **other/pas** (the six I0R1/R2). This is the level sr4 and padsr4 have for I0R1/R2.

**Decision (David's rule: add if they are genuinely replicating).** `viable_pi1.txt` now lists 36
conditions; the old 28-condition list is kept as `viable_pi1.v28.txt`. The analysis was rerun with
`t2b2_pi1_rerun.sh`: same v3 code, with script md5 identical to the first run. The first run's
outputs are kept on aida as `t2b2_pi1_{eq,an}.v28` and `t2b2_pi1_eq.v28.log`; its committed reports
were replaced by the rerun's on 18 Dec (36-condition section above; the old ones are in git history).

**Caveat for every founder:** T1's rule (a released exact copy from the self-reaction) misses
replication through a self-made helper. Examples are a dimer that keeps the copy attached, or a
truncated copy that copies back. This could also apply to non-viable conditions of other founders. P16 (80 worlds) and S16 (33) also
have survivors outside scope, which have not been checked this way. sr4 and padsr4 have none.

### P16 and S16: the T1-non-viable survivors (20 Dec 2026; probe in `t2b2/nv_P16S16/`, README there)

This is the pi1 check repeated for P16 (80 worlds in 4 conditions) and S16 (33 in 6), all I0. It was
read-only, and no analysis was rerun.
- **T1's self-reaction** (seeds 1–20, cap 20,000) fails the same way in every seed: P(bind) 0.723,
  ends normally. There are three outcomes:
  - a dimer on the active's tail (F2 with W on the active: P16 I0R0W2F2, S16 I0R0W1F2, I0R0W2F2,
    I0R1W2F2, I0R2W1F2, I0R2W2F2);
  - an in-place overwrite of the partner, because W is fixed on the partner and F is not yet there
    (P16 I0R0W0F2, S16 I0R2W0F2);
  - a 67-symbol truncation (P16 I0R2W0F0, I0R2W2F0).
- **What carries every survivor early** (all 113 classified at ≤ 10k):
  - the dimer helper (pi1's F2 mechanism): 3 P16 + 31 S16 worlds;
  - the truncation pair (pi1's F0 mechanism): 76 P16 worlds;
  - new: a one-step `^` mutant (H→^ at 28 or 7) that toggles F onto the partner and is itself
    T1-viable (19–20/20): 1 P16 + 2 S16 worlds.
- **By 100k**, 15 of 20 sampled worlds are carried by T1-viable self-copiers, mostly with a gained
  `^` or a lost `>B` jump. Five S16 dimer-condition worlds are still helper-carried, and two of them
  still are at 2M.
- **Awaiting David's decision** on the viable lists.

### P16 standard condition: when strand use changes (18 Dec 2026, exploratory; `rmix/p16switch/`)

The founder copies other/act in vitro; the confirmatory survivors copy same/act at 1.5M–2M. Measured from exec.tsv in all
40 P16 `I2R2W2F2` confirmatory worlds (exact copies of abundant species, 10k windows):
- every world switches to same/act between 30k and 70k steps (median 50k; switch = first window after which same/act stays
  ≥ 0.5); pooled same/act 0.004 at 10k, 0.58 at 50k, 0.98 at 100k, ≥ 0.997 from 120k to 2M;
- in every world the top species at 100k has lost the founder's `^B` (`$BLUBO^B>C$=`): `^C` 14, `^` deleted 10, `^`→H 9,
  `^`→I 5, `^`→G 1, `^A` 1;
- in vitro (self, POINTERS 2222, seeds 1–3): founder copies with R on the partner; 38/40 top species with R on their own
  strand; 2 truncated ones make no self-copy in vitro (their worlds copy same/act in the arena).
Not traced: whether `^B` is lost in one step.

## Confirmatory results (16 Dec 2026; docs/tango_confirmatory.md with amendments 1–2)

The analysis ran unchanged from frozen copies, 21:35–22:16 UTC:
- t2_confirm.py md5 ac787951…, as recorded in the doc;
- t2_analysis.py 8e94df6 and net_family.py 3d696e0, both checked by md5;
- `~/gpuruns/tango/t2c_frozen/`: scripts and outputs read-only, md5 lists in `scripts.md5` and
  `outputs.md5`.

All 560 worlds ran with status 0 (`t2c/results/launch.txt`; three mixed-founder batches failed at
load and were rerun by founder). Every survivor's executor is measured from exec.tsv. Outputs are in
`t2c/results/`. A test is decided by its Holm p alone (amendment 2).

| test | A vs B | effect [95% block bootstrap] | p | Holm p | decision |
|---|---|---|---|---|---|
| C1-sr4-a | I2R0W2F2 vs I2R1W2F2, survival 25/40 vs 40/40 | −0.375 [−0.500, −0.250] | 6.1e-5 | 6.1e-4 | confirmed |
| C1-sr4-b | I2R0W2F2 vs I0R1W2F2, 25/40 vs 40/40 | −0.375 [−0.500, −0.250] | 6.1e-5 | 6.1e-4 | confirmed |
| C1-P16-a | I2R0W2F2 vs I2R1W2F2, 13/40 vs 40/40 | −0.675 [−0.825, −0.525] | 1.5e-8 | 2.5e-7 | confirmed |
| C1-S16-a | I2R0W2F2 vs I2R1W2F2, 4/40 vs 40/40 | −0.900 [−0.975, −0.800] | 2.9e-11 | 5.2e-10 | confirmed |
| C2-sr4-a | late parasitic share, 25 vs 40 survivors | +0.324 [0.231, 0.419] | 1e-5 | 1.6e-4 | confirmed |
| C2-sr4-b | late parasitic share, 25 vs 40 | +0.046 [−0.062, 0.155] | 0.38 | 1 | not confirmed |
| C2-P16-a | late parasitic share, 13 vs 38 | +0.002 [−0.049, 0.085] | 0.94 | 1 | not confirmed |
| C2-S16-a | late parasitic share, 4 vs 36 | +0.109 [–] | – | 1 | not testable (4 survivors) |
| C3-orig-self | measured self share, 10 vs 34 | −0.516 [−0.635, −0.394] | 1e-5 | 1.6e-4 | confirmed |
| C3-orig-hyper | measured hypercycle share, 10 vs 34 | +0.230 [0.152, 0.311] | 1e-5 | 1.6e-4 | confirmed |
| C3-sr4-self | 65 vs 40 | −0.319 [−0.376, −0.265] | 1e-5 | 1.6e-4 | confirmed |
| C3-sr4-hyper | 65 vs 40 (every sr4 survivor 0) | 0.000 [0, 0] | 1 | 1 | not confirmed |
| C3-P16-self | 13 vs 40 | −0.888 [−0.987, −0.762] | 1e-5 | 1.6e-4 | confirmed |
| C3-P16-hyper | 13 vs 40 | +0.128 [0.017, 0.258] | 1.4e-4 | 1.1e-3 | confirmed |
| C3-S16-self | 4 vs 40 | −0.645 [–] | – | 1 | not testable (4 survivors) |
| C3-S16-hyper | 4 vs 40 | +0.122 [–] | – | 1 | not testable (4 survivors) |
| C4-orig-sr4 | survival, orig − sr4 (I2R0W2F2, I2R2W2F2) | −0.531 [−0.625, −0.438] | 1e-5 | 1.6e-4 | confirmed |
| C4-P16-S16 | survival, P16 − S16 (I2R0W2F2, I2R1W2F2, I2R2W2F2) | +0.075 [0.017, 0.133] | 0.027 | 0.19 | not confirmed |

Confirmed: 11 of 18. Not testable: 3, all S16 survivor endpoints (S16 I2R0W2F2 had 4/40
survivors). C4-P16-S16's interval excludes 0 but its Holm p is 0.19, so it is not confirmed
(amendment 2).
