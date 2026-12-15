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
- **G4 resume**: PASS after a script fix. First run: only `lives.tsv` differed, in all three arms at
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
  - the old analysis script then logged "analysis complete" for every arm regardless, and a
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
     to 10 finished worlds of the arm). It logs "LOW SPACE" / "SPACE OK" in launch.txt and
     rechecks every 5 min. The watcher reports these as SPACE events.
  4. **sr4 analysis caches** (`t2b2_sr4_an`: nulls 41 GB, extract 1.1 GB, cache_*) are deleted once
     sr4's reports are committed. The truncated last line of cache_pairs_s5.tsv (75 bytes) was
     trimmed before the rerun.
  5. **Second chain** (`t2b2_chain.sh`, log `t2b2_chain2.log`): **P16 → S16 → padsr4 → pi1**, 20
     seeds each, plain start, batched by each arm's plain-start viable list
     (`t2b2/viable_P16.txt` 26 conditions, `viable_S16.txt` 28).
     - simon3 is not rerun (partial, compressed).
     - The failed pi1 folder was renamed `t2b2_pi1.failed15dec` (nothing deleted).
     - padsr4 = **sr4pad** (designed below, "Padded sr4"). The chain waits at that arm until
       `seq_padsr4.txt` and `viable_padsr4.txt` exist in ~/gpuruns/tango; both were written there
       on 15 Dec (copies in `t2b2/`).
     - S16 = P16 without its `^B`, screened first: viable in 16/16 of Simon's and 28/63 (adds
       I0R2W0F0 and I0R2W2F0 to P16's 26), exact copies 193/200 (P16 196/200 in the same run),
       edit 22 from the original.
  6. **Analysis v2** (`t2b2_analysis.sh`, log `t2b2_analysis2.log`): sr4 first, then each arm of
     the second chain. "analysis complete" only when every step exits 0, else "FAILED at <step>".
  7. **The byte check** is its own script (`t2b2_bytecheck.sh`, card 1, beside the chain). It
     compares decompressed contents, since sr4's logs are now gzipped.
- Started 15:05 UTC: chain (P16 first), analysis (sr4), byte check.

### Keeping the disk from filling again (15 Dec 2026, David approved steps 1-4)

**Projection at 16:00 UTC.**
- About 180 GB is still to come from runs: four arms at roughly sr4's 45 GB each, compressed.
- About 170 GB is still to come from analysis, which the chain's guard does not cover: about
  43 GB per arm, 41 GB of it the neutral-drift nulls, which `neutral_null.py` writes uncompressed
  (about 34 MB per surviving world).
- The archive job had brought root's free space to 500 GB by 16:00 (228 GB at 15:10), but that
  would still have left little margin.

**The four steps.**
1. **Nulls gzipped** (`t2_analysis.py nulls`, env `NULLGZ`, default 1).
   - Once a null is made, its popdy001.dat and species.tsv are gzipped in place (fixed gzip
     header time); exact.tsv stays plain because `lang_readouts` reads it plain.
   - `neutral_null.py` is unchanged; its readers already open `.gz`.
   - This takes about 41 GB down to about 7 GB per arm.
2. **Per-arm cleanup.** After an arm's analysis reports are committed, delete that arm's
   `t2b2_<arm>_an/nulls/`, `extract/` and `cache_*` (regenerable), as David's step 4 does for
   sr4. The watcher prompts carry this rule.
3. **Analysis free-space guard** (`t2_analysis.py`, env `MINFREE_GB` 100, `SPACE_POLL` 300 s).
   - `nulls` waits for 100 GB plus 0.05 GB per null to make; it checks once overall and again
     before each null.
   - `run` waits for 100 GB plus 5 GB.
   - Both log "LOW SPACE" and then "SPACE OK" to their step log.
4. **Early warning.** `t2b2_events.sh` emits:
   - DISK when root falls below 250 GB free, once per crossing (state in `.t2b2_disk_low`,
     history in `.t2b2_disk_low.history`), and again when it is back at 270 GB or more;
   - SPACE lines from each arm's analysis logs.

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
- **Queued** as the chain's padsr4 arm (root `t2b2_padsr4`, after S16): `seq_padsr4.txt` and
  `viable_padsr4.txt` (= `viable_sr4.txt`'s 36 conditions).

## T2 batch 2, arm sr4: analysis results (15 Dec 2026; analysis v2, complete 17:04 UTC)

Source: the batch-1 analysis, run unchanged with scope = sr4's 36 viable conditions. Reports are in
`experiments/tango/t2b2/sr4/`: report.txt, eq/equiv.txt, net/, pngs, and the tables gzipped.
3240 worlds (81 conditions × WORLD1/WORLD3 × 20 seeds), 2M steps.

**Survival.**
- **All 45 non-viable conditions died, 1800 of 1800 worlds**, as T1 predicts.
- **Viable conditions: 1345/1440 alive (93%).** Batch 1's seed had 71/640.
- Every death is in an R0 condition (R fixed on the partner), except one: a single I0R1W0F2
  world.
- The R1 and R2 conditions are all 40/40 except I0R1W0F2 (39/40). This includes the control
  I2R2W2F2.
- The R0 conditions:

  | group | alive | by condition |
  |---|---|---|
  | I0R0 | 153/160 | 39, 40, 37, 37 |
  | I1R0 | 113/160 | 26, 33, 27, 27 |
  | I2R0 | 120/160 | 29, 29, 31, 31 |

- **What matters is I, not R0 by itself.** I0R0 is 153/160, against 233/320 for I1R0 and I2R0
  together (Fisher 1.5e-10). I1R0 and I2R0 do not differ (p 0.45).
- **Layout matters in R0.** For I1R0 and I2R0, WORLD3 (slot) beats WORLD1 (box): 131/160 vs
  102/160, Fisher 0.0004.
- **Versus the control** (I2R2W2F2, 40/40), every I2R0 condition is lower:
  - per condition, pooled over both layouts: Fisher 0.0004–0.0024; McNemar 0:11 and 0:9,
    p 0.001–0.004;
  - in WORLD1 alone, significant in all four;
  - in WORLD3, 15–18/20, and significant only for I2R0W1F1 (p 0.047).
- **F1 vs F2: no difference.** I2R0 is 60/80 vs 60/80, and per condition 29 vs 29 and 31 vs 31
  (McNemar 9:9 and 7:7).
  - Batch 1's I2R0 F1 > F2 (p ≈ 0.003, from WORLD3) belonged to the seed. sr4 does not show it.
- **sr4 vs the seed in the same conditions:** control 40/40 vs 12/40 (Fisher 4e-12); I2R0
  120/160 vs 48/160 (6e-16).
- **Distinct worlds** (equiv): 1894 of 3240; 53 condition classes; 96 byte-identical duplicates
  in scope.
  - In viable conditions, W1 = W2 only when F1, as in batch 1. Every identical pair has the
    toggle species present.
  - F, W and I flips diverge early (median first difference 6k–22k).
  - An R flip diverges at once (1k) when it changes R between partner and own, and late
    (60k–98k) for R1 vs R2.

**Deaths** (95 worlds; median extinction 629k in R0).
- At the midpoint of the fall to extinction, R0 deaths are parasitic: cross-family 0.56,
  same-family 0.06, self 0.30.
- The parasitic share rose by the peak in 9/63 worlds and by the midpoint in 58/63.

**Boom control** (one definition for both fates).
- Only 11 of the 95 extinct worlds died at their first boom; most deaths come after later
  booms.
- First booms, parasitic share rose by the peak: fatal 4/11 vs survived 247/1321, Fisher 0.14.
  CMH over 4 informative strata: OR 1.6, p 0.70.
- All booms: CMH over 28 strata, fatal 14/81 vs survived 198/1686, OR 1.44, p 0.31; noncopier
  OR 1.37, p 0.26.
- **Batch 1's result does not replicate with sr4:** the parasite rise does not separate fatal
  from survived booms (batch 1: first booms 367/384 vs 60/107, CMH OR 3.5, p 0.008).
- Power is low (11 fatal first booms). Most of sr4's fatal booms show no parasite rise by the
  peak (67/81).

**Survivors' late window (1.5–2M; medians over distinct worlds; Mann-Whitney vs control).**
- **R0** (386 worlds) differs from the control:
  - self 0.60 vs 0.74 (p 2e-4);
  - parasitic 0.17 vs 0.02 (2e-10), of which cross-family 0.02 and same-family 0.10;
  - mutual 0.08 vs 0.16 (0.005);
  - viable share 0.79 vs 0.90 (0.08);
  - cross-family copy share 0.03 (4e-10);
  - abundant families 2 vs 1 (0.05).
- **R1 and R2** (434 and 443 worlds) look like the control:
  - self 0.73, parasitic about 0, mutual 0.12–0.13;
  - viable share 0.97–1.00, higher than the control's 0.90 (p 0.02 and 0.008).
- **Regimes** (viable-share rule):

  | group | replicator | network | collapsed |
  |---|---|---|---|
  | R0 | 306 | 14 | 66 |
  | R1 | 368 | 0 | 66 |
  | R2 | 373 | 0 | 70 |
  | control | 31 | 0 | 9 |

  - Networks appear only in R0 with I1 or I2: 7 in I2R0W2F2, 2 each in I1R0W1F2 and I2R0W1F2,
    1 each in the other three I1R0 conditions.
  - Batch 1 was the reverse: its R0 survivors were almost all networks (42 of 43) and the
    control had 7 replicators.
- **Family networks:** in all three groups and the control, median reciprocal family pairs and
  largest family cycle are both 0. **The two-family cycles of batch 1 R0 (39/42 worlds) do not
  appear with sr4.** Only the R0 species-level counts are non-zero: median 3 reciprocal species
  pairs, largest SCC 2 species.
- **Novelty:**
  - R0's a_all − null is median 0.5, above the null in 193/386 worlds (control 0.0, 16/40;
    p 0.06).
  - R1 and R2 are above the null in 115/434 and 116/443.
  - In the R1/R2 conditions with W1 or F1, almost no world is above its null (0–1 of 17–40);
    W2F2 conditions give 7–16/40.
  - These are descriptive, not tested.
- **Length:** median 43–44 (sr4 is 51). Copies are trimmed in every group (top species 43–45).

**Formation** (`net_track`, 1263 distinct surviving worlds):
- 22 reach two-family onset: 13 of the 14 R0 networks (median onset about 750k), plus 3
  replicator and 6 collapsed worlds.
- In the networks, self-copying has mostly not gone: self_gone appears in only 3 worlds, all
  "cross first", in I2R0W2F2.

**What is and is not significant.**
- **Significant:**
  - every non-viable condition dies;
  - sr4 survives far better than the seed (control and I2R0);
  - within R0, I0 survives better than I1/I2 (1.5e-10);
  - WORLD3 survives better than WORLD1 in I1/I2 R0 (4e-4);
  - each I2R0 condition is below the control;
  - R0 survivors are more parasitic and less self-copying than the control (2e-10, 2e-4).
- **Not significant:**
  - F1 vs F2 (equal counts);
  - I1R0 vs I2R0;
  - the parasite rise as a marker of fatal booms (p 0.14 first booms, 0.31 all booms; low power);
  - R0 novelty vs control (0.06).
- **Not replicated from batch 1** (those were seed-specific): F1 > F2, the two-family R0
  networks, and the boom-control separation.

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

Separate arms, run in this order, each all 81 conditions x WORLD1 (box) + WORLD3 (slot), the same
seeds as batch 1 (RANDSEED 18018 + 1001 (nn - 1)), 2M steps, the paper rules, PHASED 1, normal start
(no WEND/FEND), the same build (`~/smol-main-6bfeaaf`, tag tango-v1), the same 121-copy block with
the seed sequence replaced (`t2_launch.sh` with `SEEDSEQ`; batching by `VIABLE`, the T1 plain-start
viable list, `t2b2/viable_*.txt`):
1. **sr4** `$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH` (51), RND01-20, `~/gpuruns/tango/t2b2_sr4`
   (T1-viable in 36 conditions).
2. **pi1** `RAKEDQWGENXRQDJT$Z>B$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH` (61), RND01-20,
   `~/gpuruns/tango/t2b2_pi1` (T1-viable in 28 with the plain start).
3. **simon3**, Simon's 3-letter original `$$??$$OX$BLU>C$=?BLU>$$BLU===%}OYH` (34; `designs/selfrep.txt`),
   the smaller arm: RND01-10 (extendable to 20 later, matched; the launcher skips finished worlds),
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
  Check after the arm: rerun two batch-0 worlds alone and compare byte-for-byte (deterministic).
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
  18:36 (8838 s). About 2.5 to 4 h per batch per card, so each 20-seed arm takes about 30 h.
- ~19:40 UTC, **order changed to sr4 → simon3 → pi1** (David: pi1 may be dropped, depending on
  Simon and Susan). The sr4 launcher was not touched. Both waiting scripts were replaced: the
  old chain (pid 1366295) and old analysis (pid 2758421) were killed by pid; old copies were kept
  as `*.pre-reorder`. The new `t2b2_chain.sh` does not relaunch an arm the log shows as started;
  it waits for that arm's launcher and then logs the arm's end. The old chain's log fd is not
  O_APPEND, so the new chain writes nothing until the old chain's `tail` (pid 2839354) has exited.
  To drop pi1, `touch ~/gpuruns/tango/t2b2_skip_pi1` before simon3 ends; the chain then logs
  "arm pi1 skipped", the analysis skips pi1, and the byte check runs after simon3. The analysis
  logs "arm <arm> analysis complete" per arm. Cosmetic: the "arm end" line's world count also
  counts the `batch_*_WORLD*` log files.
- Watcher: `t2b2_events.sh` (on aida) prints FAIL, CLAIM, CHAIN, ANALYSIS and DEAD events.
  `t2b2_watch.sh` (local) shows only new ones. Claude checks every 15 min and reports at once on a
  failure or a completed arm analysis, plus a daily status. This only runs while the Claude session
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
