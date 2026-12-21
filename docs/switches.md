# Config keys of `smol`

Config files use the old Stringmol format: `KEY value` lines, `%` or `#` comments,
`AGENT sequence count Q` followed by `GRIDPOS x y [z]` lines. Every experiment is a switch
that is **off by default**; with all switches off the output is byte-identical to the
baseline (checked after every change by running old and new binaries on the same configs and
comparing `popdy001.dat`, `species.tsv` and `copies.tsv`). The parsed config is copied into
every checkpoint, so a resumed run keeps its switches.

## World and run

| Key | Default | Meaning |
|---|---|---|
| `GRIDX`, `GRIDY` | 125, 100 | Grid size (a torus unless `VERTICAL`) |
| `DEPTH` | 1 | n > 1: n slices of GRIDX x GRIDY side by side (thin 3D slab, 3x3x3 neighbourhood, slices don't wrap); live view stacks the slices |
| `DECAY` | 0.0005 | Chance per step that a molecule (or a bound pair, together) is destroyed |
| `MUTATE` | required | Per copied symbol: indel with this chance, substitution with the same again |
| `MAXLEN` | 2000 | Longest allowed string; a write past it ends the reaction |
| `RANDSEED` | 1 | Seed for the run's random-number generator (Xoshiro256++). Read as an exact integer (before 19 Dec 2026 through an f64, which merged seeds above 2^53; none of ours were) |
| `NSTEPS` | 1,000,000 | Run length; the run also stops on extinction |
| `POPDYEVERY` | 100 | Interval for `popdy001.dat` (step, species, count). This, `SNAPEVERY`, `COPYEVERY` and `CKPTEVERY` must be at least 1 (0 is rejected; it used to panic mid-run) |
| `SNAPEVERY` | 500 | Interval for frames in `grid.snap` (viewer) |
| `COPYEVERY` | 1000 | Interval for aggregated rows in `copies.tsv` |
| `CKPTEVERY`, `KEEPCKPT` | 50,000, 3 | Checkpoint interval and how many to keep |
| `LIVEEVERY` | 0 | Write `live.grid` / `live.json` for the live viewer every N steps |
| `CKPTKEEPEVERY` | 0 | Checkpoints at multiples of N are never deleted (for replays) |
| `EXECLOG` | 0 | 1 = `exec.tsv` (gzipped with `GZIPLOGS`), written with `copies.tsv`: per distinct (active species, passive species, product species, code) since the last flush, the row step, active, passive, product, I, R, W, cut, products, placed products. I, R and W give the strands used by the `=` instructions that read a symbol (the symbol under R not 0) since the reaction's binding or its previous product: whose code I was executing, which strand R read, which strand W wrote, each `a` (the active's strand), `p` (the passive's), `m` (both: it changed during the copy) or `-` (no such `=`). cut: the strand `%` cut the product from (F's side), `a` or `p`. The per-bond state is kept in checkpoints (`x=` on an active's line), so a resumed run continues exactly. Rejected with `TWOSIDED`, `STRANDCOPY`, `LYSIS` and `VESICLES` (products made other than by the active's `%`). Doesn't change any other output (the checkpoints' CONFIG block gains the line). CPU (default and `PHASED`) and `smol-gpu`, byte-identical (16 Dec 2026, after the Tango v3 review) |
| `OFFSPRINGLOG` | 0 | `copies.tsv` gains a 7th column, placed products (column 5 stays all attempts); `lives.tsv` per species and window: step, species, died, mean lifetime, died having made >=1 placed product, placed products made, died having had >=1 placed exact copy, placed exact copies. An exact copy is credited to the template (the partner) if it matches, else to the maker. Doesn't change the run |
| `SPECIESFORGET` | 0 | At each checkpoint forget sequences that are absent from the world and older than the previous checkpoint, to bound memory in long runs. A forgotten sequence that reappears gets a new species id (so `species.tsv` can list a sequence twice). Doesn't change the dynamics. The sweep comes just before the checkpoint is written, and the checkpoint ends with `FORGET cutoff n id...` (the registry's ids below the cutoff), so a resume rebuilds the registry exactly (since 19 Dec 2026; an older checkpoint, or one from `tools/ckpt_edit.py`, which drops the line, restores only the species present). Turn on mid-run with `tools/ckpt_setkey.py` |
| `TRACESEQ`, `TRACEAT`, `TRACEMAX` | off, all cells, 200,000 | Lineage trace: at start or resume, tag the molecules carrying the sequence TRACESEQ (only those in the cells listed in TRACEAT `x,y;x,y`, if given); placed products inherit the tag if they are an exact copy of a tagged parent, or a mutant closer (edit distance) to the tagged parent. `trace.tsv` gets one line per event for tagged molecules, up to TRACEMAX: `tag` (step, slot, born, species, x, y), `bind` (... role A/P, partner slot, born, species, tagged), `end` (... steps bound), `prod` (maker and partner slot/born/species/tagged, product species, exact copy of M(aker)/P(artner)/-, tagged, new slot), `lost` (a product with no room), `die` (... bound at death, age, products made, exact copies). Doesn't change the run |
| `DISTURB_EVERY`, `DISTURB_SIZE`, `DISTURB_MODE`, `DISTURB_UNTIL`, `DISTURB_SEED` | 0 (off), 7, 1, 0, 1 | Disturbance: every DISTURB_EVERY steps (until step DISTURB_UNTIL; 0 = no end) remove every molecule in DISTURB_SIZE^2 cells: one random square patch (MODE 1, clustered) or that many random cells across the world (MODE 2, dispersed). A removed molecule's partner is freed. Cells come from DISTURB_SEED and the step (resume-safe). The log gets `DISTURB to step N: removed K`. Off, outputs are byte-identical to before |

## Baseline rule switches (the old code's behaviour, for comparison)

| Key | Default | Meaning |
|---|---|---|
| `COMPAT_PARTNER` | 0 | 1 = old partner choice: first free neighbour in scan order |
| `ENCOUNTER_TURN` | 0 | 1 = a failed binding attempt also uses up the partner's turn |
| `PARASITEFREE` | 0 | 1 = a product is placed only if it can copy itself: bound to a copy of itself, mutation off, it makes an exact copy within 5000 steps in any of 3 trials (cached per sequence). Other products are discarded and counted as `blocked` in the log. Removes parasites at source; also removes molecules that only copy partners. 2 = only exact copies of such molecules are blocked: mutants that cannot copy themselves are placed (so mutational routes through them stay open) but never multiply. With `PFPROB` q < 1 (mode 2 only), each such exact copy is blocked with probability q (counted as `blocked`; the rest as `pfpassed`), for graded parasite amplification |
| `PFSTRICT` | 0 | With `PARASITEFREE`: the self-copy probe asks for net gain, as Rstringmol's SelfReplicator (reaction_type.R). The self-reaction runs to its end (or the 5000-step cap, where the strings are counted as they stand) and passes only if more than 2 copies of the sequence are among the final active, the final passive and the released products. 0 = any released exact copy passes, even when the reaction destroys the partner: a molecule that cuts its whole partner off (`^%`) releases an "exact copy" without copying anything. `smol-selfcopy --strict` runs the strict probe |
| `COMPAT_DELETION` | 0 | 1 = a deletion during copying also skips the next instruction, as the C++ code does (checked draw-for-draw against it) |
| `QSEARCH` | 0 | 1 = a `?` label test (2+ letters) passes if its label matches anywhere in the strand under the read pointer (best local match, same probability rule), not only at the read pointer: a "password" check on the partner. `smol-react --qsearch` |
| `EXACT_P1` | 0 | 1 = a `$` search or `?` label test with probability 1 always succeeds. With 0, about 1 in 2^25 (33.5 million) of these certain tests fails, as in the C++ code: the draw is rounded to a 32-bit float, so a draw within 2^-25 of 1 becomes exactly 1.0 and fails `draw < 1`. The draw is still taken, so the random sequence is unchanged and a run differs only from the first such failure on. Covers these two tests only, not binding (which has the same rounding). `smol` only; smol-gpu refuses it. `smol-react --exact-p1` |
| `DECAY_INDEPENDENT` | 0 | 1 = partners in a reaction decay separately; a survivor is freed |

## Binding

| Key | Default | Meaning |
|---|---|---|
| `BINDLEN` | 0 | Alignments shorter than n bind in proportion to their length |
| `BIND_T` | 0 | > 0: absolute-score rule P = 1 - exp(-score/T) |

## Reaction mechanics

| Key | Default | Meaning |
|---|---|---|
| `DISPLACE` | 0 | A free molecule may break into a reaction: P = DISPLACE_RATE x P(new) x (1 - P0) x max(0, 1 - copied/DISPLACE_K) |
| `DISPLACE_K`, `DISPLACE_RATE` | 10, 1 | Hardening and overall scale for displacement |
| `DISPLACE_RESTORE` | 0 | On displacement, undo what the abandoned reaction wrote. With `DISPLACE`, checkpoints end with a `DSNAP` block (each bound pair's strands at binding), so a resumed pair can still be restored and its damage counted (since 19 Dec 2026; older checkpoints, and `tools/ckpt_edit.py` output, lack it: pairs bound across such a resume are not restored) |
| `TWOSIDED` | 0 | The passive also runs its own code, one instruction after the active each step |
| `STRANDCOPY` | 0 | `=` builds the copy on a separate nascent strand; the template must be the partner (own-side `=` does nothing); `%` releases the strand (or cuts at F if empty); an unfinished strand is released when the reaction ends |
| `TRANSLATE` | 0 | With STRANDCOPY: when `^C` has toggled W to the partner side, `=` reads two letters and writes their codon-table symbol (opcodes pass through) |
| `TRANSLATE_SEED` | 1 | Seed of the balanced 676 -> 33 codon table (`smol-codon table`) |
| `TRANSLATE_STOP` | 0 | In translate mode a non-letter pair is a stop codon: the reaction ends |
| `POINTERS` | 2222 | Two to Tango (`docs/two_to_tango.md`): four digits for the pointers I R W F, matching the code's side numbers: 0 = fixed on the partner's strand (side 0), 1 = fixed on the executing molecule's own strand (side 1), 2 = toggleable. (Scheme changed 13 Dec 2026, from 1 own / 2 partner / 3 toggleable; a 3 is rejected with a message.) A fixed pointer starts on its side at binding (positions as usual); `^` aimed at it does nothing; `>` moves it to F only if F is on its side; a `$` (no label, or a failed search) that would move a fixed F to the other side leaves F alone; I advances as usual in every case. When a cut destroys a strand (the reaction ends), fixed pointers keep their side. Per world on `smol-gpu`. Not with VESICLES, STRANDCOPY, TRANSLATE, TWOSIDED, DISPLACE. `smol-react --pointers abcd` |
| `LOCK_TOGGLE` | (none) | Another way to write `POINTERS` (Simon's narrowed set): the listed letters of I R W F are fixed on the own strand (1), the others toggleable (2); e.g. `LOCK_TOGGLE IW` = `POINTERS 1212`, `-` = none locked (2222). Error with `POINTERS`, an unknown or repeated letter. Names `L_<letters>`, e.g. `L_IRWF` = I1R1W1F1 |
| `POINTERS_WEND` | 0 | 1 = at binding, a fixed W starts at the end of the strand it is fixed on (one past the last symbol: position = its length, so the first write appends); no effect on a toggleable W. `smol-react --wend` |
| `POINTERS_FEND` | 0 | 1 = at binding, a fixed F starts at the end of the strand it is fixed on (one past the last symbol), as `POINTERS_WEND` for W (Susan's suggestion, status notes 5.3); no effect on a toggleable F; independent of `POINTERS_WEND`. `smol-react --fend` |

## Environment

| Key | Default | Meaning |
|---|---|---|
| `DAMAGE` | 0 | Chance per symbol per step that a symbol is replaced by a random one, any molecule |
| `DAMAGE_SHIELD_BOUND` | 0 | Molecules in a reaction are not damaged |
| `RATE_MIN`, `RATE_MAX` | 1, 1 | Reaction-rate field: a molecule's turn happens with probability rate. Across x (RATE_MIN at x=0, RATE_MAX in the middle column, smooth on the torus), or by height when `VERTICAL`. Decay is unaffected |
| `VERTICAL` | 0 | Side-on world: bottom row is the ground, no wrap in y; copies only go on the ground or on an occupied cell; a removed molecule drops its column by one |
| `SHADE` | 0 | With VERTICAL: rate x s for every molecule stacked above |
| `DECAY_CHEM` | 0 | S > 0: each symbol gets weight S^u (u uniform in -1..1, normalised to mean 1); a molecule decays at DECAY x the mean weight of its symbols; table written to `decay_weights.tsv` |
| `DECAY_CHEM_SEED` | 1 | Seed of that table |

## Update scheme

| Key | Default | Meaning |
|---|---|---|
| `PHASED` | 0 | 1 = phased grid update (spec: `docs/phased_update.md`). Cells are coloured so that same-coloured cells are at least 3 apart on the torus (125x100: 20 colours; 400x300: 12). Each step, the colours come in a random order; in each phase the molecules anchored on that colour act (a free molecule on its own cell, a bound pair on its active member's cell only), each with its own random stream (from one draw of the world RNG per step and the anchor cell). Products, new species ids, removals, log lines and energy sums are applied after each phase in cell order. Differs from the default update in the order of actions and the random draws, so runs are not comparable draw for draw. Rejected with `TWOSIDED`, `DISPLACE`, `VERTICAL`, `DEPTH > 1` and `TRACESEQ`. Validated against the default update (`docs/findings.md` §40): no detectable difference on the pre-registered measures to 2M (30 seeds), and early survival tested on 100 seeds per arm with no detectable difference (alive at 500k: 67/100 vs 59/100, Fisher p = 0.31; the 70 independent seeds 50 vs 51). About 5x faster than the default on 400x300 worlds with `THREADS 8`. Usable for new runs; name the update in each run's results (the `PHASED` line is in `run.conf` and every checkpoint). With the classic chemistry and the B1 chemistry (`CELL_ENERGY`, `LYSIS`, `E_STEP`, `OFFSPRINGLOG`), `smol-gpu` (aida; `docs/tools.md`) runs it on CUDA with byte-identical output, and runs can be resumed across CPU and GPU (findings §42, §46) |
| `THREADS` | 1 | With PHASED 1: threads per phase (0 = all cores). The output is byte-identical for any value. Change it on resume with `smol resume CKPT --set THREADS=8` (`--set` works for any key and is recorded in later checkpoints) |

## Compartments (`smol-gpu` only)

Part B candidate B2a (spec: `docs/b2_vesicles.md`). Built in `smol-gpu` only; `smol` stops with
a message if a config or checkpoint has `VESICLES 1`.

| Key | Default | Meaning |
|---|---|---|
| `VESICLES` | 0 | 1 = molecules live in vesicles instead of grid cells: a torus of `VGRIDX` x `VGRIDY` slots, each empty or holding one vesicle, a well-mixed bag of at most `V_CAP` molecules (`GRIDX`/`GRIDY` are not used). Each step: every vesicle's molecules act once each in a random order (a bound pair when either of them comes up); a free molecule picks its partner uniformly among the other free molecules of its vesicle that have not acted; products go into the same vesicle, or are lost if it is full. Then each occupied vesicle dies whole with probability `V_DECAY`; then every full vesicle divides, in colour phases (the vesicle grid coloured as `PHASED` colours cells, colours in a random order): its bonds are broken, each molecule goes to daughter B with probability 1/2, B goes to a random empty Moore neighbour or, if none is empty, replaces a random neighbour (whose molecules are removed); a vesicle a division replaced or made this step does not divide. A vesicle exists while it holds a molecule. Every draw comes from per-vesicle streams seeded from one world-RNG draw per step. Outputs as usual (`popdy001.dat`, `species.tsv`, `copies.tsv`, `lives.tsv`, checkpoints, the progress line; `grid.snap` and the live view have one pixel per vesicle: its commonest species, bit 31 if any of its molecules is bound), plus `vesicles.tsv` every `COPYEVERY` steps (step, occupied vesicles, molecules, the window's divisions, random deaths, overwrites, products lost to a full vesicle and shuffles; mean, median and maximum molecules per occupied vesicle; with `V_BREAK` or `V_MIGRATE`, then breaks, migration events, swaps and skips) and `vesmembers.tsv.gz` at every checkpoint (per occupied vesicle: step, index, x, y, its molecules' species ids). Checkpoints store the molecules on a (`VGRIDX` x `V_CAP`) x `VGRIDY` grid: molecule k of vesicle (x, y) at (x * `V_CAP` + k, y). Rejected with `CELL_ENERGY`, `PHASED`, `STRANDCOPY`, `TRANSLATE`, `TWOSIDED`, `DISPLACE`, `VERTICAL`, `DEPTH > 1`, `PARASITEFREE`, `COMPAT_PARTNER`, `ENCOUNTER_TURN`, `RATE_MIN`/`RATE_MAX`, `DAMAGE`, `DISTURB_EVERY` and `TRACESEQ`; `OFFSPRINGLOG`, `SPECIESFORGET` and `GZIPLOGS` work |
| `VGRIDX`, `VGRIDY` | 20, 20 | The vesicle grid (at least 3 x 3) |
| `V_CAP` | 40 | Molecules per vesicle (2 to 64); a vesicle that reaches it divides |
| `V_DECAY` | 0.0002 | Chance per step that an occupied vesicle dies (all its molecules removed) |
| `V_SHUFFLE` | 0 | N > 0 (control): every N steps, after the divisions, all bonds are broken and the molecules are permuted at random over the occupied vesicles' places, so every vesicle keeps its count but not its community (seeded by an extra world-RNG draw on those steps). Note that it breaks every reaction in progress: an N shorter than a copy cycle stops replication |
| `V_BREAK` | 0 | N > 0 (diagnostic, spec section 7): every N steps, after the divisions, every bond is released (as `V_SHUFFLE` does) and nothing moves. Draws nothing from the world RNG |
| `V_MIGRATE` | 0 | N > 0 (control, spec section 7): every N steps, after the divisions, migration by swaps. A unit is a free molecule or a bound pair (moved together, bond and reaction state intact); units are taken in cell order (vesicle, then sub-slot of the free or active molecule), each chosen with probability `V_MIGRATE_FRAC`; each chosen unit, in that order, picks a uniformly random other occupied vesicle and swaps with a uniformly random unit of the same size there (free with free, pair with pair; the active molecule goes to the active's cell), up to 10 tries, then it is skipped. Every vesicle keeps its count. The draws come from a stream seeded by one world-RNG draw on those steps (none when `V_MIGRATE_FRAC` is 0, so that run is the run without migration). `V_SHUFFLE`, `V_BREAK` and `V_MIGRATE` are mutually exclusive |
| `V_MIGRATE_FRAC` | 1.0 | m, the fraction of units chosen at each `V_MIGRATE` event (0 to 1) |
| `V_MEMBERS_EVERY` | 0 | N > 0: `vesmembers.tsv.gz` also every N steps (0: at checkpoints only) |
| `V_DIVLOG` | 0 | 1 = `divlog.tsv.gz`: every vesicle death (`step D v`) and division (`step B phase v u over`: colour phase, the dividing vesicle, daughter B's vesicle or -1 if B was empty, 1 if B replaced an occupied vesicle), in the order they happen; one gzip member per drain. Used by the Stage 1 knockouts (`experiments/b2/knockout.py`). Doesn't change the run. Also: `smol-gpu knockout CKPT OUTDIR CELLS` removes the molecules on the listed cells (lines `x y`), freeing their partners, and writes the checkpoint; `smol-selfcopy [--strict] CONF < seqs` runs the PARASITEFREE self-copy probe (`--strict`: the `PFSTRICT` probe) |
| `V_DECAY_CHEM` | 0 | B2b (spec `docs/b2b_durability.md`; smol-gpu only, needs `VESICLES 1`): S >= 1 makes a vesicle's death probability `V_DECAY` x w_v / w_seed (capped at 1). w_v is the mean of its molecules' weights after the reactions; a molecule's weight is the mean symbol weight of its strand in the table `symbols::decay_weights(S, V_DECAY_CHEM_SEED)` (weight S^u, u uniform in -1..1, normalised to mean 1: low = tough), or its knockout filler's override; w_seed is the first `AGENT`'s weight, so a pure-seed vesicle dies at exactly `V_DECAY`. Molecule decay is not weighted. Writes `decay_weights.tsv` (the table and w_seed); `vesicles.tsv` gains `w_mean`, `w_p10`, `w_p90` (over occupied vesicles, at the last death roll); `V_DEBUG` adds the death rolls (record 13: w, donor, probability, died) and `W1` lines (every molecule's strand and override after the reactions). Knockout fillers: `smol-gpu knockout ... --filler SEQ --filler-weight W|keep` (a fixed weight, or the replaced molecule's; stored per molecule, checkpointed as `w=<f32 bits>`) |
| `V_DECAY_CHEM_SEED` | 1 | The weight table's seed |
| `V_DECAY_CHEM_DECOUPLE` | 0 | 1 = control: each occupied vesicle's death probability uses the w of a uniformly random other occupied vesicle (drawn from its own death stream after the roll), so the world's death rates are as coupled but a vesicle's contents do not affect its own survival |
| `V_SEED`, `V_SEED_N` | 9, 20 | Start: `V_SEED_N` copies of the `AGENT` sequence (several `AGENT`s: in turn) in each of `V_SEED` vesicles, a block at the centre of the grid (`GRIDPOS` lines are ignored) |
| `V_DEBUG` | 0 | 1 = gate V3's logs, every step (drains every step: slow; for short runs): `vdebug.tsv.gz` (membership after the reactions and at the end of the step, and every product, death, division and shuffle) and `vdebug_partner.tsv` (partner choices: eligible molecules, rank of the chosen one); with `V_BREAK` and `V_MIGRATE`, their events and every chosen unit's swap, and a hash of each bound molecule's reaction state. Read by `experiments/b2/check_invariants.py`. Doesn't change the run |

## Language (`smol` and `smol-gpu`; docs/language_search.md)

A family of 3 x 2 x 3 x 2 = 36 instruction-set variants; classic Stringmol is `L_COPY 1`,
`L_ARGS 0`, `L_LABEL 1`, `L_ORDER 0` (code 1010). Classic grid only (CPU default and `PHASED`,
smol-gpu): any non-classic value is refused with `VESICLES 1`, `STRANDCOPY`, `TRANSLATE`,
`TWOSIDED`, `DISPLACE` and `QSEARCH` (and `L_COPY 0` with `CELL_ENERGY`). A smol-gpu batch must
share one language. `smol-react --lang CAKO` and `smol-screen` (L1 screen) take a language code;
`tools/langc.py` compiles a classic replicator into any language.

| Key | Default | Meaning |
|---|---|---|
| `L_COPY` | 1 | 0 coarse: `=` copies R to W symbol by symbol in one instruction (each symbol with classic mutation draws) until R reaches the end of the template as it was when the instruction started (so a copy onto its own strand cannot run away) (I advances, the reaction goes on) or W or R reaches MAXLEN (the reaction ends). 2 fine (York's granular copy): `=` writes R's symbol at W and advances nothing; `+X` advances one pointer by one (A = I, B = R, C = W, else F; `+A` skips a symbol), never past MAXLEN. Mutation on fine `=`: substitution writes a neighbour; insertion writes R's symbol, advances W and writes a random symbol there; deletion advances R and writes the symbol now under R (no gap; York's version leaves one). `+` is a 34th symbol, self-complementary, between W and X in the circular order (`ABC$DEF%GH^IJK?LMN}OPQ>RST=UVW+XYZ`); the similarity table is generated by the rule that reproduces the classic table exactly (diagonal 1 for letters, 0.5 for opcodes, else -0.12133 x circular distance rounded to 3 decimals; distance 17 = -2.063; indel -1.333). Insertions draw from 34 symbols |
| `L_ARGS` | 0 | 1 blocks: the argument letter's block picks the target of `^X`, `>X`, `+X`: A-F I, G-M R, N-S W, T-Z F (`>`: F means I). A non-letter argument keeps the classic default (I for `>`, F for `^`, `+`) |
| `L_LABEL` | 1 | x = clamp(alignment score / label length, 0, 1). 0 strict: `$` succeeds with probability x^3, `?` (2+ letters) with x^(2 len). 2 graded: `$` with x, `?` with x^(len/2). Powers by repeated multiplication (odd len/2: times sqrt x), identical on CPU and GPU |
| `L_ORDER` | 0 | 1 grouped: mutation neighbours from the circular order `$%^?}>=` (`+`) then `A`-`Z`; complements, scores and binding unchanged. The two neighbours are ordered by table index before the coin flip, as classic |

## Specified but not built

From the specification document: `COMPCOPY` (copy writes the complement), `LENDECAY`
(length-dependent decay), `DIFFUSE` (molecules move), `MAXRXN` (reaction step limit),
`SOUP` (start from random strings).
