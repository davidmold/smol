"""Page 8: Definitions. Every measure and term in one place, each with its source. Anchors: one id per
term (definitions.html#<id>), so other pages can link to a definition. Text is taken from the
sources named in each entry; where a source's wording is condensed, the rule is unchanged."""
import html

def groups(B):
    lv = "".join(f"<li><b>{l}</b>: {html.escape(B.LEVEL_TEXT[l])}</li>" for l in B.LEVELS)
    return [
        ("Design", [
            ("condition", "Condition (POINTERS)",
             "Four digits for I, R, W and F, written <code>I<i>i</i>R<i>r</i>W<i>w</i>F<i>f</i></code>: <b>0</b> = the pointer is "
             "fixed on the partner's strand (side 0), <b>1</b> = fixed on its own strand (side 1), <b>2</b> = toggleable, as in "
             "standard Stringmol. 3<sup>4</sup> = 81 conditions. A fixed pointer ignores <code>^</code> toggles and every other "
             "instruction that would move it to the other side; positions still move as usual. <code>I2R2W2F2</code> is the "
             "standard chemistry. (The digits were 1 own / 2 partner / 3 toggleable before 13 Dec 2026; every name in the report "
             "uses the new scheme.)",
             "TANGO_PLAN.md, T0 (digit scheme changed 13 Dec 2026, Susan)"),
            ("standard", "Standard condition",
             "<code>I2R2W2F2</code>: every pointer toggleable, i.e. the unmodified chemistry. Called “the control” in the "
             "exploratory per-founder reports and “standard” in the confirmatory contrasts.",
             "docs/tango_confirmatory.md, Founders and their I–R levels"),
            ("sides", "Side 1 and side 0",
             "Of a bound pair, <b>side 1</b> is the molecule whose alignment starts later (on a tie at 0, the initiator). "
             "Execution starts at the alignment start on side 1, and every pointer starts on side 1's strand "
             "(a pointer fixed on the partner starts on side 0). The other molecule is <b>side 0</b>, also “the "
             "partner”. Mnemonic: 1 = Initial, 0 = Other; toggling a pointer's side is a boolean not. "
             "In earlier work these were the ‘active’ and ‘passive’ strings, because the founder replicator was designed so "
             "that the active string executed and wrote while the passive string was only read; that was dropped for "
             "‘string1’ and ‘string2’ once it was clear that, after many mutations, the passive string was often executed and "
             "the active one often read. The data codes keep the old letters: <b>a</b> / <b>p</b> in exec.tsv, "
             "<b>act</b> / <b>pas</b> in the I–R levels and rmix classes.",
             "Stringmol chemistry (smol spec); TANGO_PLAN.md, T0"),
            ("founder", "Founder",
             "The molecule a world is seeded with: a block of 121 copies at the start. Founders: orig (the original seed), "
             "P16, S16, sr4, sr4pad, pi1, simon3 (sequences on the Overview).",
             "TANGO_PLAN.md, T2 batch 1 and batch 2; Overview"),
            ("layouts", "Layouts",
             f"<b>{B.LAYOUT_LABEL['W1']}</b> (“box”: a 125 × 100 torus, the 121 copies as an 11 × 11 block) and "
             f"<b>{B.LAYOUT_LABEL['W3']}</b> (“slot”: a 250 × 50 torus, a block of 121). Both have 12,500 cells. The GPU paper's "
             "third layout (100 × 125, 51 seeds in random pairs) is not used in T2.",
             "TANGO_PLAN.md, T2 batch 1; docs/gpu_paper.md; docs/two_to_tango.md §5"),
            ("seeds", "Seeds",
             "Batches 1 and 2: RND01–20, RANDSEED = 18018 + 1001·(n − 1), the same in every condition and both layouts. "
             "Confirmatory runs: fresh seeds RANDSEED = B + 1001·k with B = 100003 (orig, k = 0..39), 200003 (sr4), "
             "300003 (P16), 400003 (S16) (k = 0..19). Runs are deterministic from RANDSEED.",
             "TANGO_PLAN.md, T2 batch 1; docs/tango_confirmatory.md, Design"),
            ("seed-block", "Seed block",
             "(founder, layout, seed) in the confirmatory runs: the founder's 2–4 conditions run with that seed in that layout. "
             "C1 compares conditions within blocks; the bootstrap intervals resample whole blocks.",
             "docs/tango_confirmatory.md, Design"),
            ("founder-set", "Founder set",
             "One founder's 3,240-world set in batch 2 (81 conditions × 2 layouts × 20 seeds), analysed separately: sr4, P16, S16, "
             "padsr4 (= sr4pad), pi1; simon3 partial. Batch 1 is the orig set. Earlier versions of this report called these “arms”.",
             "TANGO_PLAN.md, T2 batch 2"),
            ("t1-viable", "T1 viability",
             "The screen before the arena runs: the founder's reaction with a copy of itself (<code>smol-react --self "
             "--pointers COND</code>, seeds 1–20, MAXSTEPS 20000, mutation off, plain start). A seed passes if P(bind) &gt; 0, "
             "the reaction ends, an exact copy is made and at least 3 exact molecules come out (net gain). "
             "<b>Viable</b> = passes in at least 15 of 20 seeds. Each founder's analysis is scoped to its viable conditions; every "
             "condition was run regardless.",
             "TANGO_PLAN.md, T1; t2_analysis.py docstring (Self-copy)"),
            ("t1-limit", "Limit of T1",
             "T1 tests only the founder's self-reaction. It misses replication through a self-made helper: e.g. pi1 under F2 "
             "conditions makes a 122-symbol dimer (no copy released) that then copies with pi1, and under two F0 conditions a "
             "53-symbol truncation that copies with pi1. pi1's 8 such I0 conditions (308 of 320 worlds alive) were added to its "
             "analysed set on 18 Dec (28 → 36). P16 (80 worlds) and S16 (33) also have survivors outside their viable "
             "sets, not checked this way.",
             "TANGO_PLAN.md, pi1: the 8 T1-non-viable I0 conditions"),
            ("ir-level", "I–R level of the founder (in vitro)",
             "Which strand's code runs the copy (I) and which strand is read (R), measured per founder and condition from the "
             f"founder's reaction with a copy of itself (<code>irmap.py</code>: <code>smol-react --self --steptrace</code>, "
             f"MAXSTEPS 1001, no mutation, RNG seeds 1–5; the majority (I, R) side pair over every executed <code>=</code>):"
             f"<ul>{lv}</ul>A toggleable pointer goes by what the reaction does, not its starting side. In every condition of every "
             "founder all <code>=</code> had the same pair. Measured on founder molecules only: evolved populations can copy at "
             "another level (see <a href=\"#measured-level\">measured level</a>).",
             "TANGO_PLAN.md, I-R level per seed, measured in vitro; irmap/irmap_&lt;founder&gt;.tsv"),
            ("measured-level", "Strand use in arena reactions (exec.tsv)",
             "Which strands I and R were on in the reactions that made placed exact copies in the arena, read from exec.tsv's I "
             "and R codes (a = side 1, p = side 0, m = R visited both strands during the reaction), not from the founder in vitro. "
             "Only the confirmatory runs have exec.tsv. Example: P16's <code>I2R2W2F2</code> survivors copy with I and R on "
             "side 1 (same/act) in 0.999 of exact copies, where the founder in vitro measures other/act.",
             "docs/tango_confirmatory.md, Post-hoc note"),
            ("populations", "Populations",
             "The sets of worlds the report's charts are computed over (simon3, partial, is outside all of them):"
             "<table class=\"data\" style=\"margin-top:6px\"><thead><tr><th>population</th><th class=\"num\">worlds</th><th>where</th></tr></thead><tbody>"
             "<tr><td>Full matrix, batches 1–2: 6 founders × 81 conditions × 2 layouts × 20 seeds</td><td class=\"num\">19,440</td><td>page 2 (All 81)</td></tr>"
             "<tr><td>Analysed conditions (T1-viable; pi1 also its 8 added I0 conditions): orig 16, P16 26, S16 28, sr4 36, sr4pad 36, pi1 36</td><td class=\"num\">640 + 1,040 + 1,120 + 1,440 + 1,440 + 1,440 = 7,120</td><td>per-founder analyses (pages 3–4)</td></tr>"
             "<tr><td>Default survival scope: the same conditions</td><td class=\"num\">7,120</td><td>page 2</td></tr>"
             "<tr><td>Survivors in analysed conditions: orig 71, P16 810, S16 829, sr4 1,345, sr4pad 1,388, pi1 1,319</td><td class=\"num\">5,762</td><td>page 4</td></tr>"
             "<tr><td>Confirmatory runs (fresh seeds, 12 founder × condition cells)</td><td class=\"num\">560</td><td>pages 2, 3, 5, 6</td></tr>"
             "<tr><td>Confirmatory survivors; with a late parasitic share (C2) / a measured self and hypercycle share (C3)</td><td class=\"num\">367; 351 / 365</td><td>pages 4, 6</td></tr>"
             "<tr><td>Parasitism card dynamics: one WORLD1 survivor per founder × condition</td><td class=\"num\">12</td><td>page 7</td></tr>"
             "</tbody></table>",
             "report/data/world_fates.tsv; t2b2/viable_*.txt; t2c/results/worlds.tsv; cards/parasitism/runs.tsv"),
            ("scope-caption", "Scope caption",
             "The row of small labels under a chart heading, giving the population it is computed over, in order: kind "
             "(<b>Pre-registered</b>, highlighted, or Exploratory), runs (batches 1–2 or confirmatory), conditions (e.g. "
             "T1-viable), worlds (e.g. survivors only), and the window (e.g. 1.5M–2M steps).",
             "this report"),
            ("three-measures", "Founder level, strand use and same-species copying",
             "Three different quantities: (1) the <a href=\"#ir-level\">founder's I–R level</a>, measured in vitro on the founder "
             "molecule; (2) <a href=\"#measured-level\">strand use</a>, measured in the arena reactions from exec.tsv; (3) "
             "<a href=\"#same-species\">same-species copying</a>: the executor's species equals the product's species, "
             "whichever strand supplied the template (an executor copying a partner of its own species counts). A world can "
             "score high on (3) under any value of (1) or (2).",
             "this report"),
        ]),
        ("Survival, deaths and booms", [
            ("survival", "Survival",
             "A world survives if it holds at least one molecule at step 2,000,000 (popdy001.dat). The report's per-world fates "
             "are read from each world's log.txt: extinct if it has an “EXTINCT at step N” line (N is the "
             "<a href=\"#extinction\">extinction step</a>), alive if it finished without one.",
             "docs/tango_confirmatory.md, Endpoints; report/tools/world_fates.py"),
            ("extinction", "Extinction step",
             "The step at which the grid becomes empty (the log's “EXTINCT at step N”; a checkpoint with an empty grid is written "
             "there).",
             "report/tools/world_fates.py; rmix/death/README.md"),
            ("death-windows", "Death run-up points",
             "For an extinct world: P = its population maximum over the last 200k steps before extinction (whole life if "
             "shorter); <b>t_peak</b> its last step; <b>t_up50</b> the first sample after the last sample below 0.5 P in the 200k "
             "before t_peak; <b>t50</b> / <b>t20</b> the last steps with population ≥ 0.5 P / 0.2 P. Reaction classes over the "
             "5,000 steps up to each point.",
             "t2_analysis.py docstring (Death windows)"),
            ("boom", "Boom",
             "A population maximum over ±50k steps, ≥ 500 molecules, confirmed by 50k steps of data after it (an extinct world "
             "counts as 0 molecules for 50k after extinction), and risen from below half of it within 200k.",
             "t2_analysis.py docstring (Boom control)"),
            ("boom-fatal", "Fatal and survived booms",
             "<b>Fatal</b>: the boom whose fall ends in extinction: its peak within 200k of extinction, after which the population "
             "falls below half the peak and never rises above half again (the earliest such boom of the world). <b>Survived</b>: "
             "a boom after which the population recovers above half its peak, and every boom of a surviving world. Later booms "
             "inside a fatal fall (“fall”) and non-recovering booms that peaked over 200k before extinction (“unresolved”) are "
             "excluded. <b>First boom</b>: a world's first boom (one per world).",
             "t2_analysis.py docstring (changes of 15 Dec 2026); the founder's report.txt"),
            ("rose", "Rose by the peak (t_up50)",
             "<b>t_up50</b> (<code>up50_of</code>): take the samples in the 200k steps before the peak whose population is below "
             "half the peak; t_up50 is the <b>first sample after the last of them</b> (none if there is no such sample). The same "
             "rule is used for death run-ups and for every boom. "
             "A share “rose by the peak” if its value at t_peak ≥ its value at t_up50 + 0.10; “rose by t50” the same at t50. "
             "Applied to the parasitic, cross-family parasitic and non-copier shares.",
             "t2_analysis.py docstring"),
            ("cmh", "Peak-size strata (CMH)",
             "Fatal vs survived booms are compared within strata of condition × peak-size quartile (the founder's boom-peak "
             "quartiles), with a continuity-corrected Cochran–Mantel–Haenszel test over strata holding both kinds.",
             "t2_analysis.py docstring; the founder's report.txt"),
            ("non-copier", "Non-copier share",
             "At a point, the share of molecules (commonest species up to 90% of molecules or 500 species) belonging to species "
             "that fail T1's self-copy rule under the world's condition.",
             "t2_analysis.py docstring and code (noncopier)"),
            ("duplicate", "Duplicate world",
             "A world whose popdy001.dat is byte-identical to the matched world (same layout and seed) of another condition. "
             "Flagged only; from the v3 analysis on, every world counts.",
             "t2_analysis.py docstring"),
        ]),
        ("Copies and executors", [
            ("exact-copy", "Exact copy",
             "Without exec.tsv (batches 1–2): a copies.tsv product identical to one of the two reactants (the reactant it equals "
             "is taken as the template). With exec.tsv: a product equal to the molecule on R's strand (with R mixed, equal to "
             "either reactant). Counted by placed products.",
             "net_family.py docstring"),
            ("placed", "Placed product",
             "A product that found an empty neighbouring cell (products with no room are lost). Copy counts are of placed "
             "products. copies.tsv logs only reactions that released a product.",
             "net_family.py; t2_analysis.py docstring"),
            ("exec-codes", "exec.tsv and its codes",
             "Written by the switch <code>EXECLOG 1</code> (confirmatory runs and the t2x resumes): per (side 1, side 0, product, "
             "code), the strands of I, R and W during “the copy instructions that built it” (the <code>=</code> that read a "
             "symbol since the binding or the previous product), and the strand <code>%</code> cut. Codes: <b>a</b> = "
             "side 1's strand, <b>p</b> = side 0's, <b>m</b> = both during the reaction, <b>–</b> = no copy instruction ran. "
             "R's code records every strand R visited, not where the product was read, so R <b>m</b> does not mean a product "
             "assembled from both strands.",
             "TANGO_PLAN.md, EXECLOG; docs/tango_confirmatory.md, Post-hoc note"),
            ("executor", "Executor (copier)",
             "The molecule whose code made the copy: with exec.tsv, the molecule on I's strand (I = a: side 1, p: side 0);"
             " copies with I mixed or none have no executor and are left out of copier shares and graph edges. "
             "Without exec.tsv (the <b>copier rule</b>): side 0 under I0, else side 1 (a toggleable I starts on "
             "side 1; copies.tsv cannot show an executed <code>^A</code>).",
             "t2_analysis.py docstring (changes of 15–16 Dec 2026); net_family.py"),
            ("a-bound", "Share of copies whose side 1 carries ^A",
             "For toggleable-I conditions without exec.tsv: the share of late copies whose side 1 carries <code>^A</code>. "
             "Carrying is not executing, and I can also reach the partner by a <code>&gt;</code> move without <code>^A</code> "
             "(P16 WORLD3 RND09, page 9), so this share does not bound the copies misattributed to side 1.",
             "t2_analysis.py docstring"),
            ("cut-release", "Cut release",
             "A placed product equal to a reactant that was never written in the reaction: a piece of a reactant cut loose, e.g. "
             "a dimer's half, or the whole side 1 molecule cut at 0. The analysis rule counts it as an exact copy; copies with no copy "
             "instruction (I –) have no executor. An exploratory check excluding cut releases moved no C3 effect by more than "
             "0.002.",
             "docs/tango_confirmatory.md, Post-hoc note; rmix/README.md, C3 sensitivity"),
            ("dominant-executors", "Dominant executors",
             "In a 10k-step window of exec.tsv, the executors in order of exact copies made, until they cover ≥ 50% of the "
             "world's exact copies, at most 40. Deviation from net_family: copies with I mixed or none are attributed to "
             "side 1.",
             "rmix/README.md (survey.py); rmix/death/README.md"),
            ("rmix-classes", "Partner-copier, self-copier, cut (rmix)",
             "Classes of a dominant executor from its in-vitro trace with a copy of itself (POINTERS 2222, seeds 1–3; with its "
             "most frequent partner if the self trace gives no exact copy): <b>pas</b> partner-copier, every product symbol read "
             "from side 0; <b>act</b> self-copier, every symbol read from side 1; <b>cut</b>, some or all of the product "
             "never written. World call: partner-copying if pas ≥ 0.8 of the pas and act copies, self-copying if ≤ 0.2.",
             "rmix/README.md, All 35 survivors"),
            ("first-pass", "R-mixed first pass",
             "In the executor's copy reaction, loop 1 runs with R on side 1 (in-place rewrites that walk W to side 1's "
             "end), then <code>^B</code> moves R to side 0 and loop 2 appends side 0's symbols. The original founder "
             "has no first pass (its <code>^B</code> comes before any <code>=</code>).",
             "rmix/README.md; rmix/death/README.md"),
            ("fp-classes", "First-pass classes",
             "From a trace with the executor itself (<code>firstpass.py</code>; a counted <code>=</code> has R inside its strand): "
             "<b>firstpass</b>: ≥ 1 <code>=</code> with R on side 1 before the switch, ≥ 1 after, switch <code>^B</code>; "
             "<b>noFP</b>: switch <code>^B</code> with no <code>=</code> before it (founder-like); <b>noB</b>: R never reaches "
             "side 0; <b>nocopy</b>: no counted <code>=</code>; <b>otherSw</b>: another switch. A world is R-mixed if "
             "firstpass executors make ≥ half its listed executors' exact copies.",
             "rmix/death/README.md"),
        ]),
        ("Reaction classes (in vitro)", [
            ("reaction-classes", "Reaction classes",
             "Each observed productive (side 1 species, side 0 species) pair is reacted in vitro under the world's condition "
             "(smol-react, MAXSTEPS 1001, mutation off, seeds 1–5, both directions per seed). Repl1 / Repl2: copies of the "
             "side 1 / side 0 among the final reactants and all products exceed the inputs. The 2021 definitions (Stepney & "
             "Hickinbotham's Rstringmol reaction_type.R). Each seed classifies the pair; the pair's products are split over "
             "classes by the share of seeds. Shares are of classified products in the window.",
             "t2_analysis.py docstring (Reaction classes)"),
            ("class-self", "self (class)",
             "Side 1 and side 0 are the same species and the reaction replicates.",
             "t2_analysis.py docstring"),
            ("parasitic", "parasitic (class)",
             "Different species; one side is replicated by the other and not in return: (Repl2 and not (Repl1 or flip.Repl2)) "
             "or (Repl1 and not (Repl2 or flip.Repl1)), with the flip reaction (side 0 initiating).",
             "t2_analysis.py docstring"),
            ("parasitic-kinds", "Parasitic share by family: cross-family and same-family",
             "Parasitic reactions split by the pair's normalised edit distance: <b>cross-family</b> if &gt; 0.25, "
             "<b>same-family</b> otherwise. Neither is labelled the “real” parasite: a truncated host fragment can fall on either "
             "side of 0.25. A split by family, not by mechanism (next entry).",
             "t2_analysis.py docstring (Death windows)"),
            ("parasitic-mechanism", "Machinery parasitism and catalytic self-copying",
             "A parasitic copy (2021 test unchanged) split by whose code ran, from exec.tsv: <b>machinery</b> if the partner R's "
             "code built the copy of P, <b>catalytic</b> if P's own code did (R bound, possibly also read); <b>mixed</b> if the copy instructions ran on both strands or none ran. The 2021 "
             "branches <b>para1</b> (the copied P is string1, side 1) and <b>para2</b> (string2, side 0) match catalytic "
             "and machinery only when side 1's code runs; with I starting on the partner (I0) they swap. Measured only for "
             "the 12 property-card runs (page 4, page 7).",
             "cards/parasitism.md sections 1.2–1.3, 3"),
            ("mutual", "mutual (class)",
             "Different species and both sides can replicate each other: (Repl1 or Repl2) and (Repl2 or flip.Repl1) and (Repl1 or "
             "flip.Repl2). Includes hypercycle.",
             "t2_analysis.py docstring"),
            ("hypercycle-class", "hypercycle (class)",
             "Mutual, and neither species self-replicates (same seed).",
             "t2_analysis.py docstring"),
            ("otherrep", "otherrep, nonrep (classes)",
             "otherrep: replicating reactions not in the classes above; nonrep: no replication.",
             "t2_analysis.py docstring"),
            ("coverage", "Coverage",
             "Per window, pairs are classified in descending product count until 95% of products or 300 pairs; the share covered "
             "is the coverage. Windows with coverage (or molecule coverage, for the non-copier share) below 0.5 are excluded and "
             "counted.",
             "t2_analysis.py docstring"),
            ("windows", "Survivor windows",
             "20 windows of 100k steps; reaction classes over the last 10k steps of each (window w0 … w19). Late window: "
             "1.5M–2M (windows 15–19).",
             "t2_analysis.py docstring (Surviving worlds)"),
            ("late-parasitic", "Late parasitic share",
             "The mean over windows 15–19 of the parasitic class share of productive reactions (confirmatory endpoint C2).",
             "docs/tango_confirmatory.md, Endpoints"),
        ]),
        ("Survivors and copy networks", [
            ("abundant", "Abundant species",
             "At a popdy sample: ≥ 1% of molecules and ≥ 20 molecules.",
             "net_family.py docstring"),
            ("family", "Family",
             "Single-linkage clusters of abundant species at normalised edit distance 0.25.",
             "net_family.py docstring"),
            ("same-species", "Same-species copying (copier shares)",
             "Of the placed copies of abundant species in the late window, credited to the executor: <b>self</b> (executor "
             "species = product species), <b>same</b> family, other family (<b>cross</b>), or a <b>rare</b> (non-abundant) "
             "executor. “selfcopy_share” in the per-world tables. The strand that supplied the template does not enter: an "
             "executor copying a partner of its own species counts as self.",
             "t2_analysis.py (extract_alive); net_track.py docstring"),
            ("measured-self", "Measured self share",
             "Confirmatory endpoint C3: placed exact copies of abundant species, with a measured executor (I = a or p), in the "
             "three 10k windows ending at 1.5M, 1.75M and 2M, pooled; the share whose executor's species is the product's "
             "species.",
             "docs/tango_confirmatory.md, Endpoints"),
            ("measured-hyper", "Measured hypercycle share",
             "Confirmatory endpoint C3: of the same copies, the share made by an abundant executor of another family F, where F "
             "and the product's family G have edges both ways in that point's family graph.",
             "docs/tango_confirmatory.md, Endpoints"),
            ("family-edge", "Family edge",
             "F → G (F ≠ G, F an abundant family) if F's exact copies of G's abundant species are ≥ 5% of all exact copies of "
             "them, at a time point (10k-step window).",
             "net_family.py docstring"),
            ("reciprocal", "Reciprocal copying",
             "<b>Family level</b>: an unordered pair of families with edges both ways (“recip. family pairs”). <b>Species "
             "level</b> (older measure, “recip_pairs_sp”): a pair of abundant species each of which makes ≥ 5% of the other's "
             "late copies.",
             "net_family.py docstring; t2_analysis.py (extract_alive)"),
            ("cycle", "Largest SCC and family cycle",
             "The largest strongly connected component of the family graph (families, and the abundant species and molecules in "
             "it). A world has a <b>cycle</b> if the largest SCC has ≥ 2 families and there is ≥ 1 reciprocal family pair.",
             "net_family.py docstring"),
            ("regime", "Regime",
             "Late window 1.5M–2M: <b>replicator</b> if ≥ 50% of the late abundant molecules belong to species that self-copy "
             "(T1's rule); else <b>network</b> if the exact-copy share of births ≥ 0.5, ≥ 50% of copies of abundant species are "
             "made by an abundant species of another family, and the family graph has a cycle; else <b>other (neither rule met)</b>, called “collapsed” in the analysis output; such worlds are alive at 2M. T1's self-copy test misses replication that needs a helper. "
             "“regime_v2” is the same without the cycle requirement.",
             "t2_analysis.py docstring"),
            ("onset", "Two-family onset",
             "Per 50k bin: the top two families hold ≥ 50% of abundant molecules, cross-family copying ≥ 50% of copies, and the "
             "bin's family graph has a cycle. Onset = the first of 4 consecutive such bins. self_gone / cross_up: the first bin "
             "from which self-copying stays ≤ 0.05 / cross-copying stays ≥ 0.5 for 4 bins.",
             "net_track.py docstring"),
            ("novelty", "Novelty (a_all) and its null",
             "L2's readout (a): new families (at 0.25) among species ≥ 1% and ≥ 20 molecules, summed over windows 15–19, "
             "against the world's neutral point-mutation null (neutral_null.py, start 1.4M); a_diff = real − null.",
             "t2_analysis.py docstring"),
        ]),
        ("Tests", [
            ("confirmatory", "Confirmatory and exploratory",
             "Only the 18 pre-registered contrasts C1–C4 (docs/tango_confirmatory.md, frozen 16 Dec 2026, on the 560 "
             "confirmatory worlds) are confirmatory. Every other analysis of the T2 runs is exploratory: batches 1–2, the t2x "
             "remeasurement, novelty, regimes, booms, onset, in-vitro classes, per-condition and layout tests.",
             "docs/tango_confirmatory.md"),
            ("holm", "Decision (Holm)",
             "Holm across all 18 tests at family-wise α = 0.05. A test is <b>confirmed</b> if and only if its Holm-adjusted p "
             "&lt; 0.05 (amendment 2). The block-bootstrap 95% interval is reported but never decides.",
             "docs/tango_confirmatory.md, Amendment 2"),
            ("tests-used", "Tests used",
             "C1: exact McNemar on seed blocks. C2, C3: unpaired permutation of survivors within layouts (100,000 permutations); "
             "the effect is the layout-weighted difference of survivor means. C4: stratified permutation (strata condition × "
             "layout). Intervals: 10,000 block-bootstrap resamples, 95% percentile.",
             "docs/tango_confirmatory.md, Contrasts"),
            ("not-testable", "Not testable",
             "C2/C3 with fewer than 10 survivors in either group: enters Holm with p = 1.",
             "docs/tango_confirmatory.md, Amendment 1"),
        ]),
    ]


SEVERAL = [
    ("self",
     "<b>in-vitro class “self”</b>: a same-species reaction that replicates (<a href=\"#class-self\">class</a>); "
     "<b>measured self share</b>: copies whose executor's species is the product's (<a href=\"#measured-self\">C3</a>); "
     "<b>self-copier</b> (rmix): an executor whose product is read from side 1, i.e. same/act "
     "(<a href=\"#rmix-classes\">rmix</a>); <b>self-copy</b> (T1): passes T1 with a copy of itself (<a href=\"#t1-viable\">T1</a>). "
     "An other/act executor copying a partner of its own species counts as “self” in the first two and as a partner-copier "
     "in the third."),
    ("copier",
     "the <b>executor</b> measured from exec.tsv, or the <b>copier rule</b> (side 0 under I0, else side 1) where there is no "
     "exec.tsv (<a href=\"#executor\">executor</a>)."),
    ("exact copy",
     "with exec.tsv: equal to the molecule on R's strand; without: equal to either reactant; either way includes "
     "<a href=\"#cut-release\">cut releases</a>."),
    ("replicator",
     "a <b>regime</b> (≥ 50% of late abundant molecules self-copy by T1's rule) vs a founder “replicator” molecule in general "
     "usage (<a href=\"#regime\">regime</a>)."),
    ("viable",
     "<b>T1-viable</b> (founder, per condition: <a href=\"#t1-viable\">T1</a>) vs the per-species viable/self-copy test used for "
     "regimes and the non-copier share (the same rule applied to evolved species)."),
    ("hypercycle",
     "the <b>in-vitro class</b> (mutual, neither self-replicates: <a href=\"#hypercycle-class\">class</a>) vs the "
     "<b>measured hypercycle share</b> (copies along reciprocal family edges: <a href=\"#measured-hyper\">C3</a>)."),
    ("I–R level",
     "measured on the <b>founder</b> in vitro (<a href=\"#ir-level\">irmap</a>) vs measured in the <b>arena</b> from exec.tsv "
     "(<a href=\"#measured-level\">measured level</a>)."),
]


def build(B):
    gs = groups(B)
    toc, secs = [], []
    for g, items in gs:
        toc.append(f"<b>{html.escape(g)}</b>: " + ", ".join(f'<a href="#{i}">{html.escape(t)}</a>' for i, t, _d, _s in items))
        rows = "".join(
            f'<div class="defn" id="{i}" data-text="{html.escape((t + " " + d).lower())}">'
            f'<div class="dt"><a class="anchor" href="#{i}">#</a> {html.escape(t)}</div>'
            f'<div class="dd">{d}<div class="src">Source: {html.escape(s)}</div></div></div>'
            for i, t, d, s in items)
        secs.append(f'<section class="card defgroup"><h3>{html.escape(g)}</h3>{rows}</section>')
    sev = "".join(f'<li><b>{html.escape(w)}</b>: {d}</li>' for w, d in SEVERAL)
    style = """<style>
.defn { display: grid; grid-template-columns: 230px 1fr; gap: 6px 18px; padding: 10px 0; border-top: 1px solid var(--grid); scroll-margin-top: 110px; }
.defn:first-of-type { border-top: 0; }
.defn .dt { font-weight: 650; }
.defn .dd { font-size: 14px; }
.defn .dd ul { margin: 4px 0; padding-left: 18px; }
.defn .src { color: var(--ink-2); font-size: 12px; margin-top: 4px; }
.defn .anchor { color: var(--ink-2); text-decoration: none; font-weight: 400; }
.defn:target { background: var(--zero); border-radius: 6px; padding-left: 8px; }
#def-filter { font: inherit; font-size: 14px; padding: 5px 10px; width: 320px; max-width: 100%; border: 1px solid var(--ring); border-radius: 7px; background: var(--surface); color: var(--ink); }
.toc { font-size: 13px; line-height: 1.8; color: var(--ink-2); }
@media (max-width: 700px) { .defn { grid-template-columns: 1fr; } }
</style>"""
    body = f"""{style}
<h2>Definitions</h2>
<p class="lede">Every measure and term used in the report, each with the file it comes from. Link to a term as
<code>definitions.html#&lt;id&gt;</code>.</p>
<section class="card">
<div class="controls"><input id="def-filter" type="search" placeholder="Filter terms…" aria-label="Filter terms"></div>
<div class="toc">{'<br>'.join(toc)}</div>
</section>
{''.join(secs)}
<section class="card" id="several-meanings">
<h3>Words used in more than one sense</h3>
<ul class="note" style="padding-left:20px">{sev}</ul>
</section>
"""
    script = """
(function () {
  const f = document.getElementById('def-filter');
  f.addEventListener('input', () => {
    const q = f.value.trim().toLowerCase();
    document.querySelectorAll('.defn').forEach((d) => { d.style.display = !q || d.dataset.text.includes(q) ? '' : 'none'; });
    document.querySelectorAll('.defgroup').forEach((g) => {
      g.style.display = [...g.querySelectorAll('.defn')].some((d) => d.style.display !== 'none') ? '' : 'none';
    });
  });
})();
"""
    B.page("definitions.html", "Definitions", body, None, script)
