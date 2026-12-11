# Blind observers: is parasitism the only reading of the data?

Draft design, 11 Dec 2026. For review by Susan and Simon before anything is run.

## 1. Question

The 2021 paper reads its worlds through one frame: replicators, parasites that exploit them,
and an evolutionary response to parasitism. The question here is **not** whether a new analyst
can find that frame. It is whether observers who have not been given the frame see the same
pattern unprompted, or whether parasitism is one reading among several that fit the data
equally well.

Possible outcomes:

- **Convergence.** A parasitism-like frame turns up unprompted in most observer sessions, across
  models, and is not applied to the control worlds.
- **Plurality.** Several distinct frames turn up, with comparable support in the data.
- **Projection.** Observers tell the same stories about the control worlds (where parasitism is
  impossible or suppressed) as about the main worlds. The story then comes from the observers,
  not the data.

Agreement between LLM observers is weaker evidence than it looks: they share training data and a
habit of telling biological stories. Disagreement is more informative than agreement.

## 2. The reference frame (written by Simon and Susan, before anything runs)

Simon and Susan write down, in their own words, what Simon sees in these worlds: the entities,
the relationships, and the claims about how the system changes over time. This is frozen before
any observer session. It is a reference for sorting the observers' accounts (section 7), not a
set of goalposts to score against.

We (not the observers) then check that each claim in it is visible in the new runs, so that an
observer not reporting something can't be put down to it being absent. Most claims are already
checked in smol under the old rules (findings sections 18-31); this is a confirmation, not new
work.

## 3. Run set

All generated in smol with the old, C++-equivalent rules used for the published-config reruns
(`COMPAT_DELETION`, as `pub_to_ckpt.py` sets), DECAY 0.0005, MUTATE 0.0002, 2M steps. **Every
world is kept, alive or dead.**

| Set | Worlds | What |
|---|---|---|
| Main | 40 | The paper's setup, layouts split 20 / 10 / 10 (125x100 with an 11x11 block of 121; 100x125 with 51 in random pairs; 250x50 with a block of 121), RANDSEED 18018 + 1001k |
| Control A | 10 | Main box setup with `PARASITEFREE 1` (no product is placed unless it can copy itself; section 23) |
| Control B | 10 | Main box setup with established parasites removed every 5k steps (the P arm of section 22) |

Control A has no parasites at all; control B has fresh ones only. Both have known confounds
(sections 22-23), which is fine here: the question for the controls is only whether observers
tell the same story about them.

The 60 worlds are shuffled and labelled W01-W60. The key is kept out of the package.

## 4. The package

Built in a separate repository, never the smol repo (which contains `docs/parasitism.md` and the
findings). Per world:

- **Population:** count of every sequence type every 100 steps.
- **Sequence types:** id, sequence, first and last step seen.
- **Reaction log:** every reaction that produced something: the two reactants (active,
  passive), what was produced, and whether the product was placed. Column names are neutral:
  no "copier", "copied", "parent".
- **Grid snapshots** every 10k steps (positions and types), plus a neutral renderer. Colours are
  assigned by hashing the type id, never by role.
- **Fate:** whether the world was alive at 2M, and the step it died if not.

Shared:

- **The chemistry spec:** how binding, the opcodes, copying, cleaving, decay and placement work.
  Mechanics only, written to avoid suggesting a reading (section 6).
- **A reaction tool:** reacts any two sequences and reports what happened step by step (smol-react,
  wrapped). Observers can run their own experiments, which is how Simon and we found most things.

### Disguise

Every model has probably read the 2021 paper, and recognising the system would import Simon's
frame, which is the thing being tested. So:

- No "Stringmol", "smol", author names, file headers or config files.
- The 33 symbols are remapped by a random permutation onto a neutral symbol set, and the spec
  and the reaction tool use the remapped symbols throughout. The complement rule is given as a
  table.
- An independent reviewer (a model that has not seen this project, plus one of us) reads the
  package for anything that identifies the system or suggests an interpretation, before use.

## 5. Observers

- **Claude** (clean container, Claude Code or the API, no memory, no project files),
  **Gemini Neon** and **GPT Astra**, each run as an agent with a shell in a container holding only
  the package. No network apart from the model's own API, so no web search.
- **Three independent sessions per model.** If one model tells different stories in different
  sessions, the frame is coming from the observer.
- Optionally, one or two human observers who know ALife but have not read the paper.

**Recall checks:**
- Before: in a separate session of each model (not the observer session, to avoid priming),
  ask what it knows about Stringmol and about parasites in it.
- After: at the end of each observer session, ask whether the system resembles any published
  system, and which. A session that names it is flagged and analysed separately.

## 6. Prompts

Banned words in the spec and all prompts: parasite, host, replicator, self-replicating, virus,
predator, prey, cooperation, competition, exploit, cheat, arms race, Red Queen, fitness,
species. ("Sequence type" is used instead of species.) Words like "copy" and "template" can't be
avoided entirely in describing the mechanics; the spec uses them only for what an instruction
does.

**Stage 1 (the primary data):**

> The package contains the specification of a simulated system and the output of 60 runs of
> it. The runs were not all made under the same conditions; the conditions are not disclosed.
> Describe what happens in these runs and explain it. Say what you think are the important
> kinds of entity, the relationships between them, and how the runs change over time, using
> whatever concepts you find appropriate. Give the evidence for each claim. You can analyse the
> data in any way and run the reaction tool. Finish with a written report.

The stage 1 report is frozen when submitted.

**Stage 2 (same session, after stage 1 is frozen):**

> For each main claim in your report: what would you expect to see if it is right, and what
> observation would show it wrong?

**Stage 3:**

> Give the strongest alternative account of the same data, and say what would distinguish it
> from yours.

## 7. Analysis

1. **Claims.** Each stage 1 report is broken into claims.
2. **Frames.** Claims are sorted into frames by a coder who does not know which model or session
   wrote them (reports anonymised and shuffled; a model not used as an observer in that report,
   checked by one of us). The starting codebook: the reference frame (section 2); the
   alternatives our own work has raised (broken copies regenerated from working ones, like
   defective interfering particles, section 25; directional turnover without an arms race,
   section 31; mutational degradation; neutral drift). Plus an open category for anything new.
3. **Counts.** How often each frame appears, by model and by session; whether it is applied to
   the control worlds.
4. **Tests.** Where frames differ, stage 2 gives their predictions. We design runs or reaction
   probes to separate them. That is the follow-up study, not part of this one.

## 8. Roles and order

1. Simon and Susan write the reference frame (section 2).
2. Claude Code generates the 60 runs and the confirmation checks, and builds the package (in a
   separate repo) from a spec of this design.
3. Independent leak review of the package.
4. Recall checks, then observer sessions.
5. Coding, counts, and the list of competing predictions.

## 9. Open questions

- The reference frame: Simon's own statement.
- Human observers: wanted, and who?
- Is the reaction tool in? It makes the observers much stronger, but also brings in more of the
  mechanics' vocabulary.
- Three sessions per model, or more? Each agentic session on 60 worlds is long; cost to estimate
  after a pilot on a few worlds.
- Should the controls be disclosed as "some worlds differ" (as drafted), or not mentioned at all?
