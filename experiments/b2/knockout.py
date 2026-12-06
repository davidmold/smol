#!/usr/bin/env python3
"""B2a Stage 1 knockout (experiments/b2/B2_PLAN.md, "Knockout"): helper, parasite or neutral.

    knockout.py prepare OUTDIR WORLD_DIR SPECIES STEP [WORLD_DIR SPECIES STEP ...]
    knockout.py run OUTDIR [--device D]
    knockout.py read OUTDIR

prepare: for each candidate (a world, a species, the knockout checkpoint's step), from
WORLD_DIR/checkpoint_STEP.txt.gz, matched-dose partial removal (B2_PLAN.md) at each fraction f
in FRACS: in every tracked vesicle v (it holds the species; c_v molecules of it),
k_v = round(f c_v) (halves up); (a) removes k_v of v's molecules of the species, (b) k_v of v's
other molecules, each uniformly at random (Python's random, seeded from world, species, step
and f), with `smol-gpu knockout` (World::knock_out: a removed molecule's partner is freed, its
reaction ended). A fraction where some tracked vesicle has fewer than k_v other molecules is
unmatched: invalid, not run, reported. Then per valid fraction 3 resumed runs per arm,
reseeds 1, 2, 3 (the same seed for (a) and (b): a paired design), 5,000 steps, V_DIVLOG 1.
run: the resumed runs, one batch per reseed (smol-gpu batches are output-identical to single
  runs, gate V1).
read: per run, from divlog.tsv.gz (every vesicle death and division, in the order they
  happened) and the final checkpoint:
  Lineage tracking. Each vesicle slot carries a flag "in a tracked lineage", set at the start
  for the tracked set. Records are replayed in order: a death clears the slot's flag; a division
  of v counts for the tracked lineages if v's flag is set, and daughter B's slot u takes v's flag
  (a daughter of an untracked vesicle that replaces a tracked one ends that lineage; daughter A
  stays in v). The readout is the number of divisions by flagged vesicles over the 5,000 steps,
  and the number of flagged slots occupied at the end (lineages still alive).
  Verdict per valid fraction (B2_PLAN.md): helper if (a) gives fewer divisions than (b) in
  >= 2 of 3 reseeds and the pooled ratio (a)/(b) <= 0.9; parasite if more in >= 2 of 3 and ratio
  >= 1.1; else neutral. Overall: untestable with no valid fraction; helper if a majority of the
  valid fractions say helper and none says parasite; parasite likewise; else neutral.
"""
import gzip, json, math, os, random, shutil, subprocess, sys
from collections import defaultdict

STEPS = 5000
SEEDS = (1, 2, 3)
FRACS = (0.25, 0.5, 0.75)
B2KO = os.path.expanduser(os.environ.get("B2KO", "~/smol-b2ko"))
GPU = os.path.join(B2KO, "target/release/smol-gpu")

def conf(path):
    c = {}
    for l in open(path):
        p = l.split()
        if len(p) >= 2 and not l.startswith(("%", "#")):
            c[p[0]] = p[1]
    return c

def mols(ckpt):
    """[(x, y, species)] of a checkpoint's molecules"""
    out = []
    with gzip.open(ckpt, "rt") as f:
        n = None
        for l in f:
            if l.startswith("MOLS "):
                n = int(l.split()[1]); break
        for _ in range(n):
            p = next(f).split()
            out.append((int(p[1]), int(p[2]), int(p[3])))
    return out

def geometry(world):
    c = conf(os.path.join(world, "run.conf"))
    g = lambda k, d: int(float(c.get(k, d)))
    return g("VGRIDX", 20), g("V_CAP", 40)

def prepare(out, specs):
    os.makedirs(out, exist_ok=True)
    for i in range(0, len(specs), 3):
        world, sp, step = os.path.abspath(specs[i]), int(specs[i + 1]), int(specs[i + 2])
        vgx, cap = geometry(world)
        ckpt = os.path.join(world, f"checkpoint_{step}.txt.gz")
        ms = mols(ckpt)
        ves = lambda x, y: y * vgx + x // cap
        cand, other = defaultdict(list), defaultdict(list)
        for x, y, s in ms:
            (cand if s == sp else other)[ves(x, y)].append((x, y))
        held = sorted(cand)
        name = f"{os.path.basename(os.path.dirname(world))}_{os.path.basename(world)}_s{sp}_t{step}"
        d = os.path.join(out, name)
        fr = {}
        if not held:
            print(f"{name}: species {sp} has no molecules at step {step}: untestable")
        for f in (FRACS if held else ()):
            k = {v: math.floor(f * len(cand[v]) + 0.5) for v in held}
            short = {v: k[v] - len(other[v]) for v in held if len(other[v]) < k[v]}
            n = sum(k.values())
            if short:
                fr[f] = dict(valid=False, removed=n, short_vesicles=len(short), shortfall=sum(short.values()))
                print(f"{name} f {f}: INVALID (unmatched): {len(short)} of {len(held)} vesicles have too few other molecules (short by {sum(short.values())} of {n})")
                continue
            rng = random.Random(f"{world}|{sp}|{step}|{f}")
            a, b = [], []
            for v in held:
                a += rng.sample(sorted(cand[v]), k[v])
                b += rng.sample(sorted(other[v]), k[v])
            for arm, cells in (("a", a), ("b", b)):
                ad = os.path.join(d, f"f{f}", arm)
                base = os.path.join(ad, "base")
                os.makedirs(base, exist_ok=True)
                with open(os.path.join(ad, "cells.txt"), "w") as fh:
                    fh.writelines(f"{x} {y}\n" for x, y in cells)
                r = subprocess.run([GPU, "knockout", ckpt, base, os.path.join(ad, "cells.txt")], capture_output=True, text=True)
                if r.returncode:
                    sys.exit(r.stderr)
                for sd in SEEDS:
                    rd = os.path.join(ad, f"r{sd}")
                    if os.path.exists(rd):
                        shutil.rmtree(rd)
                    os.makedirs(rd)
                    shutil.copy(os.path.join(base, f"checkpoint_{step}.txt.gz"), rd)
            fr[f] = dict(valid=True, removed=n)
            print(f"{name} f {f}: {n} molecules from each arm, in {len(held)} vesicles (matched)")
        c = dict(name=name, world=world, species=sp, step=step, tracked=held, molecules=sum(len(cand[v]) for v in held),
                 fractions={str(f): v for f, v in fr.items()}, vgx=vgx, cap=cap)
        os.makedirs(d, exist_ok=True)
        json.dump(c, open(os.path.join(d, "cand.json"), "w"))

def run(out, device):
    cands = [json.load(open(os.path.join(out, n, "cand.json"))) for n in sorted(os.listdir(out)) if os.path.exists(os.path.join(out, n, "cand.json"))]
    # a smol-gpu batch needs the same vesicle settings: one batch per reseed and settings group
    keys = ("VGRIDX", "VGRIDY", "V_CAP", "V_DECAY", "V_SHUFFLE", "V_BREAK", "V_MIGRATE", "V_MIGRATE_FRAC", "DECAY", "MUTATE", "MAXLEN")
    groups = defaultdict(list)
    for c in cands:
        cf = conf(os.path.join(c["world"], "run.conf"))
        groups[tuple(cf.get(k) for k in keys)].append(c)
    for sd in SEEDS:
        for gi, cs in enumerate(groups.values()):
            ins = [os.path.join(out, c["name"], f"f{f}", arm, f"r{sd}", f"checkpoint_{c['step']}.txt.gz")
                   for c in cs for f, v in c["fractions"].items() if v["valid"] for arm in "ab"]
            if not ins:
                continue
            r = subprocess.run([GPU, "resume", "--device", str(device), "--steps", str(STEPS), "--reseed", str(sd), "--set", "V_DIVLOG=1",
                                "--log", "log.txt"] + ins, capture_output=True, text=True)
            open(os.path.join(out, f"resume_r{sd}_g{gi}.err"), "w").write(r.stderr)
            if r.returncode:
                sys.exit(f"reseed {sd}: smol-gpu failed, see {out}/resume_r{sd}_g{gi}.err")

def lineages(divlog, tracked):
    """(divisions by tracked lineages, all divisions, flagged slots at the end) from divlog lines"""
    flag = defaultdict(bool)
    for v in tracked:
        flag[v] = True
    ndiv = nall = 0
    with gzip.open(divlog, "rt") as f:
        for l in f:
            p = l.split()
            if p[1] == "D":
                flag[int(p[2])] = False
            else:
                v, u = int(p[3]), int(p[4])
                nall += 1
                if flag[v]:
                    ndiv += 1
                if u >= 0:
                    flag[u] = flag[v]
    return ndiv, nall, {v for v, b in flag.items() if b}

def verdict(row):
    fewer = sum(row[("a", s)][0] < row[("b", s)][0] for s in SEEDS)
    more = sum(row[("a", s)][0] > row[("b", s)][0] for s in SEEDS)
    A = sum(row[("a", s)][0] for s in SEEDS); B = sum(row[("b", s)][0] for s in SEEDS)
    ratio = A / B if B else float("inf")
    v = "helper" if fewer >= 2 and ratio <= 0.9 else "parasite" if more >= 2 and ratio >= 1.1 else "neutral"
    return v, ratio

def read(out):
    res = []
    for n in sorted(os.listdir(out)):
        p = os.path.join(out, n, "cand.json")
        if not os.path.exists(p):
            continue
        c = json.load(open(p))
        vgx, cap = c["vgx"], c["cap"]
        per = {}
        lines = []
        for f, fv in c["fractions"].items():
            if not fv["valid"]:
                lines.append(f"    f {f}: invalid (unmatched: {fv['short_vesicles']} vesicles short by {fv['shortfall']} of {fv['removed']})")
                continue
            row = {}
            for arm in "ab":
                for sd in SEEDS:
                    rdir = os.path.join(out, n, f"f{f}", arm, f"r{sd}")
                    ck = os.path.join(rdir, f"checkpoint_{c['step'] + STEPS}.txt.gz")
                    dl = os.path.join(rdir, "divlog.tsv.gz")
                    if not os.path.exists(dl) or not os.path.exists(ck):
                        row = None; break
                    d, nall, flagged = lineages(dl, c["tracked"])
                    occ = {y * vgx + x // cap for x, y, s in mols(ck)}
                    row[(arm, sd)] = (d, nall, len(flagged & occ))
                if row is None:
                    break
            if row is None:
                lines.append(f"    f {f}: runs missing"); continue
            v, ratio = verdict(row)
            per[f] = (v, ratio)
            runs = "  ".join(f"r{s}: a {row[('a', s)][0]} ({row[('a', s)][2]} alive) b {row[('b', s)][0]} ({row[('b', s)][2]} alive)" for s in SEEDS)
            lines.append(f"    f {f}: removed {fv['removed']} per arm; {runs}; ratio {ratio:.2f} -> {v}")
        vs = [v for v, _ in per.values()]
        if not vs:
            overall = "untestable"
        elif vs.count("helper") * 2 > len(vs) and "parasite" not in vs:
            overall = "helper"
        elif vs.count("parasite") * 2 > len(vs) and "helper" not in vs:
            overall = "parasite"
        else:
            overall = "neutral"
        print(f"{n}: {c['molecules']} molecules in {len(c['tracked'])} vesicles; valid fractions {len(vs)} of {len(c['fractions'])} -> {overall}")
        print("\n".join(lines))
        res.append(dict(name=n, overall=overall, fractions={f: dict(verdict=v, ratio=r) for f, (v, r) in per.items()}))
    json.dump(res, open(os.path.join(out, "verdicts.json"), "w"), indent=1)

def main():
    a = sys.argv[1:]
    if len(a) >= 2 and a[0] == "prepare" and (len(a) - 2) % 3 == 0:
        prepare(a[1], a[2:])
    elif len(a) >= 2 and a[0] == "run":
        run(a[1], a[a.index("--device") + 1] if "--device" in a else 0)
    elif len(a) == 2 and a[0] == "read":
        read(a[1])
    else:
        sys.exit(__doc__)

main()
