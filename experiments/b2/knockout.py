#!/usr/bin/env python3
"""B2a Stage 1 knockout (experiments/b2/B2_PLAN.md, "Knockout"): helper, parasite or neutral.

    knockout.py prepare OUTDIR WORLD_DIR SPECIES STEP [WORLD_DIR SPECIES STEP ...]
    knockout.py run OUTDIR [--device D]
    knockout.py read OUTDIR

prepare: for each candidate (a world, a species, the knockout checkpoint's step), from
WORLD_DIR/checkpoint_STEP.txt.gz:
  (a) remove every molecule of the species;
  (b) control: in each vesicle that held the species, remove as many molecules as (a) removed
      there, chosen uniformly at random (Python's random, seeded from world, species and step)
      among that vesicle's other molecules (all of them if it has fewer; the shortfall is
      reported);
  with `smol-gpu knockout` (World::knock_out: a removed molecule's partner is freed, its
  reaction ended). The tracked set is the vesicles that held the species at STEP (the same for
  (a) and (b)). Then 3 resumed runs per arm, reseeds 1, 2, 3 (the same seed for (a) and (b): a
  paired design), 5,000 steps, V_DIVLOG 1.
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
  Verdict (B2_PLAN.md): helper if (a) gives fewer divisions than (b) in >= 2 of 3 reseeds and
  the pooled ratio (a)/(b) <= 0.9; parasite if more in >= 2 of 3 and ratio >= 1.1; else neutral.
"""
import gzip, json, os, random, shutil, subprocess, sys
from collections import defaultdict

STEPS = 5000
SEEDS = (1, 2, 3)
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
    cands = []
    for i in range(0, len(specs), 3):
        world, sp, step = os.path.abspath(specs[i]), int(specs[i + 1]), int(specs[i + 2])
        vgx, cap = geometry(world)
        ckpt = os.path.join(world, f"checkpoint_{step}.txt.gz")
        ms = mols(ckpt)
        ves = lambda x, y: y * vgx + x // cap
        bykv = defaultdict(list)
        for x, y, s in ms:
            bykv[ves(x, y)].append((x, y, s))
        a = [(x, y) for x, y, s in ms if s == sp]
        held = sorted({ves(x, y) for x, y in a})
        rng = random.Random(f"{world}|{sp}|{step}")
        b, short = [], 0
        for v in held:
            k = sum(1 for x, y, s in bykv[v] if s == sp)
            pool = sorted((x, y) for x, y, s in bykv[v] if s != sp)
            take = min(k, len(pool))
            short += k - take
            b += rng.sample(pool, take)
        name = f"{os.path.basename(os.path.dirname(world))}_{os.path.basename(world)}_s{sp}_t{step}"
        d = os.path.join(out, name)
        for arm, cells in (("a", a), ("b", b)):
            base = os.path.join(d, arm, "base")
            os.makedirs(base, exist_ok=True)
            with open(os.path.join(d, arm, "cells.txt"), "w") as f:
                f.writelines(f"{x} {y}\n" for x, y in cells)
            r = subprocess.run([GPU, "knockout", ckpt, base, os.path.join(d, arm, "cells.txt")], capture_output=True, text=True)
            if r.returncode:
                sys.exit(r.stderr)
            for sd in SEEDS:
                rd = os.path.join(d, arm, f"r{sd}")
                if os.path.exists(rd):
                    shutil.rmtree(rd)
                os.makedirs(rd)
                shutil.copy(os.path.join(base, f"checkpoint_{step}.txt.gz"), rd)
            print(f"{name} ({arm}): {r.stderr.strip()}")
        c = dict(name=name, world=world, species=sp, step=step, tracked=held, removed_a=len(a), removed_b=len(b), shortfall_b=short, vgx=vgx, cap=cap)
        json.dump(c, open(os.path.join(d, "cand.json"), "w"))
        cands.append(c)
        print(f"{name}: {len(a)} molecules of species {sp} in {len(held)} vesicles; control {len(b)} (shortfall {short})")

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
            ins = [os.path.join(out, c["name"], arm, f"r{sd}", f"checkpoint_{c['step']}.txt.gz") for c in cs for arm in "ab"]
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

def read(out):
    res = []
    for n in sorted(os.listdir(out)):
        p = os.path.join(out, n, "cand.json")
        if not os.path.exists(p):
            continue
        c = json.load(open(p))
        vgx, cap = c["vgx"], c["cap"]
        row = {}
        for arm in "ab":
            for sd in SEEDS:
                rd = os.path.join(out, n, arm, f"r{sd}")
                end = c["step"] + STEPS
                ck = os.path.join(rd, f"checkpoint_{end}.txt.gz")
                dl = os.path.join(rd, "divlog.tsv.gz")
                if not os.path.exists(dl) or not os.path.exists(ck):
                    row[(arm, sd)] = None
                    continue
                d, nall, flagged = lineages(dl, c["tracked"])
                occ = {y * vgx + x // cap for x, y, s in mols(ck)}
                row[(arm, sd)] = (d, nall, len(flagged & occ))
        if any(v is None for v in row.values()):
            print(f"{n}: runs missing"); continue
        fewer = sum(row[("a", s)][0] < row[("b", s)][0] for s in SEEDS)
        more = sum(row[("a", s)][0] > row[("b", s)][0] for s in SEEDS)
        A = sum(row[("a", s)][0] for s in SEEDS); B = sum(row[("b", s)][0] for s in SEEDS)
        ratio = A / B if B else float("inf")
        verdict = "helper" if fewer >= 2 and ratio <= 0.9 else "parasite" if more >= 2 and ratio >= 1.1 else "neutral"
        per = "  ".join(f"r{s}: a {row[('a', s)][0]} ({row[('a', s)][2]} alive) b {row[('b', s)][0]} ({row[('b', s)][2]} alive)" for s in SEEDS)
        print(f"{n}: tracked {len(c['tracked'])} vesicles, removed {c['removed_a']} (control {c['removed_b']}); {per}; ratio {ratio:.2f} -> {verdict}")
        res.append(dict(name=n, ratio=ratio, verdict=verdict, row={f"{k[0]}{k[1]}": v for k, v in row.items()}))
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
