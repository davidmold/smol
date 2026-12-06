#!/usr/bin/env python3
"""B2a Stage 1 knockout (experiments/b2/B2_PLAN.md, "Knockout rules, revised"): helper, parasite,
neutral or untestable.

    knockout.py prepare OUTDIR [--copiers] WORLD_DIR SPECIES STEP1 STEP2 [WORLD_DIR SPECIES STEP1 STEP2 ...]
    knockout.py run OUTDIR [--device D]
    knockout.py read OUTDIR

prepare: for each candidate (a world, a species, its two knockout checkpoints) and each
checkpoint, matched-dose partial removal at each fraction f in FRACS: in every vesicle v holding
the species (c_v molecules of it, o_v molecules that are neither it nor a copier: the corrected
control, B2_PLAN.md; a copier made an exact copy in the 100k window ending at the checkpoint),
k_v = round(f c_v) (halves up). Vesicles with
o_v < k_v cannot be matched and are excluded at that fraction from the removal and from the
tracked set, in both arms; the fraction is valid if >= 80% of the vesicles are kept. In the kept
vesicles (a) removes k_v of v's molecules of the species, (b) k_v of its other molecules, each
uniformly at random (Python's random, seeded from world, species, step and f), with `smol-gpu
knockout` (World::knock_out: a removed molecule's partner is freed, its reaction ended). Each
valid (checkpoint, fraction): 5 resumed runs per arm, reseeds 1-5 (the same seed for (a) and
(b): a paired design), 5,000 steps, V_DIVLOG 1.
--copiers (the positive-control calibration): the same vesicles (those holding SPECIES), but the
target is their copier molecules (all copier species), at doses DOSES in place of FRACS, and the
control pool is every non-copier molecule.
run: the resumed runs, batched by reseed and vesicle settings, at most 60 worlds per batch
  (smol-gpu batches are output-identical to single runs, gate V1).
read: per run, from divlog.tsv.gz (every vesicle death and division, in the order they
  happened) and the final checkpoint:
  Lineage tracking. Each vesicle slot carries a flag "in a tracked lineage", set at the start
  for the tracked set (the kept vesicles). Records are replayed in order: a death clears the
  slot's flag; a division of v counts for the tracked lineages if v's flag is set, and daughter
  B's slot u takes v's flag (a daughter of an untracked vesicle that replaces a tracked one ends
  that lineage; daughter A stays in v). The readout is the number of divisions by flagged
  vesicles over the 5,000 steps, and the number of flagged slots occupied at the end.
  Per cell (checkpoint, valid fraction): helper-direction if (a) < (b) in >= 4 of 5 seeds and the
  pooled ratio sum(a)/sum(b) <= 0.9; parasite-direction if (a) > (b) in >= 4 of 5 and >= 1.1.
  Overall (B2_PLAN.md): helper if every checkpoint has a valid fraction, a majority of valid
  cells are helper-direction, none parasite-direction, each checkpoint has a helper-direction
  cell, and dose-response holds (>= 2 valid fractions at some checkpoint; at every checkpoint
  with >= 2, the ratio at the highest valid fraction is below that at the lowest); without a
  checkpoint with 2 valid fractions: "helper-direction, dose-response untestable". Parasite the
  same, reversed. Untestable: no valid fraction. Neutral: anything else.
"""
import gzip, json, math, os, random, shutil, subprocess, sys
from collections import defaultdict

STEPS = 5000
SEEDS = (1, 2, 3, 4, 5)
KEEP = 0.8
BATCH = 60
FRACS = (0.25, 0.5, 0.75)
DOSES = (0.05, 0.1, 0.2)      # the copier-knockout calibration (--copiers)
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

_COP = {}
def copiers(world, t, every=100000):
    """species that made an exact copy (product == itself or its partner) in (t - every, t];
    the copy log is read once per world (t a multiple of every)"""
    if world not in _COP:
        by = defaultdict(set)
        # (a run still appending to the log, e.g. a continuation, leaves an unfinished last gzip
        # member: its rows are later than any checkpoint used here, so reading stops there)
        try:
            with gzip.open(os.path.join(world, "copies.tsv.gz"), "rt") as f:
                for l in f:
                    p = l.split("\t")
                    if len(p) < 5 or not p[0].isdigit():
                        continue
                    st, a, pa, c = int(p[0]), int(p[1]), int(p[2]), int(p[3])
                    if c == a or c == pa:
                        by[(st - 1) // every * every + every].add(a)
        except EOFError:
            pass
        _COP[world] = by
    return _COP[world].get(t, set())

def prepare(out, specs, calib=False):
    os.makedirs(out, exist_ok=True)
    for i in range(0, len(specs), 4):
        world, sp = os.path.abspath(specs[i]), int(specs[i + 1])
        steps = [int(specs[i + 2]), int(specs[i + 3])]
        vgx, cap = geometry(world)
        name = f"{os.path.basename(os.path.dirname(world))}_{os.path.basename(world)}_s{sp}_t{steps[0]}" + ("_copiers" if calib else "")
        d = os.path.join(out, name)
        cells = {}
        for step in steps:
            ckpt = os.path.join(world, f"checkpoint_{step}.txt.gz")
            ves = lambda x, y: y * vgx + x // cap
            R = copiers(world, step)
            ms = mols(ckpt)
            # the tracked vesicles: those holding the candidate species (in both modes)
            held = sorted({ves(x, y) for x, y, s in ms if s == sp})
            hs = set(held)
            # target and control pool (B2_PLAN.md, corrected control): candidate mode: the species,
            # and molecules that are neither it nor a copier; --copiers: copier molecules, and
            # molecules that are not copiers
            cand, other = defaultdict(list), defaultdict(list)
            for x, y, s in ms:
                v = ves(x, y)
                if v not in hs:
                    continue
                if (s in R) if calib else (s == sp):
                    cand[v].append((x, y))
                elif s not in R:
                    other[v].append((x, y))
            tot = defaultdict(int)
            for x, y, s in ms:
                tot[ves(x, y)] += 1
            share = {v: len(cand[v]) / tot[v] for v in held}
            fr = {}
            if not held:
                print(f"{name} t {step}: species {sp} has no molecules: no valid fraction")
            for f in ((DOSES if calib else FRACS) if held else ()):
                k = {v: math.floor(f * len(cand[v]) + 0.5) for v in held}
                kept = [v for v in held if len(other[v]) >= k[v]]
                excl = [v for v in held if len(other[v]) < k[v]]
                n = sum(k[v] for v in kept)
                ks = sorted(share[v] for v in kept)
                info = dict(held=len(held), kept=kept, excluded=[[v, round(share[v], 3)] for v in excl], removed=n,
                            kept_share_median=round(ks[len(ks) // 2], 3) if ks else None)
                if len(kept) < KEEP * len(held) or n == 0:
                    info["valid"] = False
                    fr[str(f)] = info
                    print(f"{name} t {step} f {f}: INVALID: {len(kept)} of {len(held)} vesicles matchable (< 80%)" if n else
                          f"{name} t {step} f {f}: INVALID: nothing to remove")
                    continue
                info["valid"] = True
                rng = random.Random(f"{world}|{sp}|{step}|{f}")
                a, b = [], []
                for v in kept:
                    a += rng.sample(sorted(cand[v]), k[v])
                    b += rng.sample(sorted(other[v]), k[v])
                for arm, cl in (("a", a), ("b", b)):
                    ad = os.path.join(d, f"c{step}", f"f{f}", arm)
                    base = os.path.join(ad, "base")
                    os.makedirs(base, exist_ok=True)
                    with open(os.path.join(ad, "cells.txt"), "w") as fh:
                        fh.writelines(f"{x} {y}\n" for x, y in cl)
                    r = subprocess.run([GPU, "knockout", ckpt, base, os.path.join(ad, "cells.txt")], capture_output=True, text=True)
                    if r.returncode:
                        sys.exit(r.stderr)
                    for sd in SEEDS:
                        rd = os.path.join(ad, f"r{sd}")
                        if os.path.exists(rd):
                            shutil.rmtree(rd)
                        os.makedirs(rd)
                        shutil.copy(os.path.join(base, f"checkpoint_{step}.txt.gz"), rd)
                fr[str(f)] = info
                ex = ", ".join(f"{s_:.2f}" for _, s_ in info["excluded"])
                print(f"{name} t {step} f {f}: {n} molecules from each arm; {len(kept)} of {len(held)} vesicles kept"
                      + (f"; excluded shares {ex}" if excl else "") + f"; kept median share {info['kept_share_median']}")
            cells[str(step)] = dict(fractions=fr, molecules=sum(len(cand[v]) for v in held), held=len(held), copiers=len(R))
        c = dict(name=name, world=world, species=sp, steps=steps, cells=cells, vgx=vgx, cap=cap, target="copiers" if calib else "species")
        os.makedirs(d, exist_ok=True)
        json.dump(c, open(os.path.join(d, "cand.json"), "w"))

def cands_of(out):
    return [json.load(open(os.path.join(out, n, "cand.json"))) for n in sorted(os.listdir(out)) if os.path.exists(os.path.join(out, n, "cand.json"))]

def run(out, device):
    # a smol-gpu batch needs the same vesicle settings: batches by reseed and settings group
    keys = ("VGRIDX", "VGRIDY", "V_CAP", "V_DECAY", "V_SHUFFLE", "V_BREAK", "V_MIGRATE", "V_MIGRATE_FRAC", "DECAY", "MUTATE", "MAXLEN")
    groups = defaultdict(list)
    for c in cands_of(out):
        cf = conf(os.path.join(c["world"], "run.conf"))
        for step, cell in c["cells"].items():
            for f, v in cell["fractions"].items():
                if v["valid"]:
                    for arm in "ab":
                        groups[tuple(cf.get(k) for k in keys)].append(os.path.join(out, c["name"], f"c{step}", f"f{f}", arm, "r{sd}", f"checkpoint_{step}.txt.gz"))
    nb = 0
    for sd in SEEDS:
        for g in groups.values():
            for i in range(0, len(g), BATCH):
                ins = [p.replace("r{sd}", f"r{sd}") for p in g[i:i + BATCH]]
                r = subprocess.run([GPU, "resume", "--device", str(device), "--steps", str(STEPS), "--reseed", str(sd), "--set", "V_DIVLOG=1",
                                    "--log", "log.txt"] + ins, capture_output=True, text=True)
                open(os.path.join(out, f"resume_{nb}.err"), "w").write(r.stderr)
                if r.returncode:
                    sys.exit(f"reseed {sd}: smol-gpu failed, see {out}/resume_{nb}.err")
                nb += 1
    print(f"{nb} batches run")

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

def cell_dir(row):
    """row: seed -> (a divisions, b divisions); (direction, ratio)"""
    fewer = sum(row[s][0] < row[s][1] for s in SEEDS)
    more = sum(row[s][0] > row[s][1] for s in SEEDS)
    A = sum(row[s][0] for s in SEEDS); B = sum(row[s][1] for s in SEEDS)
    ratio = A / B if B else float("inf")
    d = "helper" if fewer >= 4 and ratio <= 0.9 else "parasite" if more >= 4 and ratio >= 1.1 else "-"
    return d, ratio

def overall(cells):
    """cells: step -> {f: (direction, ratio)} over valid fractions"""
    allc = [(st, f, d, r) for st, fs in cells.items() for f, (d, r) in fs.items()]
    if not allc:
        return "untestable"
    if any(not fs for fs in cells.values()):
        return "neutral"          # (i) fails: a checkpoint without a valid fraction
    for kind in ("helper", "parasite"):
        n = sum(1 for c in allc if c[2] == kind)
        other = "parasite" if kind == "helper" else "helper"
        if n * 2 > len(allc) and not any(c[2] == other for c in allc) and all(any(d == kind for d, _ in fs.values()) for fs in cells.values()):
            multi = [fs for fs in cells.values() if len(fs) >= 2]
            if not multi:
                return f"{kind}-direction, dose-response untestable"
            ok = True
            for fs in multi:
                lo, hi = fs[min(fs, key=float)][1], fs[max(fs, key=float)][1]
                ok &= hi < lo if kind == "helper" else hi > lo
            return kind if ok else "neutral (no dose-response)"
    return "neutral"

def read(out):
    res = []
    for c in cands_of(out):
        vgx, cap = c["vgx"], c["cap"]
        cells, lines = {}, []
        for step, cell in c["cells"].items():
            cells[step] = {}
            for f, fv in cell["fractions"].items():
                ex = ", ".join(f"{s_:.2f}" for _, s_ in fv["excluded"])
                desc = f"kept {len(fv['kept'])}/{fv['held']} vesicles" + (f" (excluded shares {ex})" if fv["excluded"] else "")
                if not fv["valid"]:
                    lines.append(f"    t {step} f {f}: INVALID: {desc}"); continue
                row, alive = {}, {}
                for sd in SEEDS:
                    vals = []
                    for arm in "ab":
                        rdir = os.path.join(out, c["name"], f"c{step}", f"f{f}", arm, f"r{sd}")
                        ck = os.path.join(rdir, f"checkpoint_{int(step) + STEPS}.txt.gz")
                        dl = os.path.join(rdir, "divlog.tsv.gz")
                        if not os.path.exists(ck):
                            sys.exit(f"missing run {rdir}")
                        if os.path.exists(dl):
                            n, _, flagged = lineages(dl, fv["kept"])
                        else:
                            n, flagged = 0, set(fv["kept"])   # no death or division at all
                        occ = {y * vgx + x // cap for x, y, s in mols(ck)}
                        vals.append((n, len(flagged & occ)))
                    row[sd] = (vals[0][0], vals[1][0]); alive[sd] = (vals[0][1], vals[1][1])
                d, r = cell_dir(row)
                cells[step][f] = (d, r)
                runs = " ".join(f"{row[s][0]}/{row[s][1]}" for s in SEEDS)
                lines.append(f"    t {step} f {f}: {desc}; removed {fv['removed']}; divisions a/b by seed {runs}; ratio {r:.2f} -> {d}")
        v = overall(cells)
        print(f"{c['name']} (checkpoints {', '.join(map(str, c['steps']))}): {v}")
        print("\n".join(lines))
        res.append(dict(name=c["name"], verdict=v, cells={st: {f: dict(direction=d, ratio=r) for f, (d, r) in fs.items()} for st, fs in cells.items()}))
    json.dump(res, open(os.path.join(out, "verdicts.json"), "w"), indent=1)

def main():
    a = sys.argv[1:]
    if len(a) >= 2 and a[0] == "prepare":
        calib = "--copiers" in a
        rest = [x for x in a[2:] if x != "--copiers"]
        if len(rest) % 4:
            sys.exit(__doc__)
        prepare(a[1], rest, calib)
    elif len(a) >= 2 and a[0] == "run":
        run(a[1], a[a.index("--device") + 1] if "--device" in a else 0)
    elif len(a) == 2 and a[0] == "read":
        read(a[1])
    else:
        sys.exit(__doc__)

main()
