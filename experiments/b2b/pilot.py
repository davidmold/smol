#!/usr/bin/env python3
"""B2b pilots (docs/b2b_durability.md section 6): the copier ladder, the toughness ladder and the
filler nulls, for the knockout window and replicate count (B2B_PLAN.md).

    pilot.py prepare OUT --seeds N WORLD_DIR [WORLD_DIR ...]   (each world: checkpoints 400k and 500k)
    pilot.py run OUT [--device D] [--part I/K]
    pilot.py read OUT

No candidates exist before Stage 1, so a target is a (world, checkpoint) of G4 with a tracked set of
25 occupied vesicles chosen at random (Python's random, seeded from world and step); B2a's
candidates held a median of about 20-30 vesicles. Copiers: species with an exact copy in the 100k
window ending at the checkpoint. Arms per target (fillers AA; `keep` = the replaced molecule's
weight, `neutral` = 1.0), replacement in each tracked vesicle of round(d n_v) (halves up) of its
target molecules, at random:
  cop5, cop10, cop20      d = 5, 10, 20% of copier molecules, keep fillers (copier ladder)
  tk10/tn10, tk25/tn25, tk50/tn50   d = 10, 25, 50% of non-copier molecules, keep (tk) and neutral
                          (tn) fillers (toughness ladder; the toughness channel is tn vs tk)
  nullk, nulln            50% of the non-copier molecules of every occupied vesicle, keep / neutral
and the sham (the checkpoint unchanged). Every arm and the sham: reseeds 1..N, 5,000 steps,
V_DIVLOG 1, V_MEMBERS_EVERY 500.

Readout per run and window W in (1000, 2500, 5000): L = tracked-lineage vesicles alive at start + W
(flags as B2a's lineage replay of divlog to start + W, counted where vesmembers shows the slot
occupied at start + W; primary) and D = tracked-lineage divisions in the window (secondary).
x = log((arm + 0.5) / (reference + 0.5)) per seed: reference the sham (copier ladder, nulls,
tk, tn) or tk (toughness channel tn vs tk). read prints per arm and window the mean x, the SD within
target, |mean| / SD, and the replicates for 80% power (one-sample t, alpha 0.05/20 and 0.05/40).
"""
import gzip, json, math, os, random, shutil, subprocess, sys
from collections import defaultdict

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
os.environ.setdefault("B2KO", os.path.expanduser("~/smol-b2b"))
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "b2", "knockout.py")).read().replace("\nmain()\n", "\n")
exec(compile(src, "knockout.py", "exec"))

STEPS_P = 5000
WIN = (1000, 2500, 5000)
NTRACK = 25
CKPTS = (400000, 500000)
ARMSP = [("cop5", "cop", 0.05, "keep"), ("cop10", "cop", 0.1, "keep"), ("cop20", "cop", 0.2, "keep"),
         ("tk10", "non", 0.1, "keep"), ("tn10", "non", 0.1, "1.0"), ("tk25", "non", 0.25, "keep"), ("tn25", "non", 0.25, "1.0"),
         ("tk50", "non", 0.5, "keep"), ("tn50", "non", 0.5, "1.0"), ("nullk", "all", 0.5, "keep"), ("nulln", "all", 0.5, "1.0")]

def half_up(x):
    return math.floor(x + 0.5)

def stage(base, root, seeds, step):
    for sd in range(1, seeds + 1):
        rd = os.path.join(root, f"r{sd}")
        if os.path.exists(rd):
            shutil.rmtree(rd)
        os.makedirs(rd)
        shutil.copy(base, os.path.join(rd, f"checkpoint_{step}.txt.gz"))

def prepare(out, seeds, worlds):
    os.makedirs(out, exist_ok=True)
    targets = []
    for world in worlds:
        world = os.path.abspath(world)
        vgx, cap = geometry(world)
        name = "_".join(world.rstrip("/").split("/")[-4:])
        for step in CKPTS:
            ckpt = os.path.join(world, f"checkpoint_{step}.txt.gz")
            if not os.path.exists(ckpt):
                print(f"{name}: no checkpoint {step}"); continue
            R = copiers(world, step)
            ms = mols(ckpt)
            ves = lambda x, y: y * vgx + x // cap
            occ = sorted({ves(x, y) for x, y, s in ms})
            rng = random.Random(f"{world}|track|{step}")
            tracked = sorted(rng.sample(occ, min(NTRACK, len(occ))))
            ts = set(tracked)
            td = os.path.join(out, name, f"c{step}")
            for arm, kind, d, wt in ARMSP:
                pool = defaultdict(list)
                for x, y, s in ms:
                    v = ves(x, y)
                    if kind != "all" and v not in ts:
                        continue
                    if (s in R) if kind == "cop" else (s not in R):
                        pool[v].append((x, y))
                r = random.Random(f"{world}|{step}|{arm}")
                pick = []
                for v in sorted(pool):
                    pick += r.sample(sorted(pool[v]), half_up(d * len(pool[v])))
                ad = os.path.join(td, arm)
                os.makedirs(os.path.join(ad, "base"), exist_ok=True)
                with open(os.path.join(ad, "cells.txt"), "w") as fh:
                    fh.writelines(f"{x} {y}\n" for x, y in pick)
                rr = subprocess.run([GPU, "knockout", ckpt, os.path.join(ad, "base"), os.path.join(ad, "cells.txt"), "--filler", "AA", "--filler-weight", wt],
                                    capture_output=True, text=True)
                if rr.returncode:
                    sys.exit(rr.stderr)
                stage(os.path.join(ad, "base", f"checkpoint_{step}.txt.gz"), ad, seeds, step)
            stage(ckpt, os.path.join(td, "sham"), seeds, step)
            targets.append(dict(name=name, world=world, step=step, tracked=tracked, occupied=occ, vgx=vgx, cap=cap))
        print(f"{name}: prepared")
    json.dump(dict(seeds=seeds, targets=targets), open(os.path.join(out, "plan.json"), "w"))
    print(f"{len(targets)} targets x {len(ARMSP) + 1} arms x {seeds} seeds = {len(targets) * (len(ARMSP) + 1) * seeds} runs")

def run(out, device, part):
    P = json.load(open(os.path.join(out, "plan.json")))
    keys = ("VGRIDX", "VGRIDY", "V_CAP", "V_DECAY", "V_MIGRATE", "V_MIGRATE_FRAC", "DECAY", "MUTATE", "MAXLEN",
            "V_DECAY_CHEM", "V_DECAY_CHEM_SEED", "V_DECAY_CHEM_DECOUPLE")
    groups = defaultdict(list)
    for t in P["targets"]:
        cf = conf(os.path.join(t["world"], "run.conf"))
        k = tuple(cf.get(x) for x in keys)
        for arm in ["sham"] + [a for a, *_ in ARMSP]:
            for sd in range(1, P["seeds"] + 1):
                groups[(k, sd)].append(os.path.join(out, t["name"], f"c{t['step']}", arm, f"r{sd}", f"checkpoint_{t['step']}.txt.gz"))
    batches = [(sd, g[i:i + BATCH]) for (k, sd), g in sorted(groups.items(), key=lambda x: (x[0][1], x[0][0])) for i in range(0, len(g), BATCH)]
    i0, k0 = part
    for bi, (sd, b) in enumerate(batches):
        if bi % k0 != i0 or all(os.path.exists(os.path.join(os.path.dirname(p), "log.txt")) for p in b):
            continue
        r = subprocess.run([GPU, "resume", "--device", str(device), "--steps", str(STEPS_P), "--reseed", str(sd),
                            "--set", "V_DIVLOG=1", "--set", "V_MEMBERS_EVERY=500", "--log", "log.txt"] + b, capture_output=True, text=True)
        if r.returncode:
            open(os.path.join(out, f"failed_{bi}.err"), "w").write(r.stderr)
            sys.exit(f"batch {bi} failed")
    print(f"part {i0}/{k0}: {len(batches)} batches in all, done")

def members_at(rd, steps):
    occ = defaultdict(set)
    p = os.path.join(rd, "vesmembers.tsv.gz")
    if os.path.exists(p):
        with gzip.open(p, "rt") as f:
            for l in f:
                q = l.split("\t", 2)
                t = int(q[0])
                if t in steps:
                    occ[t].add(int(q[1]))
    return occ

def readout(rd, tracked, start):
    """{W: (L, D)}"""
    occ = members_at(rd, {start + w for w in WIN})
    flag = defaultdict(bool)
    for v in tracked:
        flag[v] = True
    res, D, wi = {}, 0, 0
    def close(w):
        return (sum(1 for v, b in flag.items() if b and v in occ.get(start + w, set())), D)
    dl = os.path.join(rd, "divlog.tsv.gz")
    if os.path.exists(dl):
        with gzip.open(dl, "rt") as f:
            for l in f:
                p = l.split()
                t = int(p[0])
                while wi < len(WIN) and t > start + WIN[wi]:
                    res[WIN[wi]] = close(WIN[wi]); wi += 1
                if p[1] == "D":
                    flag[int(p[2])] = False
                else:
                    v, u = int(p[3]), int(p[4])
                    if flag[v]:
                        D += 1
                    if u >= 0:
                        flag[u] = flag[v]
    while wi < len(WIN):
        res[WIN[wi]] = close(WIN[wi]); wi += 1
    return res

def n_power(delta, sd, alpha):
    from scipy import stats
    if not delta or not sd or sd != sd:
        return None
    for n in range(3, 5000):
        df = n - 1
        tc = stats.t.ppf(1 - alpha / 2, df)
        nc = abs(delta) / sd * math.sqrt(n)
        if 1 - stats.nct.cdf(tc, df, nc) + stats.nct.cdf(-tc, df, nc) >= 0.8:
            return n
    return None

def read(out):
    P = json.load(open(os.path.join(out, "plan.json")))
    S = P["seeds"]
    rows = defaultdict(list)   # (mode, contrast, metric, W) -> [(target, x)]
    for t in P["targets"]:
        mode = os.path.basename(os.path.dirname(t["world"]))     # cpl / dec
        base = os.path.join(out, t["name"], f"c{t['step']}")
        tr = t["tracked"]
        ro = {arm: [readout(os.path.join(base, arm, f"r{sd}"), tr, t["step"]) for sd in range(1, S + 1)] for arm in ["sham"] + [a for a, *_ in ARMSP]}
        ro_all = {arm: [readout(os.path.join(base, arm, f"r{sd}"), t["occupied"], t["step"]) for sd in range(1, S + 1)] for arm in ("sham", "nullk", "nulln")}
        tid = f"{t['name']}@{t['step']}"
        contrasts = [(a, a, "sham") for a, *_ in ARMSP] + [(f"tough{d}", f"tn{d}", f"tk{d}") for d in (10, 25, 50)]
        for lab, a, b in contrasts:
            for w in WIN:
                for mi, metric in ((0, "L"), (1, "D")):
                    for sd in range(S):
                        x = math.log((ro[a][sd][w][mi] + 0.5) / (ro[b][sd][w][mi] + 0.5))
                        rows[(mode, lab, metric, w)].append((tid, x))
        for a in ("nullk", "nulln"):
            for w in WIN:
                for mi, metric in ((0, "L"), (1, "D")):
                    for sd in range(S):
                        x = math.log((ro_all[a][sd][w][mi] + 0.5) / (ro_all["sham"][sd][w][mi] + 0.5))
                        rows[(mode, a + "_all", metric, w)].append((tid, x))
    out_rows = []
    print("per-seed x = log((arm + 0.5) / (reference + 0.5)); L = tracked lineages alive at the window's end (primary), D = their divisions")
    print("mode contrast metric window: mean x [ratio], SD within target, |mean|/SD, n for 80% power at alpha 0.05/20 and 0.05/40")
    for key in sorted(rows):
        xs = rows[key]
        by = defaultdict(list)
        for tid, x in xs:
            by[tid].append(x)
        m = sum(x for _, x in xs) / len(xs)
        res = [x - sum(v) / len(v) for v in by.values() for x in v]
        sw = math.sqrt(sum(r * r for r in res) / max(len(res) - len(by), 1))
        n20, n40 = n_power(m, sw, 0.05 / 20), n_power(m, sw, 0.05 / 40)
        se = sw / math.sqrt(len(xs))
        print(f"{key[0]} {key[1]:8s} {key[2]} {key[3]:5d}: mean {m:+.4f} [{math.exp(m):.3f}] (SE {se:.4f}), SD {sw:.3f}, |m|/SD {abs(m) / sw if sw else 0:.3f}, n {n20} / {n40}  ({len(xs)} values, {len(by)} targets)")
        out_rows.append(dict(mode=key[0], contrast=key[1], metric=key[2], window=key[3], mean=m, sd=sw, se=se, n20=n20, n40=n40, n=len(xs)))
    json.dump(out_rows, open(os.path.join(out, "pilot_summary.json"), "w"), indent=1)

def main():
    a = ARGS
    if a and a[0] == "prepare":
        seeds = int(a[a.index("--seeds") + 1])
        ws = [x for i, x in enumerate(a[2:], 2) if x != "--seeds" and a[i - 1] != "--seeds"]
        prepare(a[1], seeds, ws)
    elif a and a[0] == "run":
        run(a[1], a[a.index("--device") + 1] if "--device" in a else "0", tuple(map(int, a[a.index("--part") + 1].split("/"))) if "--part" in a else (0, 1))
    elif a and a[0] == "read":
        read(a[1])
    else:
        sys.exit(__doc__)

main()
