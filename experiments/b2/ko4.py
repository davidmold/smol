#!/usr/bin/env python3
"""B2a Stage 1 knockout, protocol v4 (experiments/b2/B2_PLAN.md: sham-paired, filler-replaced,
powered).

    ko4.py prepare OUT --seeds N CANDS_TSV RUNS_DIR [CANDS_TSV ...]   candidate and ladder arms + shams
    ko4.py null OUT --seeds N CANDS_TSV RUNS_DIR [...]                the filler-null pilot arms + shams
    ko4.py run OUT [--device D] [--part I/K]                          the resumed runs (2,500 steps)
    ko4.py read OUT [--mu0 X]                                         tests (main) or the null (pilot)

CANDS_TSV rows (census candidates.tsv with arm and world in front): arm world level id first last
windows knockout_step members seq; species rows are used, one test per row (a species with two
separate qualifying runs is two tests); rows naming the same world, species and checkpoints are
tested once. The two checkpoints: the run's middle window and the next (the previous if the
middle is the last).

Arms, per (candidate, checkpoint), in the vesicles holding the candidate (the tracked set):
  f1.0  every molecule of the candidate replaced by filler AA        (primary)
  f0.5  round(0.5 c_v) per vesicle, halves up, at random              (secondary)
  d0.05, d0.1, d0.2  round(d C_v) copier molecules per vesicle replaced (positive control)
and the sham (the checkpoint unchanged), shared by every arm at that checkpoint. Copiers: species
with an exact copy in the 100k window ending at the checkpoint. Replacement: `smol-gpu knockout
--filler AA` (World::replace_with: the molecule knocked out, its partner freed, a free AA in its
place). Random choices: Python's random, seeded from world, species, step and arm. Every arm and
sham is resumed with reseeds 1..N, 2,500 steps, V_DIVLOG 1.

null (pilot): per checkpoint, 50% of the non-copier molecules of every occupied vesicle
(round(0.5 n_v)) replaced by filler, against the sham.

read: per replicate (checkpoint, seed) x = log((D_arm + 0.5) / (D_sham + 0.5)), D the divisions
in the tracked lineages (the lineage replay of knockout.py) in the first W = 1000 steps (primary;
2500 reported). Per candidate: two-sided one-sample t of x at f1.0 against mu0, then
Benjamini-Hochberg at q = 0.05 over all candidates; helper / parasite / neutral; ladder: the
same test per dose, detection rate. For the null: the mean x over each candidate's tracked
vesicles and over all occupied vesicles, with 95% CIs.
"""
import gzip, json, math, os, random, shutil, subprocess, sys
from collections import defaultdict

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "knockout.py")).read().replace("\nmain()\n", "\n")
exec(compile(src, "knockout.py", "exec"))

STEPS4 = 2500
WINDOWS = (1000, 2500)
FILLER = "AA"
ARMS = (("f1.0", "species", 1.0), ("f0.5", "species", 0.5), ("d0.05", "copiers", 0.05), ("d0.1", "copiers", 0.1), ("d0.2", "copiers", 0.2))

def read_cands(pairs):
    """[(world, species, (step1, step2), label)] from (CANDS_TSV, RUNS_DIR) pairs, deduplicated"""
    out, seen = [], set()
    for tsv, runs in pairs:
        for l in open(tsv):
            p = l.rstrip("\n").split("\t")
            if len(p) < 10 or p[2] != "species":
                continue
            arm, world, sp, last, mid = p[0], p[1], int(p[3]), int(p[5]), int(p[7])
            nxt = mid + 100000 if mid + 100000 <= last else mid - 100000
            w = os.path.abspath(os.path.join(runs, arm, world))
            key = (w, sp, mid, nxt)
            if key in seen:
                continue
            seen.add(key)
            out.append((w, sp, (mid, nxt), f"{arm}_{world}_s{sp}_t{mid}"))
    return out

def half_up(x):
    return math.floor(x + 0.5)

def sham_path(out, world, step):
    return os.path.join(out, "sham", f"{os.path.basename(os.path.dirname(world))}_{os.path.basename(world)}", f"c{step}")

def stage(base_ckpt, rd_root, seeds, step):
    for sd in range(1, seeds + 1):
        rd = os.path.join(rd_root, f"r{sd}")
        if os.path.exists(rd):
            shutil.rmtree(rd)
        os.makedirs(rd)
        shutil.copy(base_ckpt, os.path.join(rd, f"checkpoint_{step}.txt.gz"))

def replace(ckpt, cells, d):
    os.makedirs(os.path.join(d, "base"), exist_ok=True)
    with open(os.path.join(d, "cells.txt"), "w") as fh:
        fh.writelines(f"{x} {y}\n" for x, y in cells)
    r = subprocess.run([GPU, "knockout", ckpt, os.path.join(d, "base"), os.path.join(d, "cells.txt"), "--filler", FILLER], capture_output=True, text=True)
    if r.returncode:
        sys.exit(r.stderr)
    return r.stderr.strip()

def prepare(out, seeds, pairs, null=False):
    os.makedirs(out, exist_ok=True)
    cands = read_cands(pairs)
    shams, units = set(), []
    for world, sp, steps, label in cands:
        vgx, cap = geometry(world)
        ves = lambda x, y: y * vgx + x // cap
        cells = {}
        for step in steps:
            ckpt = os.path.join(world, f"checkpoint_{step}.txt.gz")
            R = copiers(world, step)
            ms = mols(ckpt)
            held = sorted({ves(x, y) for x, y, s in ms if s == sp})
            hs = set(held)
            cells[str(step)] = dict(tracked=held, molecules=sum(1 for x, y, s in ms if s == sp))
            shams.add((world, step))
            if null:
                continue
            for arm, target, f in ARMS:
                pool = defaultdict(list)
                for x, y, s in ms:
                    v = ves(x, y)
                    if v in hs and ((s == sp) if target == "species" else (s in R)):
                        pool[v].append((x, y))
                rng = random.Random(f"{world}|{sp}|{step}|{arm}")
                pick = []
                for v in held:
                    pick += rng.sample(sorted(pool[v]), half_up(f * len(pool[v])))
                d = os.path.join(out, label, f"c{step}", arm)
                msg = replace(ckpt, pick, d)
                stage(os.path.join(d, "base", f"checkpoint_{step}.txt.gz"), d, seeds, step)
                cells[str(step)][arm] = len(pick)
        units.append(dict(label=label, world=world, species=sp, steps=list(steps), cells=cells, vgx=vgx, cap=cap))
        print(f"{label}: " + "; ".join(f"t {st}: {c['molecules']} molecules in {len(c['tracked'])} vesicles" +
                                       ("" if null else ", replaced " + " ".join(f"{a} {c[a]}" for a, _, _ in ARMS)) for st, c in cells.items()))
    # the filler null: per checkpoint, 50% of every occupied vesicle's non-copier molecules
    nulls = {}
    if null:
        for world, step in sorted(shams):
            vgx, cap = geometry(world)
            ves = lambda x, y: y * vgx + x // cap
            ckpt = os.path.join(world, f"checkpoint_{step}.txt.gz")
            R = copiers(world, step)
            pool = defaultdict(list)
            occ = set()
            for x, y, s in mols(ckpt):
                occ.add(ves(x, y))
                if s not in R:
                    pool[ves(x, y)].append((x, y))
            rng = random.Random(f"{world}|null|{step}")
            pick = []
            for v in sorted(pool):
                pick += rng.sample(sorted(pool[v]), half_up(0.5 * len(pool[v])))
            d = os.path.join(out, "null", f"{os.path.basename(os.path.dirname(world))}_{os.path.basename(world)}", f"c{step}")
            msg = replace(ckpt, pick, d)
            stage(os.path.join(d, "base", f"checkpoint_{step}.txt.gz"), d, seeds, step)
            nulls[f"{world}|{step}"] = dict(dir=d, occupied=sorted(occ), replaced=len(pick))
            print(f"null {os.path.basename(os.path.dirname(world))}/{os.path.basename(world)} t {step}: {len(pick)} non-copier molecules replaced in {len(occ)} vesicles")
    for world, step in sorted(shams):
        stage(os.path.join(world, f"checkpoint_{step}.txt.gz"), sham_path(out, world, step), seeds, step)
    json.dump(dict(seeds=seeds, null=null, units=units, nulls=nulls, shams=sorted([w, s] for w, s in shams)), open(os.path.join(out, "plan.json"), "w"), indent=1)
    print(f"{len(units)} candidates, {len(shams)} sham checkpoints, {seeds} seeds; runs: "
          f"{seeds * (len(shams) + (len(nulls) if null else sum(len(u['steps']) for u in units) * len(ARMS)))}")

def inputs(out):
    P = json.load(open(os.path.join(out, "plan.json")))
    seeds = P["seeds"]
    keys = ("VGRIDX", "VGRIDY", "V_CAP", "V_DECAY", "V_SHUFFLE", "V_BREAK", "V_MIGRATE", "V_MIGRATE_FRAC", "DECAY", "MUTATE", "MAXLEN")
    items = []   # (settings key, seed, path)
    def add(world, d, step):
        cf = conf(os.path.join(world, "run.conf"))
        k = tuple(cf.get(x) for x in keys)
        for sd in range(1, seeds + 1):
            items.append((k, sd, os.path.join(d, f"r{sd}", f"checkpoint_{step}.txt.gz")))
    for w, st in P["shams"]:
        add(w, sham_path(out, w, st), st)
    for u in P["units"]:
        for st in u["steps"]:
            if not P["null"]:
                for arm, _, _ in ARMS:
                    add(u["world"], os.path.join(out, u["label"], f"c{st}", arm), st)
    for key, n in P["nulls"].items():
        w, st = key.split("|")
        add(w, n["dir"], int(st))
    return items

def run(out, device, part):
    items = inputs(out)
    groups = defaultdict(list)
    for k, sd, p in items:
        groups[(k, sd)].append(p)
    batches = [g[i:i + BATCH] for (k, sd), g in sorted(groups.items(), key=lambda x: x[0][1]) for i in range(0, len(g), BATCH)]
    seeds = [sd for (k, sd), g in sorted(groups.items(), key=lambda x: x[0][1]) for i in range(0, len(g), BATCH)]
    i0, k0 = part
    for bi, (b, sd) in enumerate(zip(batches, seeds)):
        if bi % k0 != i0:
            continue
        if all(os.path.exists(os.path.join(os.path.dirname(p), "log.txt")) for p in b):
            continue
        r = subprocess.run([GPU, "resume", "--device", str(device), "--steps", str(STEPS4), "--reseed", str(sd), "--set", "V_DIVLOG=1",
                            "--log", "log.txt"] + b, capture_output=True, text=True)
        if r.returncode:
            open(os.path.join(out, f"failed_{bi}.err"), "w").write(r.stderr)
            sys.exit(f"batch {bi} (seed {sd}) failed")
    print(f"part {i0}/{k0}: {len(batches)} batches in all, done")

def divs(divlog, tracked, start, window):
    flag = defaultdict(bool)
    for v in tracked:
        flag[v] = True
    n = 0
    if not os.path.exists(divlog):
        return 0
    with gzip.open(divlog, "rt") as f:
        for l in f:
            p = l.split()
            if p[1] == "D":
                flag[int(p[2])] = False
            else:
                t, v, u = int(p[0]), int(p[3]), int(p[4])
                if flag[v] and t <= start + window:
                    n += 1
                if u >= 0:
                    flag[u] = flag[v]
    return n

def ttest(xs, mu0):
    from scipy import stats
    n = len(xs)
    m = sum(xs) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1)) if n > 1 else float("nan")
    se = sd / math.sqrt(n)
    t = (m - mu0) / se if se > 0 else 0.0
    p = 2 * stats.t.sf(abs(t), n - 1)
    h = stats.t.ppf(0.975, n - 1) * se
    return m, (m - h, m + h), p

def bh(ps):
    """Benjamini-Hochberg adjusted q-values"""
    n = len(ps)
    order = sorted(range(n), key=lambda i: ps[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, ps[i] * n / rank)
        q[i] = prev
    return q

def xs_of(out, P, world, step, d, tracked, sham_tracked=None):
    res = {w: [] for w in WINDOWS}
    for sd in range(1, P["seeds"] + 1):
        dl = os.path.join(d, f"r{sd}", "divlog.tsv.gz")
        sh = os.path.join(sham_path(out, world, step), f"r{sd}", "divlog.tsv.gz")
        if not os.path.exists(os.path.join(d, f"r{sd}", "log.txt")) or not os.path.exists(os.path.join(sham_path(out, world, step), f"r{sd}", "log.txt")):
            sys.exit(f"missing run under {d} or its sham (seed {sd})")
        for w in WINDOWS:
            a = divs(dl, tracked, step, w); b = divs(sh, tracked, step, w)
            res[w].append(math.log((a + 0.5) / (b + 0.5)))
    return res

def read(out, mu0):
    P = json.load(open(os.path.join(out, "plan.json")))
    if P["null"]:
        cand_x = {w: [] for w in WINDOWS}; all_x = {w: [] for w in WINDOWS}
        for key, n in P["nulls"].items():
            world, st = key.split("|"); st = int(st)
            r = xs_of(out, P, world, st, n["dir"], n["occupied"])
            for w in WINDOWS:
                all_x[w] += r[w]
            for u in P["units"]:
                if u["world"] == world and str(st) in u["cells"]:
                    r = xs_of(out, P, world, st, n["dir"], u["cells"][str(st)]["tracked"])
                    for w in WINDOWS:
                        cand_x[w] += r[w]
        for w in WINDOWS:
            for lab, xs in (("candidates' tracked vesicles", cand_x[w]), ("all occupied vesicles", all_x[w])):
                m, ci, p = ttest(xs, 0.0)
                print(f"filler null, window {w}, {lab}: mean x {m:+.4f} (ratio {math.exp(m):.3f}), 95% CI [{ci[0]:+.4f}, {ci[1]:+.4f}], p {p:.3g}, n {len(xs)}")
        m, ci, p = ttest(cand_x[1000], 0.0)
        mu = 0.0 if ci[0] <= 0 <= ci[1] else m
        print(f"mu0 (B2_PLAN rule: 0 if the 95% CI over the candidates' tracked vesicles at 1,000 steps contains 0): {mu:+.4f}")
        json.dump(dict(mu0=mu, mean=m, ci=ci), open(os.path.join(out, "mu0.json"), "w"))
        return
    rows = []
    for u in P["units"]:
        per = {}
        for arm, _, _ in ARMS:
            x = {w: [] for w in WINDOWS}
            for st in u["steps"]:
                r = xs_of(out, P, u["world"], st, os.path.join(out, u["label"], f"c{st}", arm), u["cells"][str(st)]["tracked"])
                for w in WINDOWS:
                    x[w] += r[w]
            per[arm] = {w: ttest(x[w], mu0) for w in WINDOWS}
        rows.append((u, per))
    res = []
    for arm, _, _ in ARMS:
        ps = [per[arm][1000][2] for u, per in rows]
        qs = bh(ps)
        for (u, per), q in zip(rows, qs):
            per[arm]["q"] = q
    print(f"mu0 {mu0:+.4f}; window 1000 primary; BH over {len(rows)} candidates per arm")
    for u, per in rows:
        m, ci, p = per["f1.0"][1000]; q = per["f1.0"]["q"]
        v = ("helper" if m < mu0 else "parasite") if q < 0.05 else "neutral"
        m25 = per["f1.0"][2500][0]; m05 = per["f0.5"][1000][0]
        lad = " ".join(f"{a} {per[a][1000][0]:+.3f}{'*' if per[a]['q'] < 0.05 else ''}" for a in ("d0.05", "d0.1", "d0.2"))
        print(f"{u['label']}: f1.0 x {m:+.4f} (ratio {math.exp(m):.3f}) CI [{ci[0]:+.3f}, {ci[1]:+.3f}] p {p:.3g} q {q:.3g} -> {v}; "
              f"f0.5 {m05:+.3f}; 2500-step f1.0 {m25:+.3f}; ladder {lad}")
        res.append(dict(label=u["label"], world=u["world"], species=u["species"], steps=u["steps"], verdict=v,
                        arms={a: dict(mean1000=per[a][1000][0], ci1000=per[a][1000][1], p1000=per[a][1000][2], q=per[a]["q"], mean2500=per[a][2500][0]) for a, _, _ in ARMS}))
    for a in ("d0.05", "d0.1", "d0.2"):
        k = sum(1 for u, per in rows if per[a]["q"] < 0.05 and per[a][1000][0] < mu0)
        print(f"ladder {a}: BH-significant and below mu0 in {k} of {len(rows)} targets ({k / len(rows):.0%})")
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1)

def main():
    a = ARGS
    if a and a[0] in ("prepare", "null"):
        seeds = int(a[a.index("--seeds") + 1])
        rest = [x for i, x in enumerate(a[2:], 2) if x != "--seeds" and a[i - 1] != "--seeds"]
        prepare(a[1], seeds, list(zip(rest[0::2], rest[1::2])), null=a[0] == "null")
    elif a and a[0] == "run":
        dev = a[a.index("--device") + 1] if "--device" in a else "0"
        part = tuple(map(int, a[a.index("--part") + 1].split("/"))) if "--part" in a else (0, 1)
        run(a[1], dev, part)
    elif a and a[0] == "read":
        read(a[1], float(a[a.index("--mu0") + 1]) if "--mu0" in a else 0.0)
    else:
        sys.exit(__doc__)

main()
