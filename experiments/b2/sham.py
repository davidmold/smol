#!/usr/bin/env python3
"""Unperturbed sister runs (shams) for knockout checkpoints, and the pilot analysis for the power
calculation (B2_PLAN.md: knockout redesign).

    sham.py prepare SHAMDIR KO_DIR [KO_DIR ...]     one sham per (world, checkpoint) in the KO
                                                     dirs' cand.json, seeds as knockout.py
    sham.py run SHAMDIR [--device D]
    sham.py pilot SHAMDIR KO_DIR [KO_DIR ...]       per-seed log division ratios against the sham

A sham resumes the checkpoint unchanged with the same reseed as the knockout runs (5,000 steps,
V_DIVLOG 1), so knockout and sham differ only by the removal. The readout of a sham for a given
tracked set is the same lineage replay as knockout.py's.

pilot: for every knockout cell (candidate or copier-ladder target, checkpoint, fraction or
dose), per seed: x = log((D_arm + 0.5) / (D_sham + 0.5)), D the divisions in the cell's tracked
lineages over the readout window (W in 1000, 2500, 5000 steps), for arm (a) (the target removed)
and arm (b) (the control removal). Prints per dose/fraction the mean and SD of x, the within-cell
SD (seed-to-seed, the residual of a candidate's own mean), and the seeds needed for 80% power.
"""
import gzip, json, math, os, shutil, subprocess, sys
from collections import defaultdict

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "knockout.py")).read().replace("\nmain()\n", "\n")
exec(compile(src, "knockout.py", "exec"))

def sham_dir(out, world, step):
    return os.path.join(out, f"{os.path.basename(os.path.dirname(world))}_{os.path.basename(world)}", f"c{step}")

def prepare_sham(out, kos):
    todo = set()
    for ko in kos:
        for c in cands_of(ko):
            for st in c["steps"]:
                todo.add((c["world"], int(st)))
    for world, step in sorted(todo):
        for sd in SEEDS:
            rd = os.path.join(sham_dir(out, world, step), f"r{sd}")
            if os.path.exists(rd):
                shutil.rmtree(rd)
            os.makedirs(rd)
            shutil.copy(os.path.join(world, f"checkpoint_{step}.txt.gz"), rd)
    json.dump(sorted(todo), open(os.path.join(out, "shams.json"), "w"))
    print(f"{len(todo)} checkpoints x {len(SEEDS)} seeds prepared")

def run_sham(out, device):
    keys = ("VGRIDX", "VGRIDY", "V_CAP", "V_DECAY", "V_SHUFFLE", "V_BREAK", "V_MIGRATE", "V_MIGRATE_FRAC", "DECAY", "MUTATE", "MAXLEN")
    groups = defaultdict(list)
    for world, step in json.load(open(os.path.join(out, "shams.json"))):
        cf = conf(os.path.join(world, "run.conf"))
        groups[tuple(cf.get(k) for k in keys)].append(os.path.join(sham_dir(out, world, step), "r{sd}", f"checkpoint_{step}.txt.gz"))
    nb = 0
    for sd in SEEDS:
        for g in groups.values():
            for i in range(0, len(g), BATCH):
                ins = [p.replace("r{sd}", f"r{sd}") for p in g[i:i + BATCH]]
                r = subprocess.run([GPU, "resume", "--device", str(device), "--steps", str(STEPS), "--reseed", str(sd), "--set", "V_DIVLOG=1",
                                    "--log", "log.txt"] + ins, capture_output=True, text=True)
                open(os.path.join(out, f"resume_{nb}.err"), "w").write(r.stderr)
                if r.returncode:
                    sys.exit(f"sham reseed {sd}: smol-gpu failed")
                nb += 1
    print(f"{nb} batches run")

def divs(divlog, tracked, start, window):
    """tracked-lineage divisions in (start, start + window]"""
    flag = defaultdict(bool)
    for v in tracked:
        flag[v] = True
    n = 0
    if not os.path.exists(divlog):
        return 0
    with gzip.open(divlog, "rt") as f:
        for l in f:
            p = l.split()
            t = int(p[0])
            if p[1] == "D":
                flag[int(p[2])] = False
            else:
                v, u = int(p[3]), int(p[4])
                if flag[v] and t <= start + window:
                    n += 1
                if u >= 0:
                    flag[u] = flag[v]
    return n

def n_for_power(delta, sd, alpha, power=0.8):
    """smallest n for a two-sided one-sample t-test (noncentral t, normal approximation refined)"""
    from scipy import stats
    if delta == 0 or sd == 0:
        return None
    for n in range(3, 2000):
        df = n - 1
        tc = stats.t.ppf(1 - alpha / 2, df)
        nc = abs(delta) / sd * math.sqrt(n)
        p = 1 - stats.nct.cdf(tc, df, nc) + stats.nct.cdf(-tc, df, nc)
        if p >= power:
            return n
    return None

def pilot(out, kos):
    W = (1000, 2500, 5000)
    rows = []   # (kind, label, cell id, arm, window, seed, x)
    for ko in kos:
        for c in cands_of(ko):
            kind = c.get("target", "species")
            for st, cell in c["cells"].items():
                sdir = sham_dir(out, c["world"], int(st))
                for f, fv in cell["fractions"].items():
                    if not fv["valid"]:
                        continue
                    tr = fv["kept"]
                    for sd in SEEDS:
                        sh = os.path.join(sdir, f"r{sd}", "divlog.tsv.gz")
                        for arm in "ab":
                            dl = os.path.join(ko, c["name"], f"c{st}", f"f{f}", arm, f"r{sd}", "divlog.tsv.gz")
                            for w in W:
                                a = divs(dl, tr, int(st), w); b = divs(sh, tr, int(st), w)
                                rows.append((kind, f, c["name"], st, arm, w, sd, math.log((a + 0.5) / (b + 0.5))))
    json.dump(rows, open(os.path.join(out, "pilot_rows.json"), "w"))
    from statistics import mean, pstdev
    def summary(sel):
        xs = [r[7] for r in sel]
        # within-target SD: residuals from each target's own mean (both checkpoints pooled)
        by = defaultdict(list)
        for r in sel:
            by[r[2]].append(r[7])
        res = [x - mean(v) for v in by.values() for x in v if len(v) > 1]
        k = sum(1 for v in by.values() if len(v) > 1)
        sw = math.sqrt(sum(x * x for x in res) / max(len(res) - k, 1)) if res else float("nan")
        return mean(xs), pstdev(xs), sw, len(xs), len(by)
    print("per-seed x = log((D_knockout + 0.5) / (D_sham + 0.5)), divisions in the tracked lineages")
    for kind in ("copiers", "species"):
        for arm, armname in (("a", "target removed"), ("b", "control removal (non-copier, non-target)")):
            print(f"\n{kind} cells, arm {arm} ({armname}):")
            for w in W:
                for f in sorted({r[1] for r in rows if r[0] == kind}, key=float):
                    sel = [r for r in rows if r[0] == kind and r[4] == arm and r[5] == w and r[1] == f]
                    if sel:
                        m, s, sw, n, nt = summary(sel)
                        print(f"  window {w:5d}  {'dose' if kind == 'copiers' else 'f'} {f:>5}: mean {m:+.3f} (ratio {math.exp(m):.2f}), SD {s:.3f}, within-target SD {sw:.3f}  ({n} seed-values, {nt} targets)")
    # power for a 10% copier-equivalent effect
    print("\nseeds (replicates per candidate, the two checkpoints pooled) for 80% power, one-sample t on x:")
    for w in W:
        sel = [r for r in rows if r[0] == "copiers" and r[4] == "a" and r[5] == w and r[1] == "0.1"]
        if not sel:
            continue
        m, s, sw, n, nt = summary(sel)
        for alpha, lab in ((0.05, "alpha 0.05"), (0.05 / 20, "alpha 0.05/20 (BH with 1 true of 20)"), (0.05 / 40, "alpha 0.05/40")):
            print(f"  window {w:5d}: delta {m:+.3f}, within-target SD {sw:.3f}: {lab}: n = {n_for_power(m, sw, alpha)}")

def main():
    a = ARGS
    if len(a) >= 3 and a[0] == "prepare":
        prepare_sham(a[1], a[2:])
    elif len(a) >= 2 and a[0] == "run":
        run_sham(a[1], a[a.index("--device") + 1] if "--device" in a else 0)
    elif len(a) >= 3 and a[0] == "pilot":
        pilot(a[1], a[2:])
    else:
        sys.exit(__doc__)

main()
