#!/usr/bin/env python3
"""f16_test.py sites | setup | run SITE GENO | score     (run on aida; output ~/smol/runs/f16/)

Test of the findings-16 prediction, as fixed in F16_TEST_PLAN.md (neighbourhood x genotype,
matched sites with minimum spacing, W26 and E1 adjacent pairs into seed21021 at 9.9M).
"""
import sys, os, re, json, gzip, random, subprocess, collections, shutil
H = os.path.expanduser("~"); RUNS = f"{H}/smol/runs"; OUT = f"{RUNS}/f16"
SRC = f"{RUNS}/natural/_src/s21_9.9M"; STEP = 9900000; CK = f"checkpoint_{STEP}.txt.gz"
B = f"{H}/smol-src/target/release"; T = f"{H}/smol-src/tools"
GENO = {"W26": "Q>BO^$O%H>C$===?O>A$$T$TQ>", "E1": "$>B$^>B$R$OG^B>C%TB$=E===?>ZNCOOO^H$$D$D>>"}
NSITE, STEPS, SPACING, MOTIF, TRACEMAX, MECH = 60, 200000, 4, ">C$==", 100000, 5000

def grid():
    L = gzip.open(f"{SRC}/{CK}", "rt").read().split("\n")
    n = int(L[4].split()[1]); conf = L[5:5 + n]
    gx = next(int(float(l.split()[1])) for l in conf if l.split()[:1] == ["GRIDX"])
    gy = next(int(float(l.split()[1])) for l in conf if l.split()[:1] == ["GRIDY"])
    i = 5 + n; m = int(L[i + 2].split()[1]); g = {}
    for l in L[i + 3:i + 3 + m]:
        p = l.split(); g[(int(p[1]), int(p[2]))] = p[4].replace(".", "")
    return gx, gy, g

def sites():
    gx, gy, g = grid(); fam, non = [], []
    for (x, y) in g:
        x2 = (x + 1) % gx
        if (x2, y) not in g: continue
        nb = [((x + dx) % gx, (y + dy) % gy) for dx in (-1, 0, 1, 2) for dy in (-1, 0, 1)]
        nb = [c for c in nb if c not in ((x, y), (x2, y))]
        share = sum(1 for c in nb if c in g and MOTIF in g[c]) / len(nb)
        if share >= 0.7: fam.append((x, y, share))
        elif share < 0.3: non.append((x, y, share))
    def cheb(a, b):
        best = 99
        for ax in (a[0], (a[0] + 1) % gx):
            for bx in (b[0], (b[0] + 1) % gx):
                dx = min(abs(ax - bx), gx - abs(ax - bx)); dy = min(abs(a[1] - b[1]), gy - abs(a[1] - b[1]))
                best = min(best, max(dx, dy))
        return best
    rng = random.Random(20261129); rng.shuffle(fam); rng.shuffle(non)
    chosen = {"family": [], "nonfamily": []}; pools = {"family": iter(fam), "nonfamily": iter(non)}
    while any(len(v) < NSITE for v in chosen.values()):
        progress = False
        for grp in ("family", "nonfamily"):
            if len(chosen[grp]) >= NSITE: continue
            for s in pools[grp]:
                if all(cheb(s, c) >= SPACING for v in chosen.values() for c in v):
                    chosen[grp].append(s); progress = True; break
        if not progress: break
    out = []
    for grp in ("family", "nonfamily"):
        for x, y, sh in chosen[grp]:
            out.append({"site": len(out), "group": grp, "x": x, "y": y, "family_share": sh})
    os.makedirs(OUT, exist_ok=True); json.dump(out, open(f"{OUT}/sites.json", "w"), indent=1)
    print(f"candidate sites: family {len(fam)}, non-family {len(non)}; chosen {len(chosen['family'])} + "
          f"{len(chosen['nonfamily'])} with Chebyshev spacing >= {SPACING}")

def setup():
    S = json.load(open(f"{OUT}/sites.json"))
    with open(f"{OUT}/jobs.txt", "w") as f:
        for s in S:
            for g in GENO: f.write(f"python3 {os.path.abspath(__file__)} run {s['site']} {g}\n")
    print(2 * len(S), "jobs")

def trace_summary(d, t0):
    alive, n, nlines, mech_n, mech_m = set(), 0, 0, 0, 0
    for l in open(f"{d}/trace.tsv"):
        nlines += 1; p = l.rstrip("\n").split("\t"); t = int(p[0]); ev = p[1]
        if ev == "tag": alive.add((p[2], p[3]))
        elif ev == "prod":
            if p[12] == "1": alive.add((p[13], p[0]))
            if t < t0 + MECH and p[5] == "0" and p[9] == "1":
                mech_n += 1; mech_m += p[12] == "1"
        elif ev == "die": alive.discard((p[2], p[3]))
    return {"lineage_alive": len(alive), "trace_capped": nlines >= TRACEMAX, "mech_products": mech_n, "mech_members": mech_m}

def run():
    site, geno = int(sys.argv[2]), sys.argv[3]
    s = json.load(open(f"{OUT}/sites.json"))[site]; seq = GENO[geno]
    d = f"{OUT}/s{site:03d}/{geno}"
    if os.path.exists(f"{d}/result.json"): return
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    gx = 125
    cells = [(s["x"], s["y"]), ((s["x"] + 1) % gx, s["y"])]
    ops = ["--live-species", "--set", "NSTEPS", str(STEP + STEPS), "--set", "GZIPLOGS", "1",
           "--set", "SPECIESFORGET", "1", "--set", "OFFSPRINGLOG", "1", "--set", "CKPTEVERY", "100000000",
           "--set", "TRACESEQ", seq, "--set", "TRACEMAX", str(TRACEMAX),
           "--set", "TRACEAT", ";".join(f"{cx},{cy}" for cx, cy in cells)]
    for cx, cy in cells: ops += ["--put", f"{cx},{cy}", seq]
    open(f"{d}/intro.txt", "w").write(f"s21_9.9M {geno} site {site} {s['group']} cells={cells}\n")
    subprocess.run(["python3", f"{T}/ckpt_edit.py", SRC, CK, d, "--rng-seed", str(site + 1)] + ops,
                   check=True, stdout=subprocess.DEVNULL)
    with open(f"{d}/log.txt", "w") as f:
        subprocess.run([f"{B}/smol", "resume", CK, "--reseed", str(9500 + site)], cwd=d, stdout=f, stderr=subprocess.STDOUT)
    subprocess.run(["python3", f"{T}/transition_scan.py", d, "--every", "20000", "--min", "2", "--json", f"{d}/scan.json",
                    "--react", f"{B}/smol-react"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    sc = json.load(open(f"{d}/scan.json")); last = sc["rows"][-1] if sc.get("rows") else {}
    r = {"site": site, "group": s["group"], "geno": geno, "family_share": s["family_share"],
         "last_step": last.get("step"), "proc_share": last.get("proc_share"), **trace_summary(d, STEP)}
    r["proc10"] = (r["proc_share"] or 0) >= 0.10
    r["lineage_ok"] = r["lineage_alive"] > 0 or r["trace_capped"]
    r["established"] = r["proc10"] and r["lineage_ok"]
    json.dump(r, open(f"{d}/result.json", "w"))
    for f in os.listdir(d):
        if f not in ("result.json", "log.txt", "scan.json", "intro.txt", "trace.tsv"): os.remove(f"{d}/{f}")

def score():
    try:
        from scipy import stats
    except ImportError:
        py = f"{H}/smenv/bin/python"; os.execv(py, [py] + sys.argv)
    import numpy as np
    S = json.load(open(f"{OUT}/sites.json")); R = {}
    for s in S:
        for g in GENO:
            f = f"{OUT}/s{s['site']:03d}/{g}/result.json"
            if os.path.exists(f): R[(s["site"], g)] = json.load(open(f))
    missing = [(s["site"], g) for s in S for g in GENO if (s["site"], g) not in R]
    print(f"{len(R)} runs scored; missing: {missing or 'none'}")
    sites_ok = [s for s in S if all((s["site"], g) in R for g in GENO)]
    grp = {s["site"]: s["group"] for s in sites_ok}; ids = [s["site"] for s in sites_ok]
    rng = np.random.default_rng(1)
    def rate(g, G): v = [R[(i, g)]["established"] for i in ids if grp[i] == G]; return sum(v) / len(v), sum(v), len(v)
    print("\nEstablishment (processive share >= 10% at the end AND the introduced lineage alive / spread):")
    for g in GENO:
        for G in ("family", "nonfamily"):
            r, k, n = rate(g, G)
            p10 = sum(R[(i, g)]["proc10"] for i in ids if grp[i] == G); lok = sum(R[(i, g)]["lineage_ok"] for i in ids if grp[i] == G)
            print(f"  {g:4} {G:10} {k:2}/{n} = {r:.2f}   (proc >= 10%: {p10}; lineage alive/spread: {lok})")
    def D(lab, val):
        def dd(g): 
            f = [val[(i, g)] for i in ids if lab[i] == "family"]; n = [val[(i, g)] for i in ids if lab[i] == "nonfamily"]
            return (np.mean(f) - np.mean(n)) if f and n else float("nan")
        return dd("W26") - dd("E1"), dd("W26"), dd("E1")
    def perm(val, n=10000):
        obs, w, e = D(grp, val); labs = [grp[i] for i in ids]; cnt = 0
        for _ in range(n):
            sh = rng.permutation(labs); lab = dict(zip(ids, sh))
            if D(lab, val)[0] >= obs: cnt += 1
        return obs, w, e, (cnt + 1) / (n + 1)
    est = {(i, g): float(R[(i, g)]["established"]) for i in ids for g in GENO}
    obs, w, e, p = perm(est)
    print(f"\nInteraction (establishment): W26 family advantage {w:+.3f}, E1 {e:+.3f}; D = {obs:+.3f}; one-sided permutation p = {p:.3g}")
    k1 = sum(R[(i, 'W26')]['established'] for i in ids if grp[i] == 'family'); n1 = sum(1 for i in ids if grp[i] == 'family')
    k2 = sum(R[(i, 'W26')]['established'] for i in ids if grp[i] == 'nonfamily'); n2 = sum(1 for i in ids if grp[i] == 'nonfamily')
    print(f"W26 alone, family vs non-family: {k1}/{n1} vs {k2}/{n2}; one-sided Fisher p = "
          f"{stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]], alternative='greater').pvalue:.3g}")
    print("\nMechanistic readout (first 5k steps: products of residents running their code on a lineage member):")
    share = {}
    for g in GENO:
        for G in ("family", "nonfamily"):
            rows = [R[(i, g)] for i in ids if grp[i] == G]
            tot = sum(r["mech_products"] for r in rows); mem = sum(r["mech_members"] for r in rows)
            vals = [r["mech_members"] / r["mech_products"] for r in rows if r["mech_products"] >= 5]
            print(f"  {g:4} {G:10} products {tot:6}, pooled member share {mem / tot if tot else float('nan'):.3f}; "
                  f"sites with >= 5 products {len(vals)}, median site share {np.median(vals) if vals else float('nan'):.3f}")
        for i in ids:
            r = R[(i, g)]
            if r["mech_products"] >= 5: share[(i, g)] = r["mech_members"] / r["mech_products"]
    fv = [share[(i, "W26")] for i in ids if grp[i] == "family" and (i, "W26") in share]
    nv = [share[(i, "W26")] for i in ids if grp[i] == "nonfamily" and (i, "W26") in share]
    if len(fv) >= 3 and len(nv) >= 3:
        u = stats.mannwhitneyu(fv, nv, alternative="greater")
        bd = stats.bootstrap((np.array(fv), np.array(nv)), lambda a, b: np.median(a) - np.median(b), n_resamples=9999,
                             method="percentile", random_state=rng).confidence_interval
        print(f"W26 site share, family vs non-family: medians {np.median(fv):.3f} vs {np.median(nv):.3f} "
              f"[difference 95% CI {bd.low:+.3f}, {bd.high:+.3f}]; one-sided Mann-Whitney p = {u.pvalue:.3g}")
    both = [i for i in ids if (i, "W26") in share and (i, "E1") in share]
    if len(both) >= 6:
        sv = {(i, g): share[(i, g)] for i in both for g in GENO}
        ids0 = ids[:]; ids[:] = both
        obs, w, e, p = perm(sv); ids[:] = ids0
        print(f"Interaction (site member share, {len(both)} sites with both): W26 {w:+.3f}, E1 {e:+.3f}; D = {obs:+.3f}; "
              f"one-sided permutation p = {p:.3g}")

{"sites": sites, "setup": setup, "run": run, "score": score}[sys.argv[1]]()
