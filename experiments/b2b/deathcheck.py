#!/usr/bin/env python3
"""Option-4 check (B2B_PLAN.md, after the pilots): do observed vesicle deaths match the death rates
computed from the checkpoints' weights?

    deathcheck.py PILOT_DIR [WINDOW]        (pilot.py's output; WINDOW default 1000 steps)

For every pilot run (every target, arm and seed), each tracked vesicle's death probability per step
is computed at the start from its checkpoint: w_v = mean molecule weight (an override w=, else the
mean table weight of the strand, table from decay_weights.tsv); p_v = min(1, V_DECAY w_v / w_seed)
when coupled, and with the mean w of the other occupied vesicles when decoupled (its expectation over
the donor draw). Over the window the vesicle in slot v is exposed from the start until its death
(divlog D) or its replacement by another's daughter (divlog B with u = v, over 1), whichever is
first: expected deaths = sum p_v x exposure, observed = deaths of those slots while exposed. (w_v
drifts as the contents change; over 1,000 steps, about 4 division cycles, the start value is the
approximation.) Reported per mode and arm group, by decile of p_v (coupled), and the toughness
contrast: neutral vs keep fillers, observed against computed. The decile test uses the shams only
(the arms of a target reuse its seeds, so their death rolls are nearly the same rolls).
"""
import gzip, json, math, os, struct, sys
from collections import defaultdict

def conf(path):
    c = {}
    agents = []
    for l in open(path):
        p = l.split()
        if len(p) >= 2 and not l.startswith(("%", "#")):
            c[p[0]] = p[1]
            if p[0] == "AGENT":
                agents.append(p[1])
    c["_agent"] = agents[0] if agents else ""
    return c

def table(path):
    w = [1.0] * 256
    seed = None
    for l in open(path):
        p = l.rstrip("\n").split("\t")
        if p[0] == "# w_seed":
            seed = float(p[1])
        elif len(p) == 2 and p[0] != "symbol":
            w[ord(p[0])] = float(p[1])
    return w, seed

def vweights(ckpt, tab, vgx, cap):
    """vesicle -> w_v at the checkpoint"""
    sums, n = defaultdict(float), defaultdict(int)
    with gzip.open(ckpt, "rt") as f:
        for l in f:
            if l.startswith("MOLS "):
                nm = int(l.split()[1])  # MOLS n: read exactly n molecule lines
                break
        for _, l in zip(range(nm), f):
            q = l.split()
            if len(q) < 6:
                break
            x, y = int(q[1]), int(q[2])
            ov = next((t[2:] for t in q if t.startswith("w=")), None)
            if ov:
                w = struct.unpack("<f", struct.pack("<I", int(ov, 16)))[0]
            else:
                s = q[4].split(".")[0]
                w = sum(tab[ord(ch)] for ch in s) / len(s) if s else 1.0
            v = y * vgx + x // cap
            sums[v] += w; n[v] += 1
    return {v: sums[v] / n[v] for v in sums}

def events(dl, start, W, tracked):
    """slot -> (exposure steps, died 0/1) over (start, start + W]"""
    end = {v: (W, 0) for v in tracked}
    done = set()
    if os.path.exists(dl):
        with gzip.open(dl, "rt") as f:
            for l in f:
                p = l.split()
                t = int(p[0])
                if t > start + W:
                    break
                if p[1] == "D":
                    v = int(p[2])
                    if v in end and v not in done:
                        end[v] = (t - start, 1); done.add(v)
                else:
                    u, over = int(p[4]), int(p[5])
                    if u in end and u not in done and over == 1:
                        end[u] = (t - start, 0); done.add(u)
    return end

def main():
    P_DIR = sys.argv[1]
    W = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
    P = json.load(open(os.path.join(P_DIR, "plan.json")))
    S = P["seeds"]
    agg = defaultdict(lambda: [0.0, 0])        # (mode, group) -> [expected, observed]
    dec = defaultdict(list)                     # mode -> [(p, exposure, died)]
    tough = defaultdict(lambda: [0.0, 0, 0.0, 0])  # (mode, d) -> exp_n, obs_n, exp_k, obs_k
    for t in P["targets"]:
        world = t["world"]
        c = conf(os.path.join(world, "run.conf"))
        tab, w_seed = table(os.path.join(world, "decay_weights.tsv"))
        vd = float(c.get("V_DECAY", 0.0005)); dc = c.get("V_DECAY_CHEM_DECOUPLE", "0") not in ("0", "0.0")
        mode = "dec" if dc else "cpl"
        base = os.path.join(P_DIR, t["name"], f"c{t['step']}")
        arms = ["sham"] + sorted(x for x in os.listdir(base) if x != "sham")
        for arm in arms:
            ck = os.path.join(world, f"checkpoint_{t['step']}.txt.gz") if arm == "sham" else os.path.join(base, arm, "base", f"checkpoint_{t['step']}.txt.gz")
            wv = vweights(ck, tab, t["vgx"], t["cap"])
            tot, nocc = sum(wv.values()), len(wv)
            group = arm if arm in ("sham", "nullk", "nulln") else arm.rstrip("0123456789")
            for sd in range(1, S + 1):
                ev = events(os.path.join(base, arm, f"r{sd}", "divlog.tsv.gz"), t["step"], W, t["tracked"])
                for v in t["tracked"]:
                    if v not in wv:
                        continue
                    wd = (tot - wv[v]) / (nocc - 1) if dc and nocc > 1 else wv[v]
                    p = min(1.0, vd * wd / w_seed)
                    ex, died = ev[v]
                    agg[(mode, group)][0] += p * ex; agg[(mode, group)][1] += died
                    if arm == "sham":
                        # the decile test on the shams only: arms share their seeds' death rolls,
                        # so pooling arms would count each independent roll about 12 times
                        dec[mode].append((p, ex, died))
                    if arm[:2] in ("tk", "tn"):
                        d = arm[2:]
                        k = 0 if arm[:2] == "tn" else 2
                        tough[(mode, d)][k] += p * ex; tough[(mode, d)][k + 1] += died
    print(f"observed vs computed vesicle deaths in tracked vesicles, first {W} steps after the checkpoint")
    for (mode, g), (e, o) in sorted(agg.items()):
        z = (o - e) / math.sqrt(e) if e > 0 else 0
        print(f"  {mode} {g:6s}: observed {o:6d}, computed {e:9.1f}, ratio {o / e if e else 0:.3f}, z {z:+.2f}")
    from scipy import stats
    for mode, rows in sorted(dec.items()):
        rows.sort()
        n = len(rows); obs, exp = [], []
        for b in range(10):
            part = rows[b * n // 10:(b + 1) * n // 10]
            obs.append(sum(r[2] for r in part)); exp.append(sum(r[0] * r[1] for r in part))
        x = sum((o - e) ** 2 / e for o, e in zip(obs, exp) if e > 0)
        p = stats.chi2.sf(x, 10)
        lo, hi = rows[0][0], rows[-1][0]
        print(f"  {mode} by decile of computed p [{lo:.2e} .. {hi:.2e}]: chi-square {x:.1f} df 10 p {p:.3f}")
        print("     observed / computed: " + " ".join(f"{o}/{e:.0f}" for o, e in zip(obs, exp)))
    print("  toughness contrast (neutral vs keep fillers on non-copiers): deaths observed and computed")
    for (mode, d), (en, on, ek, ok) in sorted(tough.items()):
        print(f"  {mode} {d}%: neutral {on} (computed {en:.1f}), keep {ok} (computed {ek:.1f}); ratio neutral/keep observed {on / ok if ok else 0:.3f}, computed {en / ek if ek else 0:.3f}")

main()
