#!/usr/bin/env python3
"""D1 mechanism rerun (docs/b2_vesicles.md section 7, H1's prediction): parasite spread against
the time since the last mixing event, VES against MIG1 (V_MIGRATE 1300, m = 1).

    mech.py MECH_DIR [OUT.png]      (MECH_DIR/{ves,mig1}/w0..w29, made by mech_v5.sh)

Species are classed per 5k window by classify.py's rules from the copy log (R made an exact
copy of itself or its partner in the window; P was copied exactly but made none; N neither) and
applied to vesmembers.tsv.gz every 100 steps (a snapshot at t uses the window holding t). Per
snapshot: vfrac, the fraction of occupied vesicles holding any P molecule, and share, the P
share of molecules. Phase = t mod 1300 (0: the snapshot right after a mixing event, which runs
at the end of the step; VES has no events and the same phase). Living worlds only, t >= 1300.

Prints: (1) per phase, the mean over (world, cycle) and the range of per-world means; (2) the
change over each 100-step interval by the phase it ends at (phase 0: across a mixing event),
leaving out intervals that cross a 5k classification window (a species' class can change
there, which moves every curve at multiples of 5000); (3) the time course every 1300 steps.
OUT.png: the time course, and the change per 100 steps against the steps since the last event.
"""
import gzip, os, sys
from collections import defaultdict

ARMS = [("ves", "VES"), ("mig1", "MIG1")]
EVERY, WIN = 1300, 5000

def classes(w):
    cop, cpd = defaultdict(set), defaultdict(set)
    with gzip.open(os.path.join(w, "copies.tsv.gz"), "rt") as f:
        for l in f:
            p = l.split("\t")
            if len(p) < 5 or not p[0].isdigit():
                continue
            t, a, pa, c = int(p[0]), int(p[1]), int(p[2]), int(p[3])
            if c == pa or c == a:
                j = (t - 1) // WIN
                cop[j].add(a); cpd[j].add(c)
    return cop, cpd

def world(w):
    """t -> (vfrac, share, occupied vesicles)"""
    cop, cpd = classes(w)
    snaps = defaultdict(list)
    p = os.path.join(w, "vesmembers.tsv.gz")
    if os.path.exists(p):
        with gzip.open(p, "rt") as f:
            for l in f:
                q = l.rstrip("\n").split("\t")
                snaps[int(q[0])].append([int(x) for x in q[4].split(",")])
    out = {}
    for t, ves in snaps.items():
        if t < EVERY or not ves:
            continue
        j = (t - 1) // WIN
        R, C = cop.get(j, set()), cpd.get(j, set())
        isP = lambda s: s not in R and s in C
        n = sum(len(v) for v in ves)
        out[t] = (sum(1 for v in ves if any(isP(s) for s in v)) / len(ves),
                  sum(1 for v in ves for s in v if isP(s)) / n, len(ves))
    return out

def mean(x):
    return sum(x) / len(x) if x else float("nan")

def main():
    d = sys.argv[1]
    png = sys.argv[2] if len(sys.argv) > 2 else None
    data = {}
    for a, name in ARMS:
        ws = sorted((x for x in os.listdir(os.path.join(d, a)) if x.startswith("w")), key=lambda x: int(x[1:]))
        data[name] = [world(os.path.join(d, a, x)) for x in ws]
    phases = list(range(0, EVERY, 100))
    print("D1 mechanism rerun: 30 worlds per arm, V_DECAY 0.0002, 20 x 20, to 30k, vesmembers every 100 steps")
    print("vfrac: occupied vesicles holding any parasite (P) molecule; share: P share of molecules")
    for name, ws in data.items():
        alive = sum(1 for w in ws if 30000 in w)
        print(f"  {name}: {alive}/30 alive at 30k")
    print("\n(1) against steps since the last mixing event (t mod 1300), t >= 1300; mean over (world, cycle) [range of per-world means]")
    print("  phase | " + " | ".join(f"{n:^37s}" for n in data))
    print("        | " + " | ".join(f"{'vfrac':^18s} {'share':^18s}" for n in data))
    fold = {}
    for name, ws in data.items():
        fold[name] = {}
        for ph in phases:
            pw = [[v for t, v in w.items() if t % EVERY == ph] for w in ws]
            pw = [x for x in pw if x]
            allv = [x for xs in pw for x in xs]
            fold[name][ph] = (mean([x[0] for x in allv]), mean([x[1] for x in allv]))
            fold[name][(ph, "w")] = ([mean([x[0] for x in xs]) for xs in pw], [mean([x[1] for x in xs]) for xs in pw])
    for ph in phases:
        row = f"  {ph:5d} | "
        cells = []
        for name in data:
            vf, sh = fold[name][ph]
            wv, wsh = fold[name][(ph, "w")]
            cells.append(f"{vf:.3f} [{min(wv):.2f},{max(wv):.2f}] {sh:.3f} [{min(wsh):.2f},{max(wsh):.2f}]")
        print(row + " | ".join(cells))
    print("\n(2) change over 100 steps, by the phase the interval ends at (0: across the mixing event);")
    print("    mean over (world, interval) pairs with both snapshots, intervals crossing a 5k window left out")
    print("  phase | " + " | ".join(f"{n:^33s}" for n in data))
    steps = {}
    for name, ws in data.items():
        st = defaultdict(lambda: ([], []))
        for w in ws:
            for t, v in w.items():
                u = w.get(t + 100)
                if u is None or (t - 1) // WIN != (t + 99) // WIN:
                    continue
                e = st[(t + 100) % EVERY]
                e[0].append(u[0] - v[0]); e[1].append(u[1] - v[1])
        steps[name] = st
    for ph in phases:
        cells = []
        for name in data:
            a, b = steps[name][ph]
            cells.append(f"dvfrac {mean(a):+.4f} dshare {mean(b):+.4f} n{len(a):<4d}")
        print(f"  {ph:5d} | " + " | ".join(cells))
    for name in data:
        oth = [x for ph in phases if ph for x in steps[name][ph][0]]
        a = steps[name][0][0]
        print(f"  {name}: across an event dvfrac {mean(a):+.4f} (n {len(a)}); other intervals {mean(oth):+.4f} (n {len(oth)})")
    print("\n(3) time course, every 1300 steps (just after each event): mean vfrac / share / occupied vesicles (n living worlds)")
    print("  t      | " + " | ".join(f"{n:^24s}" for n in data))
    for t in range(EVERY, 30001, EVERY):
        cells = []
        for name, ws in data.items():
            xs = [w[t] for w in ws if t in w]
            cells.append(f"{'-':^24s}" if not xs else f"{mean([x[0] for x in xs]):.2f} {mean([x[1] for x in xs]):.3f} {mean([x[2] for x in xs]):5.0f} n{len(xs):<3d}")
        print(f"  {t:6d} | " + " | ".join(cells))
    if png:
        plot(data, steps, phases, png)

def plot(data, steps, phases, png):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"VES": "#2a78d6", "MIG1": "#eb6834"}
    ink, muted, surf = "#0b0b0b", "#898781", "#fcfcfb"
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.5), facecolor=surf)
    for a in ax.flat:
        a.set_facecolor(surf)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            a.spines[s].set_color(muted)
        a.tick_params(colors=muted, labelcolor=ink, labelsize=9)
        a.grid(True, color="#e6e5e1", linewidth=0.6)
        a.set_axisbelow(True)
    for k, (lab, ylab) in enumerate([("vfrac", "vesicles holding a parasite"), ("share", "parasite share of molecules")]):
        a = ax[0][k]
        for t in range(EVERY, 30001, EVERY):
            a.axvline(t, color="#d8d6d0", linewidth=0.6, zorder=0)
        for name, ws in data.items():
            ts = sorted({t for w in ws for t in w})
            ys = [mean([w[t][k] for w in ws if t in w]) for t in ts]
            a.plot(ts, ys, color=col[name], linewidth=2)
            a.annotate(name, (ts[-1], ys[-1]), xytext=(4, 0), textcoords="offset points", color=ink, fontsize=9, va="center")
        a.set_title(f"{ylab}, mean over living worlds", color=ink, fontsize=10, loc="left")
        a.set_xlabel("step (grey lines: MIG1 mixing events; steps at 5k multiples: classification windows)", color=ink, fontsize=9)
        a.set_ylim(0, 1)
        b = ax[1][k]
        b.axhline(0, color=muted, linewidth=0.8)
        for name in data:
            ys = [mean(steps[name][ph][k]) for ph in phases]
            b.plot(phases, ys, color=col[name], linewidth=2, marker="o", markersize=5)
            b.annotate(name, (phases[-1], ys[-1]), xytext=(6, 0), textcoords="offset points", color=ink, fontsize=9, va="center")
        b.set_title(f"{ylab}: change per 100 steps", color=ink, fontsize=10, loc="left")
        b.set_xlabel("steps since the last mixing event (0 = the interval across the event)", color=ink, fontsize=9)
        b.set_xlim(-50, 1300)
    fig.suptitle("D1 mechanism rerun: VES vs MIG1 (V_MIGRATE 1300, m = 1), 30 worlds each to 30k",
                 color=ink, fontsize=11, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(png, dpi=130, facecolor=surf)
    print(f"\nplot: {png}")

main()
