#!/usr/bin/env python3
"""New mechanisms over time, from a --split run (exploratory; README.md here).

usage: newmech.py DIR T2C_DIR WORLDS.tsv OUT [--procs 3]      (writes OUT/res/WORLD.json.gz, then OUT/*.tsv and a report)

Mechanism (David, 30 Dec 2026) = code path | copy modes | symbols per pass: the path cut to no / one / two or more switches of
strand, toggles dropped, symbols per pass 1 / 2 / 3+, and what comes out (copy, fragment, longer) is an outcome, not part of it.
A pair's products are split over the mechanisms its 5 seeds gave. Per world and window (500k steps):
  detected     first window where any product comes from a pair that gives it;   abundant  first window with >= 1% of products;
  established  first of two windows in a row with >= 1%;   new = first in a window after window 0."""
import collections, glob, gzip, json, math, os, re, sys, time
from multiprocessing import Pool
ctr = collections.Counter
OUTC = {"A": "copy", "P": "copy", "frag": "fragment", "long": "longer", "-": "nothing"}


def parts(k):
    p = k.split("|")
    return p if len(p) == 6 else [k, "", "", "", "-", ""]


def merged(k):
    p = parts(k)
    return "|".join([p[0][:4], p[1], p[2]])


def outcome(k):
    return "+".join(sorted({OUTC.get(x, x) for x in parts(k)[4].split("+")}))


# setting: (name of a mechanism from the full key, window in 100k steps, windows in a row for "established", threshold)
SET = {"primary": (merged, 5, 2, .01), "window 100k": (merged, 1, 10, .01), "window 200k": (merged, 2, 5, .01),
       "threshold 0.5%": (merged, 5, 2, .005), "threshold 2%": (merged, 5, 2, .02),
       "symbols per pass dropped": (lambda k: "|".join(merged(k).split("|")[:2]), 5, 2, .01),
       "path and toggles in full": (lambda k: "|".join(parts(k)[:4]), 5, 2, .01),
       "outcome added": (lambda k: merged(k) + "|" + outcome(k), 5, 2, .01)}


def event(s, thr, R):
    """[detected, abundant, established, above 1% again after falling below, highest share before, fate]. Fate of the first
    abundant window: 1 established from it, 0 not, None the needed windows were never seen (run ended or world died)."""
    n, ab = len(s), [x >= thr for x in s]
    det = next(i for i, x in enumerate(s) if x > 0)
    at = next((i for i, x in enumerate(ab) if x), None)
    est = next((i for i in range(n - R + 1) if all(ab[i:i + R])), None)
    if at is None:
        return [det, None, None, False, max(s), None]
    fate = int(est == at) if at + R <= n else (0 if not all(ab[at:]) else None)
    return [det, at, est, any(ab[i] and not ab[i - 1] for i in range(at + 1, n)), max(s[:at], default=0), fate]


def world(arg):
    D, T2C, OUT, w = arg
    dst = f"{OUT}/res/{w}.json.gz"
    if os.path.exists(dst):
        return
    pre, (fo, run) = os.path.join(D, w), w.split("__")
    wd = os.path.join(T2C, fo, run)
    founder, = {ln.split()[1] for ln in open(os.path.join(wd, "run.conf")) if ln.startswith("AGENT")}
    with gzip.open(os.path.join(wd, "species.tsv.gz"), "rt") as f:
        fid = next(c[0] for c in (ln.rstrip("\n").split("\t") for ln in f) if c[4] == founder)
    ex = re.findall(r"EXTINCT at step (\d+)", open(os.path.join(wd, "log.txt")).read())
    menu, ids, uns, self_ = {}, {}, set(), None            # pair -> number of its keydist
    with gzip.open(pre + ".mech.tsv.gz", "rt") as f:
        next(f)
        for ln in f:
            a, b, _, _, _, _, _, kd, _ = ln.split("\t", 8)
            i = menu[a + " " + b] = ids.setdefault(kd, len(ids))
            if a == b == fid:
                self_ = i
    M = []
    for kd in ids:
        c = ctr()
        for x in kd.split(";"):
            k, n = x.rsplit("=", 1)
            c[k] += int(n) / 5
        M.append(c)
    MM = []
    for i, c in enumerate(M):
        d = ctr()
        for k, p in c.items():
            d[merged(k)] += p
        MM.append(d)
        if len(d) > 1:
            uns.add(i)
    steps, big = collections.defaultdict(ctr), ctr()
    with gzip.open(pre + ".counts.tsv.gz", "rt") as f:
        next(f)
        for ln in f:
            v, a, b, k, _ = ln.split("\t", 4)
            i = menu[a + " " + b]
            steps[int(v)][i] += int(k)
            if i in uns:
                big[(int(v) // 5, a, b, i)] += int(k)
    out = []
    for v in range(max(steps) + 1):
        s = ctr()
        for i, n in steps[v].items():
            for k, p in M[i].items():
                s[k] += n * p
        assert abs(sum(s.values()) - sum(steps[v].values())) < 1e-6 * max(1, sum(steps[v].values()))
        out.append(dict(s))
    N = ctr()
    for v, s in steps.items():
        N[v // 5] += sum(s.values())
    var = [ctr() for _ in range(max(N) + 1)]                # error of a merged share from having 5 seeds per pair
    for (v, a, b, i), n in big.items():
        for k, p in MM[i].items():
            var[v][k] += (n / N[v]) ** 2 * p * (1 - p) / 5
    with gzip.open(dst + ".tmp", "wt") as f:
        json.dump(dict(name=w, founder=fo, cond=run.split("_")[0], layout=run.split("_")[1], steps=int(ex[0]) if ex else 2000000, extinct=bool(ex),
                       products=out, se=[{k: math.sqrt(x) for k, x in c.items()} for c in var], self=sorted(M[self_]) if self_ is not None else []), f)
    os.rename(dst + ".tmp", dst)


def shares(r, f, win):
    memo, out = {}, []
    P = r["products"]
    for w in range(0, len(P), win):
        s = ctr()
        for q in P[w:w + win]:
            for k, n in q.items():
                if k not in memo:
                    memo[k] = f(k)
                s[memo[k]] += n
        N = sum(s.values())
        out.append({k: v / N for k, v in s.items()} if N else {})
    return out


def main():
    D, T2C, WT, OUT = sys.argv[1:5]
    procs = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 3
    os.makedirs(OUT + "/res", exist_ok=True)
    ws = [os.path.basename(f)[:-len(".windows.tsv")] for f in glob.glob(os.path.join(D, "*.windows.tsv"))]
    ws.sort(key=lambda w: -os.path.getsize(os.path.join(D, w + ".counts.tsv.gz")))
    t0 = time.time()
    with Pool(procs, maxtasksperchild=1) as pool:
        for i, _ in enumerate(pool.imap_unordered(world, [(D, T2C, OUT, w) for w in ws], chunksize=1), 1):
            if i % 20 == 0 or i == len(ws):
                print(f"{i}/{len(ws)} worlds, {time.time() - t0:.0f} s", flush=True)
    h, *rows = [ln.rstrip("\n").split("\t") for ln in open(WT)]
    alive = {c["founder"] + "__" + c["world"]: c["alive"] == "1" for c in (dict(zip(h, x)) for x in rows)}
    RS = [json.load(gzip.open(f"{OUT}/res/{w}.json.gz", "rt")) for w in sorted(ws)]
    selfm = collections.defaultdict(set)
    for r in RS:
        r["alive"] = alive[r["name"]]
        assert r["alive"] != r["extinct"], r["name"]
        r["ev"] = {}
        for nm, (f, win, R, thr) in SET.items():
            sh = shares(r, f, win)
            r["ev"][nm] = {k: event([s.get(k, 0) for s in sh], thr, R) for k in {k for s in sh for k in s}}
            if nm == "primary":
                r["sh"] = sh
        selfm[r["founder"], r["cond"]] |= {merged(k) for k in r["self"]}
        for k, e in r["ev"]["primary"].items():             # would the first abundant / established window move within the 95% margin?
            s, d = [q.get(k, 0) for q in r["sh"]], [1.96 * q.get(k, 0) for q in r["se"]]
            alt = [event([max(x + (y if j == w else 0) * z, 1e-12) for j, (x, y) in enumerate(zip(s, d))], .01, 2) for w in range(len(s)) for z in (-1, 1)]
            e += [int(any(x[1] != e[1] for x in alt)), int(any(x[2] != e[2] for x in alt))]
    P = print
    inw, inab, inf = collections.defaultdict(set), collections.defaultdict(set), collections.defaultdict(set)
    for r in RS:
        for k, e in r["ev"]["primary"].items():
            inw[k].add(r["name"])
            inf[k].add(r["founder"])
            if e[1] is not None:
                inab[k].add(r["name"])

    def recur(k, r):
        return "founder's self-reaction" if k in selfm[r["founder"], r["cond"]] else "across founders" if len(inf[k]) > 1 else "several worlds, one founder" if len(inw[k]) > 1 else "one world"

    def line(rs, nm):
        v = [e for r in rs for e in r["ev"][nm].values()]
        win = SET[nm][1]
        ea = sum(max(r["steps"] - 500000, 0) for r in rs) / 5e5
        new = [e for e in v if e[1]]
        c = dict(worlds=len(rs), windows_after_first=ea, mechanisms=len({k for r in rs for k in r["ev"][nm]}), abundant=sum(e[1] is not None for e in v), established=sum(e[2] is not None for e in v),
                 new_detected=sum(e[0] > 0 for e in v), new_abundant=len(new), seen_before=sum(e[0] < e[1] for e in new), new_established=sum(bool(e[2]) for e in v),
                 established_at_once=sum(e[5] == 1 for e in new), could_be_seen=sum(e[5] is not None for e in new), again=sum(e[3] for e in v),
                 worlds_new_abundant=sum(any(e[1] for e in r["ev"][nm].values()) for r in rs), worlds_new_established=sum(any(e[2] for e in r["ev"][nm].values()) for r in rs))
        c["new_abundant_per_window"] = len(new) / ea if ea else float("nan")
        c["new_established_per_window"] = c["new_established"] / ea if ea else float("nan")
        if 5 % win == 0:                                    # by 500k period, so that settings compare
            for p in (1, 2, 3):
                c[f"new_abundant_{p}"] = sum(e[1] // (5 // win) == p for e in new)
        return c
    cells = sorted({(r["founder"], r["cond"]) for r in RS})
    fmt = lambda v: f"{v:.3f}" if isinstance(v, float) else str(v)
    groups = [("all", "all", "both")] + [(*c, y) for c in cells for y in ("both", "WORLD1", "WORLD3")]
    pick = lambda g, only: [r for r in RS if (g[0] == "all" or (r["founder"], r["cond"]) == g[:2]) and g[2] in ("both", r["layout"]) and (r["alive"] or not only)]
    with open(OUT + "/groups.tsv", "w") as f:
        for only in (False, True):
            for g in groups:
                if not (rs := pick(g, only)):
                    continue
                L = line(rs, "primary")
                if f.tell() == 0:
                    f.write("founder\tcond\tlayout\tset\t" + "\t".join(L) + "\n")
                f.write("\t".join([*g, "alive at 2M" if only else "all", *map(fmt, L.values())]) + "\n")
    with open(OUT + "/events.tsv", "w") as f:
        f.write("world\talive\tmechanism\tdetected\tabundant\testablished\tagain\thighest_before\testablished_at_once\tabundant_within_margin\testablished_within_margin\trecurrence\tshares\n")
        for r in RS:
            for k, e in sorted(r["ev"]["primary"].items()):
                x = ["" if y is None else int(y) if isinstance(y, bool) else y for y in e]
                x[4] = f"{e[4]:.6f}"
                f.write("\t".join(map(str, [r["name"], int(r["alive"]), k, *x, recur(k, r), ",".join(f"{s.get(k, 0):.6f}" for s in r["sh"])])) + "\n")
    show = ["worlds", "windows_after_first", "abundant", "established", "new_abundant", "seen_before", "new_established", "established_at_once", "could_be_seen", "worlds_new_abundant", "worlds_new_established",
            "new_abundant_per_window", "new_established_per_window", "new_abundant_1", "new_abundant_2", "new_abundant_3"]
    for only in (False, True):
        P("\n" + ("alive at 2M" if only else "all worlds"), *show, sep="\t")
        for g in groups:
            if g[2] == "both" and (rs := pick(g, only)):
                L = line(rs, "primary")
                P("/".join(g[:2]), *(fmt(L[c]) for c in show), sep="\t")
    P("\nsettings (alive at 2M)", *show[2:], "mechanisms", sep="\t")
    with open(OUT + "/sensitivity.tsv", "w") as f:
        for only in (False, True):
            for nm in SET:
                L = line(pick(groups[0], only), nm)
                if only:
                    P(nm, *(fmt(L.get(c, "-")) for c in show[2:]), L["mechanisms"], sep="\t")
                f.write("\t".join([nm, "alive at 2M" if only else "all", *(f"{k}={fmt(v)}" for k, v in L.items())]) + "\n")
    E = [(k, e, r) for r in RS for k, e in r["ev"]["primary"].items()]
    for nm, i in (("new detected", 0), ("new abundant", 1), ("new established", 2)):
        c = ctr(recur(k, r) for k, e, r in E if e[i])
        P(nm, sum(c.values()), dict(c), "different mechanisms", len({k for k, e, r in E if e[i]}))
    P("within the seeds' margin: new abundant", sum(e[6] for _, e, _ in E if e[1]), "new established", sum(e[7] for _, e, _ in E if e[2]), "never abundant but might be", sum(e[6] for _, e, _ in E if e[1] is None))
    P("mechanisms", len(inw), "ever abundant", len(inab), "in 3+ worlds of one group", len({k for k in inab if max(ctr(n.split("_WORLD")[0] for n in inab[k]).values()) >= 3}))
    P("\nmechanism\tabundant in\testablished in\tnew abundant in\tnew established in\tdetected in\tfounders")
    for k in sorted(inab, key=lambda k: -len(inab[k])):
        v = [e for q, e, _ in E if q == k]
        P(k, len(inab[k]), sum(e[2] is not None for e in v), sum(bool(e[1]) for e in v), sum(bool(e[2]) for e in v), len(inw[k]), len(inf[k]), sep="\t")
    P("done")


if __name__ == "__main__":
    main()
