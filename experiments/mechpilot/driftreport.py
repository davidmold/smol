#!/usr/bin/env python3
"""Drift pilot: real counts of new mechanisms against drift (docs/mechanism_drift_null.md). usage: driftreport.py REAL PILOT [LABELS]"""
import collections, glob, gzip, itertools, json, os, random, statistics as st, sys
import numpy as np
from selfmech_check import ev_at
load = lambda f: json.load(gzip.open(f, "rt"))
FLIP = {}


def flips(d):
    """Two-sided exact sign-flip p of the mean of d."""
    n = len(d)
    if n not in FLIP:
        FLIP[n] = np.array(list(itertools.product((1, -1), repeat=n)))
    s = FLIP[n] @ np.array(d)
    return float((np.abs(s) >= abs(sum(d)) - 1e-9).mean())


def count(sh, th, est):
    return sum(e[1] is not None and e[1] > 0 and (not est or bool(e[2])) for e in ev_at(sh, th).values())


def labelled(top, lab, nw):
    """Label shares per window from [(sequence, share per window)]; and the part of copiers covered."""
    sh = [collections.Counter() for _ in range(nw)]
    for s, v in top:
        for l, p in lab[s].items():
            for w in range(nw):
                sh[w][l] += v[w] * p
    return [{l: x for l, x in c.items() if x} for c in sh], [sum(v[w] for _, v in top) for w in range(nw)]


SET = (.01, 0, "newly abundant, 1%"), (.03, 0, "newly abundant, 3%"), (.01, 1, "of those at 1%, established")
LATE = (.1, 0, "new at 10%"), (.25, 0, "new at 25%"), (.5, 0, "new at 50%")       # chosen after seeing the results above


def compare(D, what, sets=SET):
    """D: world -> (real shares, {kind: [replicate shares]})."""
    for th, est, nm in sets:
        print(f"\n== {what}, {nm}\nworld | real | viable mean sd range, one-sided p | pure mean")
        dif, C = {"viable": [], "pure": []}, []
        for w, (r, K) in D.items():
            x, c = count(r, th, est), {k: [count(s, th, est) for s in v] for k, v in K.items()}
            for k in c:
                dif[k].append(x - st.mean(c[k]))
            v = c["viable"]
            C.append(v)
            print(w, x, f"{st.mean(v):.2f} {st.stdev(v):.2f} {min(v)}-{max(v)}, p {(1 + sum(y >= x for y in v)) / (1 + len(v)):.3f}", f"{st.mean(c['pure']):.2f}" if c.get("pure") else "-", sep=" | ")
        tot = sum(count(r, th, est) for r, _ in D.values())
        for k, d in dif.items():
            if d:
                print(f"all: real {tot}, {k} {tot - sum(d):.1f}, real - {k} per world {st.mean(d):+.2f}, worlds above {sum(y > 0 for y in d)} below {sum(y < 0 for y in d)}, sign flips p {flips(d):.4f}")
        rng, hit, N = random.Random(1), 0, 2000             # one replicate per world stands in for the real one
        for _ in range(N):
            d = []
            for v in C:
                i = rng.randrange(len(v))
                d.append(v[i] - (sum(v) - v[i]) / (len(v) - 1))
            hit += flips(d) <= .05
        print(f"false positives: {hit / N:.1%} of {N} sets of drift replicates significant at 5%")
        s = (sum(st.variance(v) for v in C) / len(C)) ** .5
        print(f"drift sd within a world {s:.2f}; error of a world's drift mean with 5/10/20 replicates {s / 5 ** .5:.2f}/{s / 10 ** .5:.2f}/{s / 20 ** .5:.2f}; sd of real - viable over worlds {st.stdev(dif['viable']):.2f}")


def main():
    REAL, PILOT = sys.argv[1:3]
    LAB = sys.argv[3] if len(sys.argv) > 3 else None
    M, L, H, cov = {}, {}, [], collections.defaultdict(list)
    ex = collections.defaultdict(lambda: [0, 0.0])
    for w in sorted({os.path.basename(f).split(".")[0] for f in glob.glob(PILOT + "/*.json.gz")}):
        r = load(f"{REAL}/{w}.json.gz")
        P = collections.defaultdict(list)
        for f in sorted(glob.glob(f"{PILOT}/{w}.*.json.gz")):
            for q in load(f)["reps"]:
                P[q["kind"]].append(q)
        if len(P["viable"]) < 2:
            continue
        s0 = r["shares"][0]
        M[w] = (r["shares"], {k: [[s0] + q["shares"] for q in v] for k, v in P.items()})
        hs = lambda sh: max(sum(x for k, x in s.items() if k.startswith("Iapa|pa+aa")) for s in sh[1:])
        if w.startswith("orig"):
            H.append((w, sum(x for k, x in s0.items() if k.startswith("Iapa|pa+aa")), hs(r["shares"]), sorted((round(hs(s), 4) for s in M[w][1]["viable"]), reverse=True)[:5]))
        new = lambda sh: {k for k, e in ev_at(sh, .01).items() if e[1]}
        for k in new(r["shares"]):
            ex[k][0] += 1
        for s in M[w][1]["viable"]:
            for k in new(s):
                ex[k][1] += 1 / len(P["viable"])
        cov["copiers' part, real"].append(st.mean(r["copier_part"][1:]))
        cov["copiers' part, viable"].append(st.mean(q["copier_part"] for q in P["viable"]))
        cov["copiers' part, pure"] += [st.mean(q["copier_part"] for q in P["pure"])] if P["pure"] else []
        if LAB:
            lab = load(f"{LAB}/{w}.json.gz")
            a, ca = labelled([(t[1], t[2]) for t in r["top"]], lab, 4)
            K = {}
            for k, v in P.items():
                if not v:
                    continue
                K[k] = []
                for q in v:
                    b, cb = labelled(q["top"], lab, 3)
                    K[k].append([a[0]] + b)
                    cov[f"labelled part of copiers, {k}"].append(st.mean(cb))
            cov["labelled part of copiers, real"].append(st.mean(ca[1:]))
            L[w] = (a, K)
    print("worlds", len(M), {k: (round(st.mean(v), 3), "lowest", round(min(v), 3)) for k, v in cov.items() if v})
    compare(M, "mechanisms")
    print("\n== how the mix of mechanisms moves (chosen after the results): world | change of shares from 0-500k to 1.5-2M, real, viable mean and range | diversity in 1.5-2M, real, viable mean")
    tv = lambda x, y: sum(abs(x.get(k, 0) - y.get(k, 0)) for k in set(x) | set(y)) / 2
    dv = lambda s: 1 - sum(x * x for x in s.values())
    DV = []
    for w, (r, K) in M.items():
        t = [tv(s[0], s[3]) for s in K["viable"]]
        d = [dv(s[3]) for s in K["viable"]]
        DV.append(dv(r[3]) - st.mean(d))
        print(w, f"{tv(r[0], r[3]):.2f}, {st.mean(t):.2f} {min(t):.2f}-{max(t):.2f}{' outside' if not min(t) <= tv(r[0], r[3]) <= max(t) else ''}", f"{dv(r[3]):.2f}, {st.mean(d):.2f}", sep=" | ")
    print(f"diversity, real - viable {st.mean(DV):+.2f}, sign flips p {flips(DV):.4f}")
    print("\n== handshake (Iapa|pa+aa) in orig I2R2W2F2: world | share 0-500k | highest later, real | five highest of the viable replicates")
    for h in H:
        print(*h, sep=" | ")
    print("\n== new mechanisms at 1%: worlds with it, real | expected from viable drift")
    for k, (n, e) in sorted(ex.items(), key=lambda x: x[1][1] - x[1][0]):
        if n or e >= .5:
            print(k, n, round(e, 2), sep=" | ")
    compare(M, "mechanisms, chosen after the results", LATE)
    if LAB:
        compare(L, "ZPA6 labels")
        compare(L, "ZPA6 labels, chosen after the results", LATE)
        norm = lambda sh: [{l: x / sum(s.values()) for l, x in s.items()} for s in sh]
        compare({w: (norm(a), {k: [norm(b) for b in v] for k, v in K.items()}) for w, (a, K) in L.items()}, "ZPA6 labels, shares among labelled copiers")


if __name__ == "__main__":
    main()
