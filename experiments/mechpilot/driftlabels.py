#!/usr/bin/env python3
"""ZPA6 labels for the main copier species of the drift pilot and of its real worlds (docs/mechanism_drift_null.md).

usage: driftlabels.py CENSUS_CODE SMOL_REACT T2C_DIR REAL PILOT OUT [--procs 12]     writes OUT/WORLD.json.gz: {sequence: {label: share of products}}

Each species with at least 0.1% of the copiers in some window reacts with itself, 5 seeds, as in experiments/mechcensus."""
import collections, glob, gzip, json, os, signal, sys, time
from multiprocessing import Pool
CODE, REACT, T2C, REAL, PILOT, OUT = sys.argv[1:7]
PROCS = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 12
sys.path.insert(0, CODE)
argv, sys.argv = sys.argv, ["census_run.py", "-", "-", REACT]                # census_run sets census.REACT and the faster time limit
import census_run as R
sys.argv = argv                                              # the pool starts workers from these
load = lambda f: json.load(gzip.open(f, "rt"))


def job(a):
    w, seqs, ptr, compat = a
    signal.signal(signal.SIGALRM, R.alarm)
    out = {}
    for s in seqs:
        m = collections.Counter()
        for r in R.C.replay_pair((0, s, s, ptr, compat, [1, 2, 3, 4, 5]))[1]:
            m[r[6] if r[4] == "ok" else "U:" + r[4]] += r[5]
        t = sum(m.values())
        out[s] = {k: n / t for k, n in m.items() if n} if t else {"U:no product": 1.0}
    return w, out


if __name__ == "__main__":
    assert R.C.md5(REACT) == R.REACT_MD5
    os.makedirs(OUT, exist_ok=True)
    jobs, left = [], collections.Counter()
    for w in sorted({os.path.basename(f).split(".")[0] for f in glob.glob(PILOT + "/*.json.gz")}):
        S = {t[1] for t in load(f"{REAL}/{w}.json.gz")["top"]}
        S |= {t[0] for f in glob.glob(f"{PILOT}/{w}.*.json.gz") for r in load(f)["reps"] for t in r["top"]}
        fo, run = w.split("__")
        conf = dict(ln.split()[:2] for ln in open(f"{T2C}/{fo}/{run}/run.conf") if len(ln.split()) >= 2)
        S = sorted(S)
        for i in range(0, len(S), 100):
            jobs.append((w, S[i:i + 100], conf["POINTERS"], conf.get("COMPAT_DELETION", "0") == "1"))
            left[w] += 1
    print("worlds", len(left), "species", sum(len(j[1]) for j in jobs), flush=True)
    res, t0 = collections.defaultdict(dict), time.time()
    with Pool(PROCS) as p:
        for i, (w, o) in enumerate(p.imap_unordered(job, jobs), 1):
            res[w].update(o)
            left[w] -= 1
            if not left[w]:
                with gzip.open(f"{OUT}/{w}.json.gz", "wt") as f:
                    json.dump(res.pop(w), f)
            if i % 50 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} lots, {time.time() - t0:.0f} s", flush=True)
    print("done")
