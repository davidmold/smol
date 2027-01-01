#!/usr/bin/env python3
"""ZPA Step 17 (Susan Stepney, 1 Jan 2027; exploratory): the data points for the reaction metrics.

Single reactions: for every ZPA 14 joint key (data/zpa14_joint.pkl), up to 2 of its (strand 1, strand 2) pairs
(data/zpa15_reps.pkl, the pairs with the most in vivo products), re-run in vitro with the initiation that makes the
product and traced. Every key is represented, so every class at every M3 level is.
4-tuples: for pairs with A ≠ B from that sample, the four reactions A ⋗ B, B ⋗ A, A ⋗ A, B ⋗ B, each re-run in
vitro (smol-react; X ⋗ Y = X executing on Y, initiated by X if that happens, else by Y; "none" if X never executes
on Y).

Each reaction is stored with the representations the metrics use (zpa17_metrics.py):
  path       the full signature (schemas of subunits with copy paths); at most its first 60 schemas and the last
  plan       the ZymePlan action stage as atomic actions, places abstracted to strand, copy generation and edge
  ops        the executed opcode sequence (smol-react --steptrace), capped at 3000
  text       the strands before and after, and the products: "A|B>A′|B′|P1|P2..."
  feat       structural features (M3 fate of A and B, scan extent, product kinds, counts)
  labels     the M3 class at L1-L6, property and full signature (single reactions: the joint key's class)
Writes data/zpa17_data.pkl.  Usage: zpa17_data.py  (ends with "done")"""
import json, os, pickle, re, signal, sys, time
T0 = time.time()
from collections import Counter
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa1_explore as E  # noqa: E402
import zpa9_plans as P  # noqa: E402
import zpa14_m3 as M  # noqa: E402
import zpa14_pool as ZP  # noqa: E402
from zpa15_classes import LEVELS, label  # noqa: E402

OPS_CAP = 3000
RUN0 = E.run                                  # the real smol-react run (job_pair patches E.run briefly)


class Slow(Exception):
    pass


def _alarm(*a):
    raise Slow()


PATH_CAP = 60


def cap_path(path):
    """At most the first PATH_CAP schemas and the last one: looping reactions have up to 2,104 schemas, and their
    full signatures (every schema lists every product so far) would not fit in memory for the 4-tuples."""
    return path if len(path) <= PATH_CAP + 1 else path[:PATH_CAP] + [path[-1]]


def place_tok(p):
    """'A_2^{1,1}.end' -> 'A2.end' (strand, copy generation, edge)."""
    m = re.match(r"([AB])(?:_\d+)?(?:\^(\{[\d,]+\}|\d+))?\.(start|end)", p)
    if not m:
        return p
    g = 0 if not m[2] else len(m[2].strip("{}").split(","))
    return f"{m[1]}{g}.{m[3]}"


def plan_tokens(text):
    stages = text.split("⊑")
    act = stages[2] if len(stages) > 2 else ""
    toks = []
    for ln in act.split("\n"):
        ln = ln.strip()
        if not ln or ln.startswith("{"):
            continue
        for a in ln.split(";"):
            a = a.strip()
            m = re.match(r"([RWF]) -> (\S+)", a)
            if m:
                toks.append(f"{m[1]}->{place_tok(m[2])}")
            elif a.startswith("copy to"):
                toks.append("copy->" + place_tok(a[8:].strip()))
            elif a == "copy":
                toks.append("copy")
            elif a:
                toks.append(a)
    return toks


def represent(A, B, ini):
    tr = P.trace(A, B, ini)
    b = tr["b"]
    path = json.loads(json.dumps(tr["path"]))
    prop = json.dumps([path[0], path[-1]])
    s = ZP.struct(prop)
    plan = P.plan_text(tr, "r")
    fin = b["final"]
    prods = [x for x in b["prods"] if x]
    text = f"{A}|{B}>{fin.get(1, '')}|{fin.get(0, '')}|" + "|".join(prods)
    nwr = sum(a["kind"] == "wr" for a in tr["acts"])
    ncut = sum(a["kind"] == "cut" for a in tr["acts"])
    feat = dict(out=s["out"], fA=s["fA"], fB=s["fB"], scan=M.scan_of(prop), kinds=[list(k) for k in s["kinds"]],
                nprod=s["nprod"], gen=s["gen"], nsch=len(path), nA=len(path[0][0]), nB=len(path[0][1]),
                nwr=nwr, ncut=ncut, steps=len(b["rows"]))
    return dict(A=A, B=B, ini=ini, path=cap_path(path), prop=prop, plan=plan_tokens(plan), ops="".join(r[1] for r in b["rows"])[:OPS_CAP],
                nops=len(b["rows"]), text=text, feat=feat)


def own_labels(rep):
    """M3 labels of one reaction (not joined)."""
    out = {}
    for lv, _ in LEVELS:
        if lv == "L1":
            out[lv] = "binds"
        elif lv == "P":
            out[lv] = rep["prop"]
        elif lv == "F":
            out[lv] = json.dumps(rep["path"])
        else:
            out[lv] = M.M3(rep["prop"], int(lv[1]))
    return out


def limit_memory():
    import resource
    resource.setrlimit(resource.RLIMIT_AS, (3 << 30, 3 << 30))    # 3 GB per worker: a blow-up raises MemoryError


def job_single(a):
    i, A, B, ini = a
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(20)
    try:
        r = represent(A, B, ini)
        signal.alarm(0)
        return i, r
    except Exception as e:  # noqa: BLE001
        signal.alarm(0)
        return i, f"{type(e).__name__}"


def job_pair(a):
    X, Y = a
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(20)
    try:
        out = RUN0(X, Y, 1)
        signal.alarm(0)
    except Exception as e:  # noqa: BLE001
        signal.alarm(0)
        return a, f"{type(e).__name__}"
    if not out:
        return a, None
    ini = "A" if "A" in out else sorted(out)[0]
    signal.alarm(20)
    P.E.run = lambda *a, **k: out            # the trace re-uses this run instead of running smol-react again
    try:
        r = represent(X, Y, ini)
        r["labels"] = own_labels(r)
        signal.alarm(0)
        return a, r
    except Exception as e:  # noqa: BLE001
        signal.alarm(0)
        return a, f"{type(e).__name__}"
    finally:
        P.E.run = RUN0


if __name__ == "__main__":
    C = pickle.load(open(os.path.join(HERE, "data", "zpa14_joint.pkl"), "rb"))
    keys = C["keys"]
    share = C["M"].sum(axis=(0, 1))
    share = share / share.sum()
    del C
    R = pickle.load(open(os.path.join(HERE, "data", "zpa15_reps.pkl"), "rb"))
    jobs = []
    for i in sorted(R):
        for c, A, B, inis, run in R[i][:2]:
            jobs.append((i, A, B, inis[0]))
    print(f"{len(jobs)} single reactions to trace", flush=True)
    singles, fails = [], []
    cache = os.path.join(HERE, "data", "zpa17_singles.pkl")
    if os.path.exists(cache):
        singles, fails = pickle.load(open(cache, "rb"))
        for r in singles:
            r["path"] = cap_path(r["path"])
        jobs = []
    with Pool(10) as pool:
        for n, (i, r) in enumerate(pool.imap(job_single, jobs, chunksize=4)):
            if isinstance(r, str):
                fails.append((i, r))
                continue
            k = keys[i]
            r.update(key=i, share=float(share[i]), imark=k[2], labels={lv: label(lv, k) for lv, _ in LEVELS})
            singles.append(r)
            if n % 200 == 0:
                print(f"  single {n}/{len(jobs)} ({time.time() - T0:.0f} s)", flush=True)
    pickle.dump((singles, fails), open(cache, "wb"))
    print(f"{len(singles)} singles, {len(fails)} failed", flush=True)
    pairs = sorted({(r["A"], r["B"]) for r in singles if r["A"] != r["B"]})
    need = sorted({p for A, B in pairs for p in ((A, B), (B, A), (A, A), (B, B))})
    print(f"{len(pairs)} pairs with A ≠ B; {len(need)} reactions to run for the 4-tuples", flush=True)
    comp = {}
    pool = Pool(10, initializer=limit_memory)
    futs = [(a, pool.apply_async(job_pair, (a,))) for a in need]
    deadline = time.time() + 900            # a worker that dies (or hangs) loses its task: count it as failed
    for n, (a, f) in enumerate(futs):
        try:
            comp[a] = f.get(timeout=max(1, deadline - time.time()))[1]
        except Exception as e:  # noqa: BLE001
            comp[a] = f"lost ({type(e).__name__})"
        if n % 500 == 0:
            print(f"  tuple reaction {n}/{len(need)} ({time.time() - T0:.0f} s)", flush=True)
    pool.terminate()
    lost = [a for a, r in comp.items() if isinstance(r, str)]
    print(f"  failed or lost: {len(lost)}: {Counter(comp[a] for a in lost)}", flush=True)
    bad = {a for a, r in comp.items() if isinstance(r, str)}
    tuples = []
    for A, B in pairs:
        el = [(A, B), (B, A), (A, A), (B, B)]
        if any(e in bad for e in el):
            continue
        tuples.append(dict(A=A, B=B, elems=[comp[e] for e in el]))
    print(f"{len(tuples)} tuples ({len(bad)} reactions failed); "
          f"elements that happen: {[sum(t['elems'][j] is not None for t in tuples) for j in range(4)]}", flush=True)
    pickle.dump(dict(singles=singles, single_fails=fails, tuples=tuples), open(os.path.join(HERE, "data", "zpa17_data.pkl"), "wb"))
    print("done")
