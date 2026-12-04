#!/usr/bin/env python3
"""val_summary.py BASEARM PHASEDARM -> the PHASED validation (experiments/phased/PLAN.md).

BASEARM: the Part B Stage 1 base arm (~/smol/runs/partb/b1/base); PHASEDARM: the PHASED 1 runs
(~/smol/runs/phased/val). Both hold s<seed>/ run directories with the same 30 seeds.

Per run: alive at 2M; median molecule length at 0.5M, 1M, 2M and molecules at 1M, 2M (from the
checkpoints, as medlen.py); parasitic and mutual shares at 1M, 2M (tools/assay.py); whether a
self-scanning top replicator appears by 2M (scanpath.py's rule: a species with >= 20 molecules
in a popdy sample that copies itself exactly and makes >= 1.5 copy operations per product symbol;
samples every 10k steps here); QNN over 0.1-2M (b1_qnn.py, every 1000 steps). Then Fisher exact
or Mann-Whitney U (two-sided) per measure, Holm across all 12, and the verdict.
Run with ~/smenv/bin/python (scipy). Per-run results are cached in PHASEDARM/val_cache.json.
"""
import sys, os, gzip, json, glob, statistics, subprocess, re, types, collections
from scipy import stats

H = os.path.expanduser("~")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REACT = f"{H}/smol-src/target/release/smol-react"
sys.path.insert(0, f"{REPO}/experiments/part_b")
import b1_qnn  # noqa: E402

C = types.SimpleNamespace()
_src = open(f"{REPO}/experiments/parasites/compete.py").read()
_src = _src.split('if mode == "setup":')[0].replace("mode, OUT = sys.argv[1], sys.argv[2]", "")
exec(_src, C.__dict__)
C.REACT = REACT

END = 2_000_000
LEN_STEPS = (500_000, 1_000_000, 2_000_000)
POP_STEPS = (1_000_000, 2_000_000)
SCAN_EVERY, MINN = 10_000, 20


def extinct_at(run):
    for l in open(f"{run}/out.txt"):
        if l.startswith("EXTINCT at step"):
            return int(l.split()[-1])
    return None


def alive(run, step):
    e = extinct_at(run)
    return e is None or e > step


def ckpt(run, step):
    """(molecules, median visible length) at a checkpoint, as medlen.py."""
    with gzip.open(f"{run}/checkpoint_{step}.txt.gz", "rt") as f:
        L = f.read().split("\n")
    i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
    n = int(L[i].split()[1])
    lens = [len(m.split()[4].split(".")[0]) for m in L[i + 1:i + 1 + n]]
    return n, statistics.median(lens)


def assay(run, steps):
    """step -> (mutual, parasitic) from tools/assay.py; nan where undefined."""
    out = subprocess.run([sys.executable, f"{REPO}/tools/assay.py", run, "--steps", ",".join(map(str, steps)), "--max", str(END), "--react", REACT],
                         capture_output=True, text=True).stdout
    res = {}
    for l in out.splitlines():
        p = l.split()
        if len(p) >= 6 and p[0].isdigit():
            res[int(p[0])] = (float(p[4]), float(p[5]))
    return res


_cls = {}


def selfscan(s):
    if s not in _cls:
        res = C.parse(C.probe([s], ["--self"]))
        sc = 0 in res.get((0, 0), set())
        _cls[s] = sc and C.expo(s) >= 1.5
    return _cls[s]


def first_scanner(run):
    """Step of the first popdy sample (every SCAN_EVERY, to END) with a self-scanner, or None."""
    bystep = collections.defaultdict(dict)
    zc = subprocess.Popen(["zcat", f"{run}/popdy001.dat.gz"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    aw = subprocess.Popen(["awk", "-F,", f"$1 > {END} {{exit}} $1 % {SCAN_EVERY} == 0 && $3 >= {MINN}"], stdin=zc.stdout, stdout=subprocess.PIPE, text=True)
    zc.stdout.close()
    for l in aw.stdout:
        try:
            st, sp, n = (int(v) for v in l.split(","))
        except ValueError:
            continue
        bystep[st][sp] = n
    aw.wait(); zc.wait()
    # sequences of just these species (species.tsv is in id order and can be very long)
    need = {sp for d in bystep.values() for sp in d}
    seq = {}
    for name in ("species.tsv", "species.tsv.gz"):
        p = f"{run}/{name}"
        if not os.path.exists(p) or len(seq) == len(need):
            continue
        try:
            for l in (gzip.open(p, "rt", errors="replace") if p.endswith(".gz") else open(p, errors="replace")):
                i = l.find("\t")
                if i > 0 and l[:i].isdigit() and int(l[:i]) in need:
                    seq[int(l[:i])] = l.rstrip("\n").split("\t")[-1]
                    if len(seq) == len(need):
                        break
        except EOFError:
            pass
    for st in sorted(bystep):
        for sp, n in sorted(bystep[st].items(), key=lambda kv: -kv[1]):
            if sp in seq and selfscan(seq[sp]):
                return st
    return None


def qnn(run):
    if not os.path.exists(f"{run}/qnn.tsv") or "every 1000 steps" not in open(f"{run}/qnn.tsv").readline():
        b1_qnn.qnn(run)
    rows = [l.split("\t") for l in open(f"{run}/qnn.tsv") if l[0].isdigit()]
    if not rows or max(int(r[0]) for r in rows) < END:
        return None
    return sum(float(r[1]) for r in rows if 100_000 < int(r[0]) <= END)


def ckpt_ok(path, step):
    """True if `path` is a complete checkpoint of `step`: the whole gzip stream decompresses (an
    interrupted write fails here), the header and STEP are right, and the molecule block has the
    number of lines it declares, as does the ENERGY block when present."""
    try:
        with gzip.open(path, "rt") as f:
            L = f.read().split("\n")
    except (OSError, EOFError, UnicodeDecodeError):
        return False
    try:
        if L[0] != "SMOLCKPT 1" or L[1] != f"STEP {step}":
            return False
        i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
        n = int(L[i].split()[1])
        mols = L[i + 1:i + 1 + n]
        if len(mols) != n or any(len(m.split()) < 5 for m in mols):
            return False
        rest = [l for l in L[i + 1 + n:] if l]
        if rest:
            if not rest[0].startswith("ENERGY "):
                return False
            if sum(len(l.split()) for l in rest[1:]) != int(rest[0].split()[1]):
                return False
        return True
    except (StopIteration, ValueError, IndexError):
        return False


def require_endpoint(run):
    """A run counts only with evidence: an EXTINCT record, or a complete checkpoint at END.
    Checked on every summary, cached measures or not."""
    if extinct_at(run) is None and not ckpt_ok(f"{run}/checkpoint_{END}.txt.gz", END):
        raise SystemExit(f"{run}: no extinction record and no complete checkpoint at {END} (failed or unfinished)")


def measure(run):
    r = {"alive": alive(run, END), "len": {}, "pop": {}, "mut": {}, "par": {}}
    for st in sorted(set(LEN_STEPS + POP_STEPS)):
        if alive(run, st) and os.path.exists(f"{run}/checkpoint_{st}.txt.gz"):
            n, ml = ckpt(run, st)
            r["len"][st] = ml
            r["pop"][st] = n
    sts = [s for s in POP_STEPS if alive(run, s)]
    if sts:
        for st, (m, p) in assay(run, sts).items():
            r["mut"][st], r["par"][st] = m, p
    r["scan"] = first_scanner(run)
    r["qnn"] = qnn(run) if r["alive"] else None
    return r


def holm(ps):
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    adj, run = [0.0] * len(ps), 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, ps[i] * (len(ps) - rank)))
        adj[i] = run
    return adj


def main():
    base, new = sys.argv[1], sys.argv[2]
    seeds = sorted(os.path.basename(d) for d in glob.glob(f"{new}/s*") if os.path.isdir(d))
    cache_p = f"{new}/val_cache.json"
    cache = json.load(open(cache_p)) if os.path.exists(cache_p) else {}
    arms = {}
    for name, arm in (("base", base), ("phased", new)):
        arms[name] = {}
        for s in seeds:
            k = f"{name}/{s}"
            require_endpoint(f"{arm}/{s}")
            if k not in cache:
                print("measuring", k, file=sys.stderr, flush=True)
                cache[k] = measure(f"{arm}/{s}")
                json.dump(cache, open(cache_p, "w"))
            arms[name][s] = cache[k]
    A, B = arms["base"], arms["phased"]
    tests = []  # (name, kind, values base, values phased)

    def vals(arm, key, st=None):
        out = []
        for r in arm.values():
            v = r[key] if st is None else r[key].get(str(st), r[key].get(st))
            if v is not None and v == v:  # drop missing and nan
                out.append(v)
        return out
    na, nb = len(A), len(B)
    ka, kb = sum(r["alive"] for r in A.values()), sum(r["alive"] for r in B.values())
    tests.append(("survival to 2M", "fisher", (ka, na), (kb, nb)))
    for st in LEN_STEPS:
        tests.append((f"median length at {st // 1000}k", "mw", vals(A, "len", st), vals(B, "len", st)))
    for st in POP_STEPS:
        tests.append((f"molecules at {st // 1000}k", "mw", vals(A, "pop", st), vals(B, "pop", st)))
    for st in POP_STEPS:
        tests.append((f"parasitic share at {st // 1000}k", "mw", vals(A, "par", st), vals(B, "par", st)))
        tests.append((f"mutual share at {st // 1000}k", "mw", vals(A, "mut", st), vals(B, "mut", st)))
    sa = sum(r["scan"] is not None for r in A.values())
    sb = sum(r["scan"] is not None for r in B.values())
    tests.append(("self-scanner by 2M", "fisher", (sa, na), (sb, nb)))
    tests.append(("QNN 0.1-2M (alive at 2M)", "mw", vals(A, "qnn"), vals(B, "qnn")))

    ps, lines = [], []
    for name, kind, a, b in tests:
        if kind == "fisher":
            p = stats.fisher_exact([[a[0], a[1] - a[0]], [b[0], b[1] - b[0]]]).pvalue
            desc = f"{a[0]}/{a[1]} vs {b[0]}/{b[1]}"
        else:
            p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue if a and b else 1.0
            md = lambda v: f"{statistics.median(v):.3g}" if v else "-"
            desc = f"median {md(a)} (n={len(a)}) vs {md(b)} (n={len(b)})"
        ps.append(p)
        lines.append((name, desc, p))
    adj = holm(ps)
    print(f"PHASED validation: base arm {base} vs PHASED 1 {new}, {na} vs {nb} seeds\n")
    print(f"{'measure':34} {'base vs phased':40} {'p':>8} {'Holm p':>8}")
    for (name, desc, p), q in zip(lines, adj):
        print(f"{name:34} {desc:40} {p:8.3g} {q:8.3g}{'  *' if q < 0.05 else ''}")
    gap = abs(ka / na - kb / nb) * 100
    ok = all(q >= 0.05 for q in adj) and gap <= 25
    print(f"\nsurvival difference {gap:.0f} percentage points (limit 25)")
    print("VERDICT:", "no detectable difference at this sample size" if ok else "differs from the current update")
    for name, arm in (("base", A), ("phased", B)):
        surv = [s for s in seeds if arm[s]["alive"]][:3]
        print(f"first three alive at 2M, {name}: {' '.join(surv)}")


if __name__ == "__main__":
    main()
