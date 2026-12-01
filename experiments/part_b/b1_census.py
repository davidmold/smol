#!/usr/bin/env python3
"""b1_census.py RUNDIR [RUNDIR ...] -> census.tsv in each run (experiments/part_b/B1_PLAN.md).

Every kept 100k checkpoint is scored:
  - mols, occupancy, median molecule length (visible strand), mean cell energy (energy runs);
  - functional classes, molecule-weighted, over species with >= 20 molecules, from a self-reaction
    probe (smol-react --self --final; with --lysis2 in LYSIS 2 runs), seeds 1 and 2, scored on net
    gain (copies of the species among products + surviving active + surviving passive, minus the 2
    that went in); the smaller of the two seeds counts:
      F3 processive   >= 3 exact copies in the one reaction and net gain >= 1
      F0 copier       net gain >= 1, fewer than 3 copies
      NS non-self-copier (net gain < 1)
    plus 'small', the share of molecules in species with < 20 molecules (not probed);
  - lysis, from energy_sp.tsv over the window (t-100k, t]: the share of all copying energy paid
    from tanks (tanks fill only by lysis), symbols lysed, and
      F4      share of molecules in species with >= 20 molecules whose window spending was
              >= 50% from their tank and which lysed > 0 symbols
      F4cloud share of molecules in species of any size with tank share >= 50% and lysed > 0
F1 (self-scan) and F2 (obligate pairs) are not scored here (B1 is classic chemistry; F2 is
STRANDCOPY's class, F1 needs a step trace).
Probe results are cached across runs in ~/smol/runs/partb/probe_cache.json."""
import sys, os, re, gzip, glob, json, subprocess, tempfile, statistics as st
from collections import Counter, defaultdict

REACT = os.path.expanduser("~/smol-src/target/release/smol-react")
CACHE = os.path.expanduser("~/smol/runs/partb/probe_cache.json")
MINMOL = 20
try:
    cache = json.load(open(CACHE))
except Exception:
    cache = {}

def probe(seqs, lysis2):
    """classify sequences; returns {seq: class}"""
    key = lambda s: ("L2:" if lysis2 else "L0:") + s
    todo = [s for s in seqs if key(s) not in cache]
    if todo:
        res = {s: [] for s in todo}
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
            for i, s in enumerate(todo):
                f.write(f"R m{i} {s}\n")
            fn = f.name
        for sd in (1, 2):
            args = [REACT, fn, "5000", "--self", "--final", "--seed", str(sd)] + (["--lysis2"] if lysis2 else [])
            out = subprocess.run(args, capture_output=True, text=True).stdout
            for blk in re.split(r"\n(?=\S)", out):
                m = re.match(r"(m\d+)\s+initiates with", blk)
                if not m:
                    continue
                s = todo[int(m.group(1)[1:])]
                prods = re.findall(r"-> (?:product|passive made) \S+\s+(\S+)", blk)
                fin = re.search(r"final act=(\S+) pas=(\S+)", blk)
                outs = prods + (list(fin.groups()) if fin else [])
                res[s].append((prods.count(s), outs.count(s) - 2))
        os.unlink(fn)
        for s, r in res.items():
            if len(r) < 2:
                c = "NS"
            else:
                copies = min(x[0] for x in r); net = min(x[1] for x in r)
                c = "F3" if copies >= 3 and net >= 1 else "F0" if net >= 1 else "NS"
            cache[key(s)] = c
    return {s: cache[key(s)] for s in seqs}

def species_seqs(run, want):
    """id -> sequence for the ids wanted, from species.tsv(.gz)"""
    out = {}
    for fn in ("species.tsv.gz", "species.tsv"):
        p = os.path.join(run, fn)
        if not os.path.exists(p):
            continue
        op = gzip.open if fn.endswith(".gz") else open
        try:
            with op(p, "rt") as f:
                for l in f:
                    t = l.rstrip("\n").split("\t")
                    if len(t) >= 5 and t[0].isdigit() and int(t[0]) in want:
                        out[int(t[0])] = t[4]
        except EOFError:
            pass
    return out

def read_ckpt(path):
    L = gzip.open(path, "rt").read().split("\n")
    i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
    cfg = {}
    c0 = next(k for k, l in enumerate(L) if l.startswith("CONFIG "))
    for l in L[c0 + 1:c0 + 1 + int(L[c0].split()[1])]:
        p = l.split()
        if len(p) >= 2:
            cfg[p[0]] = p[1]
    n = int(L[i].split()[1])
    sp = Counter(); lens = []
    for m in L[i + 1:i + 1 + n]:
        p = m.split()
        sp[int(p[3])] += 1
        lens.append(len(p[4].split(".")[0]))
    ecell = None
    j = i + 1 + n
    if j < len(L) and L[j].startswith("ENERGY"):
        import struct
        vals = [struct.unpack("<d", int(t, 16).to_bytes(8, "little"))[0] for row in L[j + 1:] for t in row.split()]
        ecell = sum(vals) / len(vals) if vals else None
    return cfg, sp, lens, ecell

def energy_windows(run):
    """step -> {species: (spent_mol, spent_cell, lysed)} summed per 100k window"""
    w = defaultdict(lambda: defaultdict(lambda: [0.0, 0.0, 0]))
    p = os.path.join(run, "energy_sp.tsv")
    if os.path.exists(p):
        for l in open(p):
            t = l.split("\t")
            if not t[0].isdigit():
                continue
            step = int(t[0]); win = ((step - 1) // 100000 + 1) * 100000
            v = w[win][int(t[1])]
            v[0] += float(t[2]); v[1] += float(t[3]); v[2] += int(t[4])
    return w

def census(run):
    cks = sorted(glob.glob(os.path.join(run, "checkpoint_*.txt.gz")), key=lambda f: int(re.findall(r"_(\d+)\.txt", f)[0]))
    cks = [c for c in cks if int(re.findall(r"_(\d+)\.txt", c)[0]) % 100000 == 0]
    snaps = []
    for ck in cks:
        try:
            snaps.append((int(re.findall(r"_(\d+)\.txt", ck)[0]),) + read_ckpt(ck))
        except (EOFError, OSError, StopIteration, ValueError):
            continue  # a checkpoint still being written
    want = {s for _, _, sp, _, _ in snaps for s, c in sp.items() if c >= MINMOL}
    seqs = species_seqs(run, want)  # one pass over the species file
    ew = energy_windows(run)
    rows = []
    for step, cfg, sp, lens, ecell in snaps:
        n = sum(sp.values())
        if n == 0:
            continue
        cells = int(cfg.get("GRIDX", 125)) * int(cfg.get("GRIDY", 100))
        lysis2 = cfg.get("LYSIS", "0") == "2"
        big = {s: c for s, c in sp.items() if c >= MINMOL}
        cls = probe(sorted({seqs[s] for s in big if s in seqs}), lysis2)
        share = Counter()
        for s, c in big.items():
            share[cls.get(seqs.get(s), "NS") if s in seqs else "NS"] += c
        small = n - sum(big.values())
        win = ew.get(step, {})
        tot_m = sum(v[0] for v in win.values()); tot_c = sum(v[1] for v in win.values())
        lysed = sum(v[2] for v in win.values())
        pred = {s for s, v in win.items() if v[2] > 0 and v[0] + v[1] > 0 and v[0] / (v[0] + v[1]) >= 0.5}
        f4 = sum(c for s, c in big.items() if s in pred)
        f4c = sum(c for s, c in sp.items() if s in pred)
        rows.append([step, n, n / cells, st.median(lens), ecell if ecell is not None else float("nan"),
                     share["F3"] / n, share["F0"] / n, share["NS"] / n, small / n,
                     tot_m / (tot_m + tot_c) if tot_m + tot_c > 0 else 0.0, lysed, f4 / n, f4c / n])
    with open(os.path.join(run, "census.tsv"), "w") as f:
        f.write("step\tmols\toccupancy\tmedlen\tmean_ecell\tF3\tF0\tNS\tsmall\tlysis_share\tlysed\tF4\tF4cloud\n")
        for r in rows:
            f.write("\t".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in r) + "\n")
    return rows

if __name__ == "__main__":
    for run in sys.argv[1:]:
        if not glob.glob(os.path.join(run, "checkpoint_*.txt.gz")):
            continue
        rows = census(run)
        json.dump(cache, open(CACHE + ".tmp", "w")); os.replace(CACHE + ".tmp", CACHE)
        last = rows[-1] if rows else None
        print(run, f"{len(rows)} windows" + (f"; last {last[0]}: occ {last[2]:.2f} medlen {last[3]} F3 {last[5]:.2f} F4 {last[11]:.3f} F4cloud {last[12]:.3f}" if last else ""), flush=True)
