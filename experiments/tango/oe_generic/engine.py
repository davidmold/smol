#!/usr/bin/env python3
"""Exploratory (17 Dec 2026): in-vitro reactions for oe_scan.py's classes, one run per directed pair,
mutation off, at most 1001 steps; the first released product only (oe_scan.py's rule).

Two engines, giving the same record per directed reaction (x initiates with y):
  ok (P(bind) > 0), out_x, out_y (final strings of x and y), prod (first product or ''), togg ('^'
  executions), steps.
- smol:  smol-react PAIRS 1001 --compat --steptrace --pointers PTR: --compat reseeds MT19937 (seed
         4357, the C++ default) before each reaction, so each is independent of the others in the
         call. One call per unordered pair {a, b} gives (a,a), (a,b), (b,a), (b,b); a == b uses --self.
- rid:   react_id --pairs (experiments/published/oe_scan.py's engine, classic chemistry only:
         POINTERS 2222); toggles with --trace on request (one call per pair).

    engine.py smol SMOL_REACT PTR PAIRS.tsv OUT.tsv   PAIRS: a TAB b (unordered, unique)
    engine.py rid  REACT_ID PAIRS.tsv OUT.tsv [--trace]   PAIRS: x TAB y (directed)
OUT: ptr x y ok out_x out_y prod togg steps
"""
import json, os, subprocess, sys, tempfile
from multiprocessing import Pool

MAXSTEPS = "1001"


def smol_group(arg):
    react, ptr, a, b = arg
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R A {a}\n" + ("" if a == b else f"R B {b}\n")); path = f.name
    try:
        out = subprocess.run([react, path, MAXSTEPS, "--compat", "--steptrace", "--pointers", ptr]
                             + (["--self"] if a == b else []), capture_output=True, text=True, timeout=300, check=True).stdout
    finally:
        os.unlink(path)
    seq = {"A": a, "B": b}; res = []; cur = None
    for l in out.splitlines():
        if l.startswith("PAIR "):
            p = l.split(); x, y = p[1], p[2]
            pb = float(p[3][2:]); act = p[4][4:]
            cur = dict(x=x, y=y, ok=pb > 0, act=act, togg=0, prod=None)
        elif l.startswith("T ") and cur is not None:
            if l.split()[2] == "^":
                cur["togg"] += 1
        elif l.startswith("PROD ") and cur is not None:
            if cur["prod"] is None:
                q = l.split(); cur["prod"] = q[2] if len(q) > 2 else ""
        elif l.startswith("END ") and cur is not None:
            q = l.split()
            steps = int(q[1].split("=")[1])
            fa = next((t[4:] for t in q if t.startswith("act=")), "")
            fp = next((t[4:] for t in q if t.startswith("pas=")), "")
            x, y = seq[cur["x"]], seq[cur["y"]]
            if not cur["ok"]:
                res.append((ptr, x, y, 0, x, y, "", 0, 0))
            else:
                ox, oy = (fa, fp) if cur["act"] == cur["x"] else (fp, fa)
                res.append((ptr, x, y, 1, ox, oy, cur["prod"] or "", cur["togg"], steps))
            cur = None
    return res


def rid_batch(arg):
    react, pairs, trace = arg
    res = []
    if trace:
        for x, y in pairs:
            d = json.loads(subprocess.run([react, x, y, "--maxsteps", MAXSTEPS, "--trace"], capture_output=True, text=True, timeout=300).stdout)
            res.append(rec(x, y, d, sum(1 for s in d.get("trace", []) if s.get("next") == "^")))
        return res
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write("".join(f"{x} {y}\n" for x, y in pairs)); path = f.name
    try:
        out = subprocess.run([react, "--pairs", path, "--maxsteps", MAXSTEPS], capture_output=True, text=True, timeout=3600).stdout.splitlines()
    finally:
        os.unlink(path)
    for (x, y), l in zip(pairs, out):
        res.append(rec(x, y, json.loads(l), ""))
    return res


def rec(x, y, d, togg):
    if d.get("error") or d["bind_probability"] <= 0:
        return ("2222", x, y, 0, x, y, "", togg if togg != "" else "", 0)
    fa, fp = d["final_active"] or "", d["final_passive"] or ""
    ox, oy = (fa, fp) if d["active"] == "A" else (fp, fa)
    return ("2222", x, y, 1, ox, oy, d["released"][0] if d["released"] else "", togg, d.get("steps", 0))


if __name__ == "__main__":
    mode = sys.argv[1]
    jobs = int(os.environ.get("JOBS", "11"))
    with open(sys.argv[-1] if mode == "smol" else sys.argv[4], "w") as fo, Pool(jobs) as pool:
        if mode == "smol":
            react, ptr, pin = sys.argv[2:5]
            P = [l.rstrip("\n").split("\t") for l in open(pin) if l.strip()]
            it = pool.imap_unordered(smol_group, [(react, ptr, a, b) for a, b in P], chunksize=16)
            total = len(P)
        else:
            react, pin = sys.argv[2:4]; trace = "--trace" in sys.argv
            P = [tuple(l.rstrip("\n").split("\t")) for l in open(pin) if l.strip()]
            n = 50 if trace else 2000
            it = pool.imap_unordered(rid_batch, [(react, P[i:i + n], trace) for i in range(0, len(P), n)])
            total = (len(P) + n - 1) // n
        for i, res in enumerate(it, 1):
            fo.write("".join("\t".join(map(str, r)) + "\n" for r in res))
            if i % max(1, total // 50) == 0:
                print(f"{i}/{total}", file=sys.stderr, flush=True)
    print("done", file=sys.stderr, flush=True)
