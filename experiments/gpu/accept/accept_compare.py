#!/usr/bin/env python3
"""accept_compare.py REF_DIR GPU_DIR [REF_DIR GPU_DIR ...]: compare every output file of each run
pair (acceptance test 1, PLAN.md). Prints one line per run and a total."""
import sys, os, gzip, re
SKIP = {"DONE", "run.conf", "all.done"}
mask = lambda b: re.sub(rb"[0-9.]+ steps/s", b"# steps/s", b)
def content(p):
    if p.endswith(".gz"):
        with gzip.open(p, "rb") as f: return f.read()
    return open(p, "rb").read()
def first_diff(a, b):
    la, lb = a.split(b"\n"), b.split(b"\n")
    for i, (x, y) in enumerate(zip(la, lb)):
        if x != y: return f"line {i+1}: {x[:80]!r} vs {y[:80]!r}"
    return f"length {len(la)} vs {len(lb)} lines"
args = sys.argv[1:]; tot_files = tot_bad = runs_bad = 0
for ref, gpu in zip(args[::2], args[1::2]):
    rf = sorted(f for f in os.listdir(ref) if f not in SKIP)
    gf = sorted(f for f in os.listdir(gpu) if f not in SKIP)
    bad = []; rawdiff = 0
    for f in rf:
        if f not in gf: bad.append(f"{f}: missing"); continue
        a, b = content(os.path.join(ref, f)), content(os.path.join(gpu, f))
        if f == "out.txt": a, b = mask(a), mask(b)
        if a != b: bad.append(f"{f}: {first_diff(a, b)}")
        elif f.endswith(".gz") and open(os.path.join(ref, f), "rb").read() != open(os.path.join(gpu, f), "rb").read(): rawdiff += 1
    extra = [f for f in gf if f not in rf]
    if extra: bad.append("extra files: " + " ".join(extra))
    tot_files += len(rf); tot_bad += len(bad); runs_bad += bool(bad)
    print(f"{os.path.basename(ref):<8} {len(rf)} files {'IDENTICAL' if not bad else 'DIFFER'}" + (f" (gzip bytes differ in {rawdiff})" if rawdiff else ""))
    for x in bad: print("    " + x)
print(f"TOTAL: {len(args)//2} runs, {tot_files} files, {tot_bad} problems, {runs_bad} runs with differences")
