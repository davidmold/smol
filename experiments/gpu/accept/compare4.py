#!/usr/bin/env python3
"""compare4.py REF RUN: test 4 comparison (PLAN4.md)."""
import sys, os, gzip, re
ref, run = sys.argv[1], sys.argv[2]
mask = lambda x: re.sub(rb"[0-9.]+ steps/s", b"# steps/s", x)
rd = lambda p: gzip.open(p).read() if p.endswith(".gz") else open(p, "rb").read()
bad = []; n = 0
for f in sorted(os.listdir(ref)):
    if f in ("run.conf", "status", "err.txt", "out.txt", "pid", "crash.txt"): continue
    n += 1
    p = os.path.join(run, f)
    if not os.path.exists(p): bad.append(f"{f}: missing"); continue
    if rd(os.path.join(ref, f)) != rd(p): bad.append(f"{f}: differs")
# stdout: crashed lines up to 150000, then the resumed run's
def upto(lines, s):
    out = []
    for l in lines:
        m = re.match(rb"Step (\d+) done", l)
        if m and int(m.group(1)) > s: break
        out.append(l)
    return out
a = mask(open(os.path.join(ref, "out.txt"), "rb").read()).split(b"\n")
b = upto(mask(open(os.path.join(run, "out.txt"), "rb").read()).split(b"\n"), 150000)
b = [l for l in b if l] + mask(open(os.path.join(run, "out_res.txt"), "rb").read()).split(b"\n")
a = [l for l in a if l]; b = [l for l in b if l]
n += 1
if a != b: bad.append(f"stdout (reconstructed): differs ({len(a)} vs {len(b)} lines)")
extra = sorted(f for f in os.listdir(run) if f not in os.listdir(ref) and f not in ("out_res.txt", "crash.txt", "pid")
               and not f.endswith(".trimmed_tail") and not re.match(r"checkpoint_(\d+)\.txt\.gz", f) or
               (re.match(r"checkpoint_(\d+)\.txt\.gz", f) and f not in os.listdir(ref) and int(re.match(r"checkpoint_(\d+)", f).group(1)) > 150000))
print(f"{os.path.basename(run)}: {n} files compared, {'IDENTICAL' if not bad else 'DIFFER'}" + (f"; unexpected extra: {extra}" if extra else ""))
for x in bad: print("   ", x)
