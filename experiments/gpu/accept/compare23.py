#!/usr/bin/env python3
"""compare23.py A B [--gz-and-ckpt] [--after STEP]: compare two run directories (PLAN23.md).
Default: every file of A (except run.conf, status, pid, err.txt, crash.txt, *.trimmed_tail) must
match in B (gz decompressed; out*.txt with steps/s masked). --gz-and-ckpt: only gzip logs and
checkpoints; with --after, only checkpoints after STEP. Prints a verdict and the plain files'
line counts on both sides."""
import sys, os, gzip, re
a, b = sys.argv[1], sys.argv[2]; gzck = "--gz-and-ckpt" in sys.argv
after = int(sys.argv[sys.argv.index("--after") + 1]) if "--after" in sys.argv else -1
SKIP = {"run.conf", "status", "pid", "err.txt", "crash.txt"}
mask = lambda x: re.sub(rb"[0-9.]+ steps/s", b"# steps/s", x)
def rd(p): return gzip.open(p).read() if p.endswith(".gz") else open(p, "rb").read()
def ck_step(f): m = re.match(r"checkpoint_(\d+)\.txt\.gz$", f); return int(m.group(1)) if m else None
bad = []; n = 0; plain = []
for f in sorted(os.listdir(a)):
    if f in SKIP or f.endswith(".trimmed_tail"): continue
    st = ck_step(f)
    if gzck and not f.endswith(".gz"): plain.append(f); continue
    if st is not None and st <= after: continue
    n += 1
    if not os.path.exists(os.path.join(b, f)): bad.append(f"{f}: missing in B"); continue
    x, y = rd(os.path.join(a, f)), rd(os.path.join(b, f))
    if f.startswith("out"): x, y = mask(x), mask(y)
    if x != y:
        lx, ly = x.split(b"\n"), y.split(b"\n")
        i = next((i for i, (p, q) in enumerate(zip(lx, ly)) if p != q), min(len(lx), len(ly)))
        bad.append(f"{f}: differs at line {i+1} ({len(lx)} vs {len(ly)} lines)")
extra = [f for f in os.listdir(b) if f not in os.listdir(a) and f not in SKIP and not f.endswith(".trimmed_tail")]
print(f"{a} vs {b}: {n} files compared, {'IDENTICAL' if not bad else str(len(bad)) + ' DIFFER'}")
for x in bad: print("   ", x)
if extra: print("    only in B:", " ".join(sorted(extra)))
for f in plain:
    cnt = lambda p: sum(1 for _ in open(p, "rb")) if os.path.exists(p) else "-"
    print(f"    plain file {f}: {cnt(os.path.join(a, f))} vs {cnt(os.path.join(b, f))} lines")
