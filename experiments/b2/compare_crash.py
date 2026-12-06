#!/usr/bin/env python3
"""compare_crash.py REF RUN STEP: a run killed mid-run, trimmed to checkpoint STEP and resumed
(gate V2; as experiments/gpu/accept/compare4.py) against the straight run REF. Every file of REF
must be in RUN with the same (decompressed) contents; the progress lines are RUN's out.txt up to
STEP followed by its out_res.txt (steps/s masked)."""
import gzip, os, re, sys
ref, run, cut = sys.argv[1], sys.argv[2], int(sys.argv[3])
mask = lambda x: re.sub(rb"[0-9.]+ steps/s", b"# steps/s", x)
rd = lambda p: gzip.open(p).read() if p.endswith(".gz") else open(p, "rb").read()
skip = ("run.conf", "status", "err.txt", "out.txt", "pid", "crash.txt", "out_res.txt")
bad = []; n = 0
for f in sorted(os.listdir(ref)):
    if f in skip:
        continue
    n += 1
    p = os.path.join(run, f)
    if not os.path.exists(p):
        bad.append(f"{f}: missing")
    elif rd(os.path.join(ref, f)) != rd(p):
        bad.append(f"{f}: differs")
def upto(lines, s):
    out = []
    for l in lines:
        m = re.match(rb"Step (\d+) done", l)
        if m and int(m.group(1)) > s:
            break
        out.append(l)
    return out
a = [l for l in mask(open(os.path.join(ref, "out.txt"), "rb").read()).split(b"\n") if l]
b = [l for l in upto(mask(open(os.path.join(run, "out.txt"), "rb").read()).split(b"\n"), cut) if l]
b += [l for l in mask(open(os.path.join(run, "out_res.txt"), "rb").read()).split(b"\n") if l]
n += 1
if a != b:
    bad.append(f"progress lines (reconstructed): differ ({len(a)} vs {len(b)} lines)")
extra = sorted(f for f in os.listdir(run) if f not in os.listdir(ref) and f not in skip and not f.endswith(".trimmed_tail"))
print(f"{n} files compared: {'IDENTICAL' if not bad else 'DIFFER'}" + (f"; extra files: {extra}" if extra else ""))
for x in bad:
    print("   ", x)
sys.exit(1 if bad or extra else 0)
