#!/usr/bin/env python3
"""The v2 run on aida: every productive pair of every t2c confirmatory world, 100k windows, with toggle
knockout and the two deterministic replays (README.md here).

usage: run_full.py OUT_DIR [--jobs 8] [--mem 45] [--only N]

Largest worlds first, at most --jobs at once, and only while their estimated memory fits in --mem GB
(measured: about 110 bytes per byte of exec.tsv.gz at worst). A world is finished when its .windows.tsv
exists; finished worlds are skipped, so the same command resumes a stopped run. --only N: the N smallest.
"""
import glob, os, subprocess, sys, time

out = sys.argv[1]
def opt(name, dflt):
    return int(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else dflt
JOBS, MEM, ONLY = opt("--jobs", 8), opt("--mem", 45), opt("--only", 0)
HERE = os.path.dirname(os.path.abspath(__file__))
SMOLMECH = os.path.expanduser("~/smol-mech-det/target/release/smol-mech")
ROOT = os.path.expanduser("~/gpuruns/tango/t2c")
os.makedirs(out, exist_ok=True)

todo = []
for fo in ("orig", "P16", "S16", "sr4"):
    for w in glob.glob(f"{ROOT}/{fo}/*_WORLD*"):
        todo.append((os.path.getsize(w + "/exec.tsv.gz"), w, f"{out}/{fo}__{os.path.basename(w)}"))
todo.sort(reverse=True)
if ONLY:
    todo = todo[-ONLY:]
total, bytes_all = len(todo), sum(t[0] for t in todo)
todo = [t for t in todo if not os.path.exists(t[2] + ".windows.tsv")]
done, bytes_done, failed = total - len(todo), bytes_all - sum(t[0] for t in todo), []
print(f"worlds {total}, already finished {done}", flush=True)
need = lambda size: 0.3 + size * 120 / 1e9
running, t0 = [], time.time()
while todo or running:
    used = sum(need(t[0]) for _, t, _ in running)
    while len(running) < JOBS:
        i = next((i for i, t in enumerate(todo) if not running or used + need(t[0]) <= MEM), None)
        if i is None:
            break
        t = todo.pop(i)
        used += need(t[0])
        log = open(t[2] + ".log", "w")
        running.append((subprocess.Popen(
            [sys.executable, f"{HERE}/mechprobe.py", t[1], SMOLMECH, t[2], "--window", "100000", "--cover", "1",
             "--cap", "0", "--knockout", "--det", "--split"], stdout=log, stderr=log), t, log))
    time.sleep(0.5)
    for r in [r for r in running if r[0].poll() is not None]:
        running.remove(r)
        pr, t, log = r
        log.close()
        done += 1
        bytes_done += t[0]
        ok = pr.returncode == 0 and os.path.exists(t[2] + ".windows.tsv")
        if not ok:
            failed.append(t[2])
        print(f"{done}/{total} {100 * bytes_done / bytes_all:.0f}% of input, {(time.time() - t0) / 60:.0f} min "
              f"{os.path.basename(t[2])} {'ok' if ok else 'FAILED'}", flush=True)
print(f"done: {total - len(failed)} ok, {len(failed)} failed {' '.join(failed)}")
