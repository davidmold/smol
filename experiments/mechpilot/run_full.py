#!/usr/bin/env python3
"""The v2 run on aida: every productive pair of every t2c confirmatory world, 100k windows, with toggle
knockout and the two deterministic replays (README.md here).

usage: run_full.py OUT_DIR [--jobs 8] [--mem 45] [--only N]

Largest worlds first, at most --jobs at once, and only while their estimated memory fits in --mem GB
(measured per byte of exec.tsv.gz: about 110 bytes for orig, 25-42 for the others). A world is finished when its .windows.tsv
exists; finished worlds are skipped, so the same command resumes a stopped run. Worlds whose
mechprobe.py is still running (left by a launcher that was stopped) are adopted, not started again. --only N: the N smallest.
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
need = lambda t: 0.3 + t[0] * (120 if "/orig/" in t[1] else 50) / 1e9


class Adopted:
    """A mechprobe.py process started by an earlier launcher."""
    returncode = 0  # unknown: success is judged by .windows.tsv
    def __init__(self, pid):
        self.pid = pid
    def poll(self):
        return None if self.pid in probes() else 0


def probes():
    """pid -> (world, output prefix) of the running mechprobe.py processes."""
    r = {}
    for d in glob.glob("/proc/[0-9]*"):
        try:
            a = open(d + "/cmdline").read().split("\0")
        except OSError:
            continue
        if len(a) > 4 and a[1].endswith("/mechprobe.py"):
            r[int(d[6:])] = (a[2], a[4])
    return r


running, t0 = [], time.time()
for pid, (w, o) in probes().items():
    for t in [t for t in todo if t[1] == w and t[2] == o]:
        todo.remove(t)
        running.append((Adopted(pid), t, open(os.devnull)))
print(f"adopted {len(running)} running worlds", flush=True)
while todo or running:
    used = sum(need(t) for _, t, _ in running)
    while len(running) < JOBS:
        i = next((i for i, t in enumerate(todo) if not running or used + need(t) <= MEM), None)
        if i is None:
            break
        t = todo.pop(i)
        used += need(t)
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
