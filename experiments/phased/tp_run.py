#!/usr/bin/env python3
"""The §14 transplant experiment for one update (experiments/phased/PLAN_transplant.md).

    tp_run.py OUT {current|phased} [--jobs 10] [--steps 300000]

Same design, seeds, edits and reseeds as experiments/processive/transplant.py (communities from
--src: tp_trim.py copies of ~/smol/runs/pr0x with the species list trimmed); `phased` adds
PHASED 1, THREADS 1. Binary and tools from ~/smol-src. Each run's wall time goes to its
time.txt; the arm's total wall time to OUT/arm_time.txt. A run counts as done only after a clean
exit (DONE).
"""
import argparse, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("arm", choices=["current", "phased"])
ap.add_argument("--jobs", type=int, default=10); ap.add_argument("--steps", type=int, default=300000)
ap.add_argument("--src", default=os.path.expanduser("~/smol/runs/pr0x"), help="community dirs (tp_trim.py output)")
a = ap.parse_args()
H = os.path.expanduser("~")
SRC = f"{H}/smol-src"
S = json.load(open(f"{SRC}/experiments/processive/seqs.json"))
BIN = f"{SRC}/target/release/smol"; ED = [sys.executable, f"{SRC}/tools/ckpt_edit.py"]
COMM = ["seed21021", "seed29029", "seed36036", "seed40040", "seed47047", "seed56056"]
EXTRA = [("PHASED", "1"), ("THREADS", "1")] if a.arm == "phased" else []
OUT = os.path.abspath(a.out)


def timed(d, cmd):
    t = time.monotonic()
    with open(f"{d}/log.txt", "w") as f:
        r = subprocess.run(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT)
    open(f"{d}/time.txt", "w").write(f"{time.monotonic() - t:.2f}\n")
    if r.returncode == 0:
        open(f"{d}/DONE", "w").write("")


def empty(name, seq, k):
    d = f"{OUT}/empty/{name}/rep{k}"
    if os.path.exists(f"{d}/DONE"):
        return
    os.makedirs(d, exist_ok=True)
    cells = [(60 + i, 48 + j) for i in range(5) for j in range(5)][:20]
    L = ["GRIDX 125", "GRIDY 100", "DECAY 0.0005", "MUTATE 0.0002", f"RANDSEED {7001 + k}",
         f"NSTEPS {a.steps}", "OFFSPRINGLOG 1", "GZIPLOGS 1", "POPDYEVERY 1000", "SNAPEVERY 5000",
         "CKPTEVERY 50000", "KEEPCKPT 2", "CKPTKEEPEVERY 100000"] + [f"{k_} {v}" for k_, v in EXTRA]
    L += [f"AGENT  {seq} 20 Q"] + [f"GRIDPOS {x} {y}" for x, y in cells]
    open(f"{d}/run.conf", "w").write("\n".join(L) + "\n")
    timed(d, [BIN, "run", "run.conf"])


def intro(comm, name, seq, k):
    d = f"{OUT}/{comm}/{name}/rep{k}"
    if os.path.exists(f"{d}/DONE"):
        return
    src = f"{a.src}/{comm}"; ck = "checkpoint_2500000.txt.gz"
    ops = ["--set", "NSTEPS", str(2500000 + a.steps), "--set", "GZIPLOGS", "1", "--set", "CKPTEVERY", "50000",
           "--set", "CKPTKEEPEVERY", "100000"]
    for k_, v in EXTRA:
        ops += ["--set", k_, v]
    ops += ["--region", "60,64,48,52", "--clear"]
    if seq:
        ops += ["--add", seq, "20"]
    subprocess.run(ED + [src, ck, d, "--rng-seed", str(k + 1)] + ops, check=True, stdout=subprocess.DEVNULL)
    timed(d, [BIN, "resume", ck, "--reseed", str(9100 + k)])


jobs = []
for k in range(3):
    for name, seq in S.items():
        jobs.append(lambda n=name, s=seq, k=k: empty(n, s, k))
    for c in COMM:
        for name, seq in list(S.items()) + [("NONE", None)]:
            jobs.append(lambda c=c, n=name, s=seq, k=k: intro(c, n, s, k))
os.makedirs(OUT, exist_ok=True)
t0 = time.monotonic()
with ThreadPoolExecutor(a.jobs) as ex:
    for f in [ex.submit(j) for j in jobs]:
        f.result()
open(f"{OUT}/arm_time.txt", "w").write(f"{time.monotonic() - t0:.1f} seconds for {len(jobs)} runs, {a.jobs} at a time\n")
