#!/usr/bin/env python3
"""cont_setup.py small | big     (run on aida; CONT_PLAN.md)

small: the three established processive worlds of findings 15 at 10.3M, 4 reseeds each, to 20.3M.
big:   big/classic_400x300 (restored from S3) from its last checkpoint to 15M.
Each continuation is made in ~/smol/runs/cont/<name> with ckpt_edit (live species only), so the
source runs are untouched. Writes ~/smol/runs/cont/jobs_<small|big>.txt (run + scan per line)."""
import sys, os, re, glob, subprocess
H = os.path.expanduser("~"); R = f"{H}/smol/runs"; OUT = f"{R}/cont"; B = f"{H}/smol-src/target/release"
T = f"{H}/smol-src/tools"; E = os.path.dirname(os.path.abspath(__file__))
COMMON = ["--set", "GZIPLOGS", "1", "--set", "SPECIESFORGET", "1", "--set", "OFFSPRINGLOG", "0",
          "--set", "DISTURB_EVERY", "0", "--set", "CKPTEVERY", "200000", "--set", "KEEPCKPT", "1",
          "--set", "CKPTKEEPEVERY", "200000"]
def make(src, step, name, nsteps, seed):
    d = f"{OUT}/{name}"
    if not os.path.exists(f"{d}/checkpoint_{step}.txt.gz"):
        subprocess.run(["python3", f"{T}/ckpt_edit.py", src, f"checkpoint_{step}.txt.gz", d, "--live-species",
                        "--rng-seed", str(seed), "--set", "NSTEPS", str(nsteps)] + COMMON, check=True, stdout=subprocess.DEVNULL)
    return (f"cd {d} && [ -f done ] || {{ {B}/smol resume checkpoint_{step}.txt.gz --reseed {seed} > log.txt 2>&1; "
            f"python3 {E}/cont_scan.py {d} {step} > scan_summary.txt 2>&1; touch done; }}")
os.makedirs(OUT, exist_ok=True); mode = sys.argv[1]; jobs = []
if mode == "small":
    for w in ("base/rep3", "base/rep18", "clustered/rep35"):
        for k in (1, 2, 3, 4):
            jobs.append(make(f"{R}/disturb/{w}", 10300000, f"{w.replace('/', '_')}_r{k}", 20300000, k))
else:
    src = f"{R}/big/classic_400x300"
    step = max(int(re.search(r"checkpoint_(\d+)\.txt\.gz", f).group(1)) for f in glob.glob(f"{src}/checkpoint_*.txt.gz"))
    jobs.append(make(src, step, "classic_400x300", 15000000, 1))
    print("big from", step)
open(f"{OUT}/jobs_{mode}.txt", "w").write("\n".join(jobs) + "\n"); print(len(jobs), "jobs")
