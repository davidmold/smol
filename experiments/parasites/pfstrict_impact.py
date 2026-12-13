#!/usr/bin/env python3
"""How many species does the strict (net gain) self-copy probe reclassify? (PFSTRICT, Dec 11)

    pfstrict_impact.py SELFCOPY_BIN OUTDIR RUN_DIR [RUN_DIR ...]

Per run: every sequence in species.tsv is probed with smol-selfcopy (lax, the probe the run used)
and smol-selfcopy --strict, both with the run's run.conf. A species is reclassified if lax says it
copies itself and strict says it does not (strict cannot pass what lax fails: it counts copies
released in the same trials, and needs at least one). Abundance from popdy001.dat (step,species,
count): the reclassified species' share of all molecules, summed over all popdy rows (time
average) and at the last row, and each reclassified species' peak count.

Writes OUTDIR/<run>.tsv (reclassified species: id, born, peak, peak_step, seq) and prints one
summary line per run.
"""
import os, subprocess, sys
from collections import defaultdict


def probe(binary, conf, seqs, strict):
    r = subprocess.run([binary] + (["--strict"] if strict else []) + [conf],
                       input="\n".join(seqs) + "\n", capture_output=True, text=True, check=True)
    out = {}
    for l in r.stdout.splitlines():
        b, q = l.split("\t", 1)
        out[q] = b == "1"
    assert len(out) == len(set(seqs)), "probe output incomplete"
    return out


def main():
    binary, outdir, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
    os.makedirs(outdir, exist_ok=True)
    print("run\tspecies\tseqs\tlax_fail\tstrict_fail\treclassified\tstrict_only\tshare_time\tshare_last\treclass_peak_ge20\tmax_peak\tmax_peak_id")
    for run in runs:
        sp = {}
        born = {}
        with open(os.path.join(run, "species.tsv")) as f:
            for l in f:
                p = l.rstrip("\n").split("\t")
                if len(p) >= 5 and p[0].isdigit():
                    sp[int(p[0])] = p[4]
                    born[int(p[0])] = p[1]
        seqs = sorted(set(sp.values()))
        conf = os.path.join(run, "run.conf")
        lax = probe(binary, conf, seqs, False)
        st = probe(binary, conf, seqs, True)
        recl = {i for i, q in sp.items() if lax[q] and not st[q]}
        strict_only = sum(1 for q in seqs if st[q] and not lax[q])
        tot = 0; rc = 0; peak = defaultdict(lambda: (0, 0))
        last_step = None; last_tot = 0; last_rc = 0
        with open(os.path.join(run, "popdy001.dat")) as f:
            for l in f:
                p = l.split(",")
                if len(p) < 3:
                    continue
                s, i, n = int(p[0]), int(p[1]), int(p[2])
                if s != last_step:
                    last_step, last_tot, last_rc = s, 0, 0
                tot += n; last_tot += n
                if i in recl:
                    rc += n; last_rc += n
                    if n > peak[i][0]:
                        peak[i] = (n, s)
        name = run.rstrip("/").replace("/", "_")
        with open(os.path.join(outdir, name + ".tsv"), "w") as o:
            o.write("id\tborn\tpeak\tpeak_step\tseq\n")
            for i in sorted(recl, key=lambda i: -peak[i][0]):
                o.write(f"{i}\t{born[i]}\t{peak[i][0]}\t{peak[i][1]}\t{sp[i]}\n")
        mx = max(recl, key=lambda i: peak[i][0]) if recl else None
        print(f"{run}\t{len(sp)}\t{len(seqs)}\t{sum(1 for q in seqs if not lax[q])}\t{sum(1 for q in seqs if not st[q])}\t"
              f"{len(recl)}\t{strict_only}\t{rc / tot if tot else 0:.4f}\t{last_rc / last_tot if last_tot else 0:.4f}\t"
              f"{sum(1 for i in recl if peak[i][0] >= 20)}\t{peak[mx][0] if mx else 0}\t{mx}", flush=True)


if __name__ == "__main__":
    main()
