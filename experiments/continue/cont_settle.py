#!/usr/bin/env python3
"""cont_settle.py [--fast] [--checkpoints RUNDIR...]

Settles the Findings 39 continuation questions using cont_small_scans.json + local smol/smol-react:
  1. Executes --steptrace on early vs late top processive replicators to extract the executed
     opcode cycle, unexecuted fraction, P(bind), and copies/5000 steps.
  2. Compares global Levenshtein vs local containment distance & executed-opcode distance on
     early->late trajectories (testing why global Levenshtein false-alarms on lengthening).
  3. Runs pairwise smol-react (early vs late) and 50:50 competitions (mutation off & on,
     30k steps) for every persisting processive continuation, plus 129-mer vs 16-mer.
  4. Summarizes the 3 runs where the processive state was lost.

Optional --checkpoints RUNDIR... mode runs a full-checkpoint functional-mode & containment-novelty
scan (intended for aida where the full checkpoint_*.txt.gz directories live).
"""
import argparse, collections, concurrent.futures, gzip, json, os, random, re, shutil, statistics, subprocess, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SMOL = ROOT / "target/release/smol"
REACT = ROOT / "target/release/smol-react"
SCANS = ROOT / "experiments/continue/cont_small_scans.json"
OUT_TXT = ROOT / "experiments/continue/cont_settle_results.txt"
OUT_JSON = ROOT / "experiments/continue/cont_settle_results.json"
OPS = set("$%^?}>=")


def op_skeleton(seq: str) -> str:
    return "".join(c for c in seq if c in OPS)


def lcs_len(a: str, b: str) -> int:
    """Longest common substring length (for containment similarity)."""
    if not a or not b:
        return 0
    if len(a) < len(b):
        a, b = b, a
    prev = [0] * (len(b) + 1)
    best = 0
    for ca in a:
        cur = [0] * (len(b) + 1)
        for j, cb in enumerate(b, 1):
            if ca == cb:
                v = prev[j - 1] + 1
                cur[j] = v
                if v > best:
                    best = v
        prev = cur
    return best


def norm_lev(a: str, b: str) -> float:
    if a == b:
        return 0.0
    la, lb = len(a), len(b)
    if not la or not lb:
        return 1.0
    prev = list(range(lb + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * lb
        for j, cb in enumerate(b, 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
        prev = cur
    return prev[lb] / max(la, lb)


def sw_containment(a: str, b: str) -> float:
    """Containment distance 1 - LCS / min(len(a), len(b)) on raw seq and on opcode skeleton."""
    if not a or not b:
        return 1.0
    return 1.0 - lcs_len(a, b) / min(len(a), len(b))


def probe_self(seq: str, maxsteps: int = 5000) -> dict:
    """Self-reaction throughput + executed-opcode cycle via --steptrace."""
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R x {seq}\n")
        fn = f.name
    try:
        out = subprocess.run([str(REACT), fn, str(maxsteps), "--self"], capture_output=True, text=True, check=True).stdout
        pbind, steps, exact, other = 0.0, 0, 0, 0
        for line in out.splitlines():
            m = re.match(r"^x\s+initiates with x\s+P\(bind\)=([0-9.]+)\s+.*steps=(\d+)", line)
            if m:
                pbind, steps = float(m.group(1)), int(m.group(2))
            elif "-> product x " in line:
                exact += 1
            elif "-> product " in line:
                other += 1
        # Steptrace over 1500 steps to extract executed positions and steady-state opcode loop
        tr = subprocess.run([str(REACT), fn, "1500", "--self", "--steptrace"], capture_output=True, text=True, check=True).stdout
        visited_pos = set()
        exec_ops = []
        bind_pos = None
        copy_ops = 0
        # Track steady-state cycle between 2nd and 3rd '%' cleave opcodes
        cleave_indices = []
        for line in tr.splitlines():
            if not line.startswith("T "):
                continue
            p = line.split()
            ch = p[2]
            ip_side, ip_pos = int(p[3]), int(p[4])
            if bind_pos is None:
                bind_pos = ip_pos
            if ip_side == 1 and ip_pos < len(seq):
                visited_pos.add(ip_pos)
            if ch in OPS:
                if ch == "=":
                    copy_ops += 1
                if ch == "%":
                    cleave_indices.append(len(exec_ops))
                exec_ops.append(ch)
        if len(cleave_indices) >= 3:
            cycle_ops = "".join(exec_ops[cleave_indices[1]:cleave_indices[2]])
        elif len(cleave_indices) >= 2:
            cycle_ops = "".join(exec_ops[cleave_indices[0]:cleave_indices[1]])
        else:
            cycle_ops = "".join(exec_ops[:40])
        # Unique opcode loop collapsed: run-length of '=', then collapse repeated copy-loop motifs
        cycle_compact = re.sub(r"=+", "=+", cycle_ops)
        cycle_grammar = re.sub(r"(?:=\+\??>|\?=\+>){2,}", "[LOOP]", cycle_compact)
        cycle_grammar = re.sub(r"(?:\$=+\??>){2,}", "[LOOP]", cycle_grammar)
        cycle_grammar = re.sub(r"\?{2,}", "?+", cycle_grammar)
        return {
            "len": len(seq),
            "nops": len(op_skeleton(seq)),
            "opfrac": len(op_skeleton(seq)) / max(1, len(seq)),
            "pbind": pbind,
            "steps": steps,
            "exact": exact,
            "other": other,
            "steps_per_copy": steps / exact if exact else None,
            "bind_pos": bind_pos,
            "visited_frac": len(visited_pos) / max(1, len(seq)),
            "cycle_ops": cycle_ops,
            "cycle_compact": cycle_compact,
            "cycle_grammar": cycle_grammar,
        }
    finally:
        os.unlink(fn)


def probe_pair(seq_a: str, seq_b: str, maxsteps: int = 5000) -> dict:
    """React A vs B in both initiation directions."""
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R A {seq_a}\nR B {seq_b}\n")
        fn = f.name
    try:
        out = subprocess.run([str(REACT), fn, str(maxsteps)], capture_output=True, text=True, check=True).stdout
        res = {}
        cur = None
        for line in out.splitlines():
            m = re.match(r"^(A|B)\s+initiates with (A|B)\s+P\(bind\)=([0-9.]+)\s+copier=(A|B)\s+copied=(A|B)\s+steps=(\d+)", line)
            if m:
                k = f"{m.group(1)}->{m.group(2)}"
                cur = k
                res[k] = {"pbind": float(m.group(3)), "copier": m.group(4), "steps": int(m.group(6)),
                          "made_A": 0, "made_B": 0, "made_other": 0}
            elif cur and "-> product " in line:
                if "-> product A " in line:
                    res[cur]["made_A"] += 1
                elif "-> product B " in line:
                    res[cur]["made_B"] += 1
                else:
                    res[cur]["made_other"] += 1
        return res
    finally:
        os.unlink(fn)


def run_one_contest(args):
    label, seq_a, seq_b, mutate, seed, nsteps = args
    rng = random.Random(seed)
    gx, gy = 125, 100
    cells = [(x, y) for x in range(gx) for y in range(gy)]
    rng.shuffle(cells)
    a_cells = cells[:1000]
    b_cells = cells[1000:2000]
    conf = [
        f"GRIDX {gx}", f"GRIDY {gy}", "DECAY 0.0005", f"MUTATE {mutate}",
        f"RANDSEED {seed}", f"NSTEPS {nsteps}",
        f"POPDYEVERY {nsteps}", "SNAPEVERY 10000000", "COPYEVERY 10000000",
        "CKPTEVERY 10000000", "SPECIESFORGET 1",
        f"AGENT {seq_a} 1000 Q",
    ] + [f"GRIDPOS {x} {y}" for x, y in a_cells] + [
        f"AGENT {seq_b} 1000 Q",
    ] + [f"GRIDPOS {x} {y}" for x, y in b_cells]

    tmp = tempfile.mkdtemp(prefix="cont_cmp_")
    try:
        p = Path(tmp)
        (p / "run.conf").write_text("\n".join(conf) + "\n")
        subprocess.run([str(SMOL), "run", "run.conf"], cwd=tmp, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        # Species 1 = A (early), Species 2 = B (late)
        # With mutation on, assign molecules at end by sequence similarity (or exact id when mut=0)
        sp_seq = {}
        for line in (p / "species.tsv").read_text().splitlines():
            parts = line.split("\t")
            if len(parts) >= 5:
                sp_seq[int(parts[0])] = parts[4]
        counts = collections.Counter()
        last_step = -1
        for line in (p / "popdy001.dat").read_text().splitlines():
            parts = line.split(",")
            if len(parts) == 3:
                st, sp, n = int(parts[0]), int(parts[1]), int(parts[2])
                if st > last_step:
                    counts.clear()
                    last_step = st
                if st == last_step:
                    counts[sp] = n
        tot = sum(counts.values())
        if tot == 0:
            return (label, mutate, seed, {"tot": 0, "share_B": None, "share_A": None, "medlen": 0})
        if mutate == 0.0:
            na, nb = counts.get(1, 0), counts.get(2, 0)
            denom = na + nb
            share_b = nb / denom if denom else None
            share_a = na / denom if denom else None
        else:
            import difflib
            na = nb = 0
            for sp, n in counts.items():
                s = sp_seq.get(sp, "")
                if sp == 1:
                    na += n
                elif sp == 2:
                    nb += n
                else:
                    ra = difflib.SequenceMatcher(None, s, seq_a, autojunk=False).quick_ratio()
                    rb = difflib.SequenceMatcher(None, s, seq_b, autojunk=False).quick_ratio()
                    if rb > ra:
                        nb += n
                    elif ra > rb:
                        na += n
            denom = na + nb
            share_b = nb / denom if denom else None
            share_a = na / denom if denom else None
        lens = sorted((len(sp_seq.get(sp, "")), n) for sp, n in counts.items())
        acc = 0
        medlen = 0
        for L, n in lens:
            acc += n
            if acc >= tot / 2:
                medlen = L
                break
        return (label, mutate, seed, {"tot": tot, "share_B": share_b, "share_A": share_a, "medlen": medlen, "step": last_step})
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def run_local_settlement(fast: bool = False):
    D = json.load(open(SCANS))
    lines = []
    def log(s=""):
        print(s)
        lines.append(s)

    log("========================================================================")
    log("FINDINGS 39 SETTLEMENT: LENGTHENING, 16-MER SWEEP, LOSS, & NOVELTY METRIC")
    log("========================================================================")

    # 1. Extract early & late top self-copiers for all 12 runs and probe them
    pairs = {}
    all_info = {}
    log("\n## 1. Self-reaction & executed-opcode comparison (early ~11.4M vs late ~20.2M)\n")
    log(f"{'run':18} {'phase':5} {'step':>5} {'len':>4} {'op%':>4} {'vis%':>4} {'bind@':>5} {'Pbind':>5} {'ex5k':>4} {'stp/c':>5}  cycle_compact")
    for name, v in sorted(D.items()):
        rows = v["rows"]
        first_sc = next((r for r in rows if r.get("new_selfcopiers") and any(x[2] for x in r["new_selfcopiers"])), None)
        last_sc = next((r for r in reversed(rows) if r.get("new_selfcopiers") and any(x[2] for x in r["new_selfcopiers"])), None)
        info = {"start_len": rows[0]["median_len"], "end_len": rows[-1]["median_len"],
                "proc_first": rows[1]["proc_share"], "proc_last": rows[-1]["proc_share"],
                "processive_lost": v["processive_lost"]}
        for tag, r in [("early", first_sc), ("late", last_sc)]:
            if not r:
                continue
            sc = next(x for x in r["new_selfcopiers"] if x[2])
            seq = sc[0]
            pr = probe_self(seq)
            pr["step"] = r["step"]
            pr["seq"] = seq
            pr["count"] = sc[1]
            info[tag] = pr
            spc = f"{pr['steps_per_copy']:.0f}" if pr["steps_per_copy"] else "-"
            bp = str(pr["bind_pos"]) if pr["bind_pos"] is not None else "-"
            log(f"{name:18} {tag:5} {r['step']/1e6:5.1f} {pr['len']:4d} {100*pr['opfrac']:4.0f} {100*pr['visited_frac']:4.0f} {bp:>5} {pr['pbind']:5.2f} {pr['exact']:4d} {spc:>5}  {pr['cycle_grammar'][:38]}")
        all_info[name] = info
        if "early" in info and "late" in info and not v["processive_lost"] and info["late"]["step"] > info["early"]["step"]:
            pairs[name] = (info["early"]["seq"], info["late"]["seq"])

    # 2. Why global Levenshtein false-alarmed vs local containment & executed-cycle grammar distance
    log("\n## 2. Distance metric comparison (early -> late top self-copier per persisting run)\n")
    log(f"{'run':18} {'len_E->L':>9} {'globLev':>8} {'rawCont':>8} {'opCont':>8} {'gramLev':>8}  verdict")
    metric_rows = {}
    for name, (sa, sb) in sorted(pairs.items()):
        gl = norm_lev(sa, sb)
        rc = sw_containment(sa, sb)
        oc = sw_containment(op_skeleton(sa), op_skeleton(sb))
        ca, cb = all_info[name]["early"]["cycle_grammar"], all_info[name]["late"]["cycle_grammar"]
        cl = norm_lev(ca, cb)
        verd = "SAME_PROG" if cl <= 0.35 else "NEW_PROG"
        metric_rows[name] = {"glob_lev": gl, "raw_cont": rc, "op_cont": oc, "gram_lev": cl, "verdict": verd}
        log(f"{name:18} {len(sa):3d}->{len(sb):<3d}  {gl:8.3f} {rc:8.3f} {oc:8.3f} {cl:8.3f}  {verd}")

    # Cross-check: sensitivity against an unrelated processive family (E1 from big classic)
    E1 = "$>B$^>B$R$OG^B>C%TB$=E===?>ZNCOOO^H$$D$D>>"
    W26 = "Q>BO^$O%H>C$===?O>A$$T$TQ>"
    e1_pr, w26_pr = probe_self(E1), probe_self(W26)
    log(f"\n   [Sensitivity check] W26 vs E1 (two unrelated processive families):")
    log(f"     W26 grammar: {w26_pr['cycle_grammar']}  |  E1 grammar: {e1_pr['cycle_grammar']}")
    log(f"     globLev={norm_lev(W26, E1):.3f}  rawCont={sw_containment(W26, E1):.3f}  opCont={sw_containment(op_skeleton(W26), op_skeleton(E1)):.3f}  gramLev={norm_lev(w26_pr['cycle_grammar'], e1_pr['cycle_grammar']):.3f}")

    # Also test specificity on consecutive 1M-lag pairs within each persisting run's scan history
    log("\n   [Rolling 1M-lag specificity across scan history (top self-copiers)]:")
    for name in sorted(pairs):
        rows = D[name]["rows"]
        by_step = {r["step"]: next((x[0] for x in (r.get("new_selfcopiers") or []) if x[2]), None) for r in rows}
        gls, rcs, ocs = [], [], []
        for st, s_now in sorted(by_step.items()):
            s_prev = by_step.get(st - 1000000)
            if s_now and s_prev:
                gls.append(norm_lev(s_prev, s_now))
                rcs.append(sw_containment(s_prev, s_now))
                ocs.append(sw_containment(op_skeleton(s_prev), op_skeleton(s_now)))
        if gls:
            log(f"     {name:18} n={len(gls):2d}  med globLev={statistics.median(gls):.2f} (>{0.3}:{sum(x>0.3 for x in gls):2d})  "
                f"med rawCont={statistics.median(rcs):.2f}  med opCont={statistics.median(ocs):.2f}")

    # 3. Pairwise probe: early (A) vs late (B)
    log("\n## 3. Pairwise probe: early (A) vs late (B) + cross-family (long vs 16-mer)\n")
    seq_16 = all_info["clustered_rep35_r2"]["late"]["seq"]
    contest_pairs = dict(pairs)
    contest_pairs["X_rep18r1_vs_16"] = (all_info["base_rep18_r1"]["late"]["seq"], seq_16)
    contest_pairs["X_rep3r4_vs_16"] = (all_info["base_rep3_r4"]["late"]["seq"], seq_16)
    contest_pairs["X_r35r4_vs_16"] = (all_info["clustered_rep35_r4"]["late"]["seq"], seq_16)

    probe_pairs = {}
    log(f"{'contest (A vs B)':18} {'A->B: P,copier,mA/mB/oth':30} {'B->A: P,copier,mA/mB/oth':30}")
    for label, (sa, sb) in sorted(contest_pairs.items()):
        pr = probe_pair(sa, sb)
        probe_pairs[label] = pr
        ab = pr.get("A->B", {})
        ba = pr.get("B->A", {})
        s1 = f"P={ab.get('pbind',0):.2f} {ab.get('copier','-')} {ab.get('made_A',0)}/{ab.get('made_B',0)}/{ab.get('made_other',0)}"
        s2 = f"P={ba.get('pbind',0):.2f} {ba.get('copier','-')} {ba.get('made_A',0)}/{ba.get('made_B',0)}/{ba.get('made_other',0)}"
        log(f"{label:18} {s1:30} {s2:30}")

    # 4. 50:50 Fresh-world competitions (mutation off & mutation on)
    nseeds_m0 = 3 if fast else 5
    nseeds_m1 = 2 if fast else 3
    nsteps = 20000 if fast else 30000
    jobs = []
    for label, (sa, sb) in sorted(contest_pairs.items()):
        for s in range(1, nseeds_m0 + 1):
            jobs.append((label, sa, sb, 0.0, 7000 + s, nsteps))
        for s in range(1, nseeds_m1 + 1):
            jobs.append((label, sa, sb, 0.0002, 8000 + s, nsteps))

    log(f"\n## 4. 50:50 Competitions ({len(jobs)} runs, {nsteps} steps, 1000 A vs 1000 B)\n")
    results = collections.defaultdict(lambda: {0.0: [], 0.0002: []})
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 4)) as ex:
        for label, mut, seed, r in ex.map(run_one_contest, jobs):
            results[label][mut].append(r)

    log(f"{'contest (A vs B)':18} {'len A->B':>9} {'mut=0 B_share (med, range)':>28} {'mut=2e-4 B_share (med, endLen)':>32}")
    contest_summary = {}
    for label, (sa, sb) in sorted(contest_pairs.items()):
        r0 = [x["share_B"] for x in results[label][0.0] if x["share_B"] is not None]
        r1 = [x["share_B"] for x in results[label][0.0002] if x["share_B"] is not None]
        ml1 = [x["medlen"] for x in results[label][0.0002] if x["tot"] > 0]
        s0 = f"{statistics.median(r0):.3f} [{min(r0):.2f}-{max(r0):.2f}] (n={len(r0)})" if r0 else "extinct"
        s1 = f"{statistics.median(r1):.3f} (L={statistics.median(ml1):.0f}, n={len(r1)})" if r1 else "extinct"
        log(f"{label:18} {len(sa):3d}->{len(sb):<3d}  {s0:>28} {s1:>32}")
        contest_summary[label] = {"m0": r0, "m1": r1, "m1_medlen": ml1}

    # 5. Summary of the 3 lost runs + 1 declining run
    log("\n## 5. Trajectory of the 3 'processive lost' runs + declining base_rep3_r3\n")
    for name in ("base_rep18_r2", "base_rep3_r1", "base_rep3_r2", "base_rep3_r3"):
        rows = D[name]["rows"]
        pts = [f"{r['step']/1e6:.1f}M:p={r['proc_share'] if r['proc_share'] is not None else '-'},L={r['median_len']}"
               for r in rows[::5]]
        log(f"  {name:14}: " + " | ".join(pts))

    OUT_TXT.write_text("\n".join(lines) + "\n")
    json.dump({"info": all_info, "metrics": metric_rows, "probes": probe_pairs, "contests": contest_summary},
              open(OUT_JSON, "w"), indent=2)
    log(f"\nSaved to {OUT_TXT.relative_to(ROOT)} and {OUT_JSON.relative_to(ROOT)}")


def run_checkpoints_mode(rundirs: list[str]):
    """Full-checkpoint functional-mode & local-containment scan (for running on aida)."""
    for rd in rundirs:
        p = Path(rd)
        ckpts = sorted(
            (int(re.search(r"checkpoint_(\d+)\.txt\.gz", f.name).group(1)), f)
            for f in p.glob("checkpoint_*.txt.gz")
        )
        if not ckpts:
            print(f"{rd}: no checkpoints")
            continue
        print(f"=== {p.name}: {len(ckpts)} checkpoints ({ckpts[0][0]/1e6:.1f}M -> {ckpts[-1][0]/1e6:.1f}M) ===")
        pops = {}
        for step, cf in ckpts[::5]:  # every 1M if checkpoints are every 200k
            L = gzip.open(cf, "rt").read().splitlines()
            nconf = int(L[4].split()[1])
            i = 5 + nconf
            nm = int(L[i + 2].split()[1])
            c = collections.Counter()
            for l in L[i + 3:i + 3 + nm]:
                c[l.split()[4].replace(".", "")] += 1
            pops[step] = c
        prev_ops = None
        for step, c in sorted(pops.items()):
            tot = sum(c.values())
            rng = random.Random(step)
            seqs, weights = zip(*c.items())
            samp = rng.choices(seqs, weights=weights, k=min(200, tot))
            # Classify sample into functional modes via smol-react --self (cached per unique seq)
            uniq = list(set(samp))
            with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
                for idx, s in enumerate(uniq):
                    f.write(f"R s{idx} {s}\n")
                fn = f.name
            out = subprocess.run([str(REACT), fn, "5000", "--self"], capture_output=True, text=True, check=True).stdout
            os.unlink(fn)
            exact_cnt = collections.Counter()
            cur = None
            for line in out.splitlines():
                m = re.match(r"^(s\d+)\s+initiates with ", line)
                if m:
                    cur = m.group(1)
                elif cur and f"-> product {cur} " in line:
                    exact_cnt[cur] += 1
            mode = collections.Counter()
            for s in samp:
                idx = f"s{uniq.index(s)}"
                ex = exact_cnt[idx]
                mode["proc(>=3)" if ex >= 3 else ("1-copy" if ex >= 1 else "non-self")] += 1
            # Containment novelty vs previous sampled checkpoint using top 100 opcode skeletons
            cur_ops = [op_skeleton(s) for s, _ in c.most_common(100)]
            if prev_ops:
                nov = sum(1 for s in samp if min(sw_containment(op_skeleton(s), r) for r in prev_ops) > 0.35) / len(samp)
            else:
                nov = float("nan")
            prev_ops = cur_ops
            lens = sorted(len(s) for s in samp)
            print(f"  {step/1e6:5.1f}M N={tot:6d} medL={lens[len(lens)//2]:3d} "
                  f"proc={mode['proc(>=3)']/len(samp):.2f} 1cp={mode['1-copy']/len(samp):.2f} non={mode['non-self']/len(samp):.2f} "
                  f"opContNov={nov:.2f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true", help="Fewer seeds / 20k steps for quick check")
    ap.add_argument("--checkpoints", nargs="+", help="Run full-checkpoint mode on aida run directories")
    args = ap.parse_args()
    if args.checkpoints:
        run_checkpoints_mode(args.checkpoints)
    else:
        run_local_settlement(fast=args.fast)
