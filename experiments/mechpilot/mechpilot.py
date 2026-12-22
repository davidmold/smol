#!/usr/bin/env python3
"""Mechanism-signature pilot (exploratory, 22 Dec 2026). Not a spec'd tool.

For one world: take the productive (act, pas) pairs that make most products in a few windows
(copies.tsv), replay each in vitro with smol-react --steptrace under the world's POINTERS for K
seeds, and reduce each trace to a mechanism signature. Prints per-window signature shares.

usage: mechpilot.py WORLD_DIR SMOL_REACT POINTERS [K]
"""
import gzip, subprocess, sys, collections, tempfile, os

world, react, pointers = sys.argv[1], sys.argv[2], sys.argv[3]
K = int(sys.argv[4]) if len(sys.argv) > 4 else 5
WINDOWS = [(2_000_000, 2_500_000), (4_000_000, 4_500_000), (6_000_000, 6_500_000),
           (8_000_000, 8_500_000), (9_500_000, 10_000_001)]
COVER, CAP = 0.80, 25

# products per (act, pas) per window, and which product ids
win_pairs = [collections.Counter() for _ in WINDOWS]
win_total = [0] * len(WINDOWS)
with gzip.open(os.path.join(world, "copies.tsv.gz"), "rt") as f:
    for line in f:
        c = line.split("\t")
        step = int(c[0])
        for i, (a, b) in enumerate(WINDOWS):
            if a <= step < b:
                n = int(c[4])
                win_pairs[i][(c[1], c[2])] += n
                win_total[i] += n
chosen = []
for i in range(len(WINDOWS)):
    acc, sel = 0, []
    for pr, n in win_pairs[i].most_common():
        if acc >= COVER * win_total[i] or len(sel) >= CAP:
            break
        sel.append((pr, n)); acc += n
    chosen.append((sel, acc, win_total[i]))
need = {x for sel, _, _ in chosen for (pr, _) in sel for x in pr}
seqs = {}
with gzip.open(os.path.join(world, "species.tsv.gz"), "rt") as f:
    for line in f:
        c = line.rstrip("\n").split("\t")
        if c[0] in need:
            seqs[c[0]] = c[4]


def trace(act, pas, seed):
    """Run smol-react on the pair; return the parsed block where act is active."""
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as t:
        t.write(f"R {act} {seqs[act]}\n")
        if pas != act:
            t.write(f"R {pas} {seqs[pas]}\n")
        name = t.name
    out = subprocess.run([react, name, "3000", "--steptrace", "--pointers", pointers, "--seed", str(seed)],
                         capture_output=True, text=True, timeout=60).stdout
    os.unlink(name)
    blocks, cur = [], None
    for line in out.splitlines():
        if line.startswith("PAIR "):
            cur = {"hdr": line.split(), "T": [], "PROD": [], "END": None}
            blocks.append(cur)
        elif cur is None:
            continue
        elif line.startswith("T "):
            cur["T"].append(line.split())
        elif line.startswith("PROD "):
            cur["PROD"].append(line.split()[1])
        elif line.startswith("END "):
            cur["END"] = line
    # the block whose active (act=NAME in the PAIR header) is the logged active, partner the logged passive
    for b in blocks:
        h = b["hdr"]
        if h[-1] == f"act={act}" and {h[1], h[2]} == {act, pas} and (act == pas) == (h[1] == h[2]):
            return b
    return None


def signature(b, act, pas):
    T = b["T"]
    if not T:
        return ("nobind",), {}
    # I path: strand sides I runs on, collapsed (1 = active's own, 0 = passive)
    ipath = []
    copymodes = collections.Counter()
    toggled = set()
    passes = 0
    ops = collections.Counter()
    prev = None
    for row in T:
        op = row[2]
        side = [int(row[3]), int(row[5]), int(row[7]), int(row[9])]
        pos = [int(row[4]), int(row[6]), int(row[8]), int(row[10])]
        if not ipath or ipath[-1] != side[0]:
            ipath.append(side[0])
        ops[op] += 1
        if op == "=":
            copymodes[f"R{side[1]}W{side[2]}"] += 1
        if prev is not None:
            ps, pp = prev
            for k, nm in enumerate("IRWF"):
                if side[k] != ps[k] and k != 0:
                    toggled.add(nm)
            if side[0] == ps[0] and pos[0] < pp[0]:
                passes += 1
        prev = (side, pos)
    seq_a, seq_p = seqs[act], seqs[pas]
    kinds = []
    for pid in b["PROD"]:
        kinds.append("A" if pid == act else ("P" if pid == pas else "new"))
    end = b["END"].split()[2] if b["END"] else "?"
    ncopy = ops["="]
    # coarse bins so that trimming or a few extra symbols do not make a new mechanism
    pb = "0" if passes == 0 else ("1" if passes == 1 else "loop")
    sig = ("I" + "".join(map(str, ipath)),
           "+".join(sorted(copymodes)) or "nocopy",
           "tog" + "".join(sorted(toggled)) if toggled else "notog",
           "pass" + pb,
           "prod:" + (",".join(sorted(set(kinds))) or "none"),
           end)
    detail = {"steps": len(T), "copies": ncopy, "passes": passes,
              "per_pass": round(ncopy / max(passes, 1), 1), "ops": dict(ops)}
    return sig, detail


for wi, (sel, acc, tot) in enumerate(chosen):
    a, b_ = WINDOWS[wi]
    print(f"\n== window {a/1e6:.1f}-{min(b_,10_000_000)/1e6:.1f}M: {len(sel)} pairs cover {acc}/{tot} products ({acc/max(tot,1):.0%})")
    share = collections.Counter()
    for (act, pas), n in sel:
        sigs = collections.Counter()
        det = None
        for s in range(1, K + 1):
            bl = trace(act, pas, s)
            if bl is None:
                sigs[("noblock",)] += 1
                continue
            sg, d = signature(bl, act, pas)
            sigs[sg] += 1
            det = det or d
        top, cnt = sigs.most_common(1)[0]
        share[top] += n
        role = "self" if act == pas else "pair"
        print(f"  {act:>8} {pas:>8} {role} n={n:6d} len={len(seqs[act])}/{len(seqs[pas])} "
              f"sig={'|'.join(top)} ({cnt}/{K}, {len(sigs)} sigs) {det and {k: det[k] for k in ('steps','copies','passes','per_pass')}}")
    print("  -- signature shares (products, modal signature per pair):")
    for sg, n in share.most_common():
        print(f"     {n/acc:6.1%}  {'|'.join(sg)}")
