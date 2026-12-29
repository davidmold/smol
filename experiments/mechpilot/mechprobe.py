#!/usr/bin/env python3
"""Mechanism probe, one world (exploratory; README.md here).

usage: mechprobe.py WORLD_DIR SMOL_MECH OUT_PREFIX [--window W] [--cover C] [--cap N] [--seeds K]
                    [--upto STEP] [--knockout] [--det] [--split]

Per window of W steps: the productive (act, pas) pairs, by products made (exec.tsv if the world
has it, else copies.tsv). Pairs are taken in order of products until C of the window's products
are covered or N pairs are taken (--cap 0: no cap; with --cover 1 every productive pair); each is replayed K times with smol-mech under the world's own
run.conf (mutation off). Writes OUT_PREFIX.pairs.tsv, one row per (window, pair):

  window act pas n key stab codes_replay world_codes len_act len_pas keydist

- key: the pair's modal mechanism key over the K seeds (mechkey below); stab: seeds giving it
- keydist: every key the K seeds gave, as key=count joined by `;` (most common first), so a pair
  whose mechanism depends on the draws can be counted by its share of seeds
- with --knockout (smol-mech --knockout), the toggle part of the key lists only the pointers whose
  `^` changes the outcome (products and end) when suppressed; inert toggles are left out
- codes_replay: the modal (product kind, exec letters) list of the replay
- world_codes: from exec.tsv only: the in-world products of the pair in the window, as
  kind:IRWc:n joined by commas (kind A, P, A~ / P~ for a copy with 1-2 substitutions, or o)
And OUT_PREFIX.windows.tsv: window, total products, covered products, pairs taken (written last, so
its presence means the world is finished).

--split (for uncapped runs with many windows) writes two gzipped files instead of pairs.tsv, so what
belongs to a pair is stored once however many windows it is in:
  OUT_PREFIX.counts.tsv.gz  window act pas n world_codes
  OUT_PREFIX.mech.tsv.gz    act pas key stab codes_replay len_act len_pas keydist
With --det (needs --split; smol-mech --det) mech.tsv.gz also has:
  best exact nbest nexact soft
- best, exact: the pair's keys in the two deterministic replays (every `$` goes to its best match /
  only certain `$` matches succeed; `?` takes its likelier branch in both)
- nbest, nexact: seeds whose products and end are those of that deterministic replay
- soft: `sU,sS,qU,qS` summed over the seeds: uncertain `$` searches, how many succeeded, uncertain
  `?` tests, how many succeeded
"""
import collections, gzip, itertools, os, subprocess, sys, tempfile

world, smolmech, outp = sys.argv[1], sys.argv[2], sys.argv[3]
args = sys.argv[4:]
def opt(name, dflt, typ):
    return typ(args[args.index(name) + 1]) if name in args else dflt
WIN = opt("--window", 500_000, int)
COVER = opt("--cover", 0.95, float)
CAP = opt("--cap", 300, int)
K = opt("--seeds", 5, int)
UPTO = opt("--upto", 2_000_000, int)
KO = "--knockout" in args
DET = "--det" in args
SPLIT = "--split" in args
if DET and not SPLIT:
    sys.exit("--det needs --split")


def zopen(path):
    return gzip.open(path + ".gz", "rt") if os.path.exists(path + ".gz") else open(path)


has_exec = os.path.exists(os.path.join(world, "exec.tsv.gz")) or os.path.exists(os.path.join(world, "exec.tsv"))
src = "exec.tsv" if has_exec else "copies.tsv"
pairs = collections.defaultdict(collections.Counter)  # window -> (act, pas) -> products
wcodes = collections.defaultdict(collections.Counter)  # (window, act, pas) -> (product, IRWc) -> n
with zopen(os.path.join(world, src)) as f:
    for line in f:
        c = line.rstrip("\n").split("\t")
        step = int(c[0])
        if step > UPTO:
            continue
        w = (step - 1) // WIN  # copies are flushed at the end of each 1000-step interval
        if has_exec:
            n = int(c[8])
            wcodes[(w, c[1], c[2])][(c[3], "".join(c[4:8]))] += n
        else:
            n = int(c[4])
        pairs[w][(c[1], c[2])] += n

chosen, wrows = {}, []
for w in sorted(pairs):
    tot = sum(pairs[w].values())
    acc, sel = 0, []
    for pr, n in pairs[w].most_common():
        if acc >= COVER * tot or (CAP and len(sel) >= CAP):
            break
        sel.append((pr, n))
        acc += n
    chosen[w] = sel
    wrows.append((w, tot, acc, len(sel)))

need = {x for sel in chosen.values() for (pr, _) in sel for x in pr}
if has_exec:
    need |= {p for (w, a, b), cc in wcodes.items() if w in chosen for (p, _) in cc}
seqs = {}
with zopen(os.path.join(world, "species.tsv")) as f:
    for line in f:
        c = line.rstrip("\n").split("\t")
        if c[0] in need:
            seqs[c[0]] = c[4]

# replay every distinct pair once (K seeds)
uniq = sorted({pr for sel in chosen.values() for (pr, _) in sel})
def per_pass(ncopy, passes):
    if ncopy == 0:
        return "0"
    r = ncopy / max(passes, 1)
    return "1" if r < 1.5 else ("2" if r < 2.5 else "3+")


def mechkey(c, la, lp):
    """A reaction's mechanism key from a smol-mech row (first cut; see README)."""
    if c[2] != "ok":
        return "rolefail"
    _tag, _s, _r, _steps, end, prods, _codes, ipath, modes, ncopy, passes, tog, _ops, am, pm = c[:15]
    if KO and tog != "-":
        live = {x.split("=")[0] for x in c[15].split(",") if x.endswith("=diff")}
        tog = "".join(x for x in tog if x in live) or "-"
    mset = "+".join(m.split(":")[0] for m in modes.split(",")) if modes != "-" else "nocopy"
    rel = []
    for p in prods.split(","):
        if p in ("A", "P", "-"):
            rel.append(p)
        else:
            n = int(p[1:])
            rel.append("long" if n > max(la, lp) else "frag")
    rel = "".join(sorted(set(rel)))
    return f"I{ipath}|{mset}|pp{per_pass(int(ncopy), int(passes))}|tog{tog}|{rel}|{end}"


def kind(prod, a, b):
    if prod == a:
        return "A"
    if prod == b:
        return "P"
    q = seqs.get(prod)
    for k, ref in (("A~", seqs[a]), ("P~", seqs[b])):
        if q is not None and len(q) == len(ref) and 0 < sum(x != y for x, y in zip(q, ref)) <= 2:
            return k
    return "o"


def summary(c0, rs):
    """One pair's columns from its smol-mech rows."""
    a, b = c0.split("_")
    la, lp = len(seqs[a]), len(seqs[b])
    seeded, fixed = rs[:K], rs[K:]
    if len(seeded) != K or len(fixed) != (2 if DET else 0):
        sys.exit(f"smol-mech: {len(rs)} rows for pair {c0}")
    keys = collections.Counter(mechkey(c, la, lp) for c in seeded)
    key, stab = keys.most_common(1)[0]
    rc = collections.Counter(
        ",".join(f"{k}:{x}" for k, x in zip(c[5].split(","), c[6].split(","))) if c[2] == "ok" else "x"
        for c in seeded)
    kd = ";".join(f"{k}={m}" for k, m in keys.most_common())
    d = []
    if DET:
        assert [c[1] for c in fixed] == ["best", "exact"]
        d = [mechkey(c, la, lp) for c in fixed]
        d += [str(sum(f"{m}=same" in c[-1] for c in seeded)) for m in ("best", "exact")]
        soft = [[int(x) for x in c[-2].split(",")] for c in seeded if c[2] == "ok"]
        d.append(",".join(str(sum(x)) for x in zip(*soft)) if soft else "-")
    return key, str(stab), rc.most_common(1)[0][0], str(la), str(lp), kd, d


def replays():
    """Run smol-mech over the distinct pairs; yield (tag, summary) one pair at a time."""
    with tempfile.TemporaryFile("w+") as inp, tempfile.TemporaryFile("w+") as err:
        for a, b in uniq:
            inp.write(f"{a}_{b} {seqs[a]} {seqs[b]}\n")
        inp.flush()
        inp.seek(0)
        cmd = [smolmech, os.path.join(world, "run.conf"), "--seeds", str(K)]
        cmd += ["--knockout"] * KO + ["--det"] * DET
        pr = subprocess.Popen(cmd, stdin=inp, stdout=subprocess.PIPE, stderr=err, text=True)
        n = 0
        for tag, g in itertools.groupby((ln.rstrip("\n").split("\t") for ln in pr.stdout), key=lambda c: c[0]):
            n += 1
            yield tag, summary(tag, list(g))
        if pr.wait() != 0 or n != len(uniq):
            err.seek(0)
            sys.exit(f"smol-mech failed ({n} of {len(uniq)} pairs): {err.read()}")


def world_codes(w, a, b):
    if not has_exec:
        return "-"
    agg = collections.Counter()
    for (prod, code), m in wcodes[(w, a, b)].items():
        agg[(kind(prod, a, b), code)] += m
    return ",".join(f"{k}:{code}:{m}" for (k, code), m in agg.most_common())


if SPLIT:
    with gzip.open(outp + ".counts.tsv.gz", "wt", compresslevel=6) as out:
        out.write("window\tact\tpas\tn\tworld_codes\n")
        for w, sel in chosen.items():
            for (a, b), n in sel:
                out.write(f"{w}\t{a}\t{b}\t{n}\t{world_codes(w, a, b)}\n")
    wcodes.clear()
    with gzip.open(outp + ".mech.tsv.gz", "wt", compresslevel=6) as out:
        out.write("act\tpas\tkey\tstab\tcodes_replay\tlen_act\tlen_pas\tkeydist"
                  + ("\tbest\texact\tnbest\tnexact\tsoft" if DET else "") + "\n")
        for tag, (key, stab, codes_r, la, lp, kd, d) in replays():
            out.write("\t".join(tag.split("_") + [key, stab, codes_r, la, lp, kd] + d) + "\n")
else:
    info = dict(replays())
    with open(outp + ".pairs.tsv", "w") as out:
        out.write("window\tact\tpas\tn\tkey\tstab\tcodes_replay\tworld_codes\tlen_act\tlen_pas\tkeydist\n")
        for w, sel in chosen.items():
            for (a, b), n in sel:
                key, stab, codes_r, la, lp, kd, _ = info[f"{a}_{b}"]
                out.write(f"{w}\t{a}\t{b}\t{n}\t{key}\t{stab}\t{codes_r}\t{world_codes(w, a, b)}\t{la}\t{lp}\t{kd}\n")
with open(outp + ".windows.tsv", "w") as out:
    out.write("window\ttotal\tcovered\tpairs\n")
    for r in wrows:
        out.write("\t".join(map(str, r)) + "\n")
print(f"done {world} windows={len(wrows)} pairs={len(uniq)}")
