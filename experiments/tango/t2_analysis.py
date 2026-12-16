#!/usr/bin/env python3
"""Two to Tango T2 batch 1: death analysis and surviving-world analysis (no new runs).

    t2_analysis.py nulls ROOT OUT      neutral-drift nulls for the surviving worlds (point mutation)
    t2_analysis.py run   ROOT OUT      extract, react, report (writes OUT/*.tsv, OUT/report.txt)

ROOT is the batch directory (<I.R.W.F.>_WORLD<1|3>_RND<nn>/). Scope: the 16 conditions where T1
found the seed viable (I in {1,2}, R in {0,2}, W in {1,2}, F in {1,2}); the 65 others die at once.
Ends with "done". Env: REACT (smol-react, tag tango-v1 build), TOOLS (lang_readouts.py, families.py,
neutral_null.py), JOBS (12), PY (python for the nulls), NULLGZ (1: gzip each null's popdy001.dat and
species.tsv once it is done; 0: leave them plain), MINFREE_GB (100) and SPACE_POLL (300 s): the
free-space guard (15 Dec 2026, after aida's root filled): nulls and run wait, logging "LOW SPACE"
and then "SPACE OK" with a time, until OUT's filesystem has MINFREE_GB plus the step's estimated
need free.

Definitions (fixed before looking at results; mine unless noted):
- Self-copy (a species can copy itself): T1's viability rule (screen.py): smol-react --self
  --pointers COND, seeds 1-20, MAXSTEPS 20000, mutation off; a seed passes if P(bind) > 0, the
  reaction ends, an exact copy is made and >= 3 exact molecules come out; viable = >= 15 of 20.
- Reaction classes (2021 definitions, as experiments/published/oe_classify.py, i.e. Stepney &
  Hickinbotham's Rstringmol reaction_type.R): each observed (active species, passive species)
  pair is reacted in vitro under the world's POINTERS (smol-react, MAXSTEPS 1001 as their
  runReactionFP, mutation off), seeds 1..NSEED (5), both directions per seed. Repl1/Repl2: copies of
  act/pas among {final act, final pas, ALL products} exceed the inputs (1; 2 if act == pas); no
  replication if P(bind) = 0. act == pas: "self" if it replicates. act != pas, with the flip
  reaction (pas initiating): Parasite = (Repl2 and not (Repl1 or flip.Repl2)) or (Repl1 and not
  (Repl2 or flip.Repl1)); Mutual = (Repl1 or Repl2) and (Repl2 or flip.Repl1) and (Repl1 or
  flip.Repl2); Hypercycle = Mutual and neither self-replicates (same seed). Each seed classifies
  the pair; the pair's products are split over classes by the share of seeds. Classes: self,
  parasitic, mutual (incl. hypercycle; hypercycle also separately), otherrep, nonrep.
  Changed 14 Dec 2026 after Gemini's review: was seed 1 only, the first product only, and Mutual
  did not require the observed reaction to replicate; shares were over all products (so they summed
  to the coverage), now over the classified products (coverage reported).
  Deviation: the 2021 papers weight every observed reaction at a record point; copies.tsv logs
  only reactions that released a product, so shares are over productive reactions, weighted by
  products. Per window, pairs are classified in descending product count until 95% of products
  or 300 pairs (coverage reported).
- Death windows: P = the world's population maximum over the last 200k steps before extinction
  (whole life if shorter; popdy every 1000 steps); t_peak its last step; t_up50 the first sample
  after the last sample below 0.5 P in the 200k before t_peak (None if there is none); t50 / t20
  the last steps with population >= 0.5 P / 0.2 P. Reaction classes over the 5,000 steps up to each
  point; the non-copier share over the commonest species at the point (to 90% of molecules or 500
  species; coverage reported). "Rose by the peak": share at t_peak >= share at t_up50 + 0.10;
  "rose by t50": the same at t50. Parasitic reactions are reported split by family (normalised
  edit distance between the pair > 0.25: cross-family, else same-family), neither labelled as the
  real one: a truncated host fragment can fall on either side of 0.25.
- Boom control (David, 14 Dec 2026; revised the same day after Gemini's review): a boom is a
  population maximum over +-50k steps, >= 500 molecules, confirmed (50k of data after it; an
  extinct world counts as 0 molecules for 50k after extinction), risen from below half of it within
  200k (so t_up50 exists). Fatal and survived: see the changes of 15 Dec below. The same rose-by-the-peak test on both, overall, for first booms,
  and stratified by condition x peak size (Cochran-Mantel-Haenszel); trajectories at -40k..+40k
  steps around the peak, drawn only at offsets where >= 80% of the group's booms have a value.
  The death analysis keeps its own peak (the maximum over the last 200k steps), which is usually
  but not always the fatal boom.
- Surviving worlds: 20 windows of 100k steps; reaction classes over the last 10k steps of each
  window; length distribution of molecules every 20k steps; novelty = L2's readout (a) a_all
  (lang_readouts.py: A_w species >= 1% and >= 20 molecules at a sample, new families at 0.25,
  summed over windows 15-19) against the world's neutral null (neutral_null.py --placed --lang
  1010 --rpoint 0.0002, start 1.4M, calibration 100k: the point-mutation null of 13 Dec 2026);
  regime (changed 14 Dec 2026): replicator if >= 50% of the late abundant molecules belong to
  species that self-copy (T1's rule; was: the single most abundant species self-copies, as L2's
  classify.py); else network if the exact-copy share of births >= 0.5 and >= 50% of copies of
  abundant species are made by an abundant species of another family; else collapsed; late window
  1.5M-2M. Copy networks: net_family.py (families at 0.25, exact copies only, single time points
  1.5M, 1.75M, 2M; median over the three).
- Duplicate worlds: a world whose popdy001.dat is byte-identical to the matched world (same layout
  and seed) of another condition is flagged only.

Changes of 15 Dec 2026 (David, after Gemini's review of the sr4 analysis; v3):
- No dedup anywhere: deaths, survivors, booms, heat maps and the network list count every world.
- Copier = the executing molecule: the passive under POINTERS I0, else the active (I1; a
  toggleable I starts on the active's strand: copies.tsv cannot show an executed ^A, so those
  copies are credited to the active, with the share of copies whose active carries ^A reported as
  an upper bound). Applies to the copier shares, the species graph and net_family / net_track.
  The in-vitro classes do not depend on it (they count copies of each molecule).
  Measured executors (16 Dec 2026, David): a world with exec.tsv (EXECLOG 1) takes the copier from
  it instead (the molecule on I's strand; net_family.copy_rows); copies with I mixed or without a
  copy instruction have no copier and are left out of the copier shares and the species graph;
  their share and the I R W codes are reported per world (alive_worlds.tsv columns exec_*, only
  when some world has exec.tsv). Without exec.tsv nothing changes.
- I-R relation factor (ir_rel): same or other strand for I and R, and whose code runs (the
  active's or the partner's), per condition as measured in vitro for the arm's seed (IRMAP =
  irmap.py's irmap_<seed>.tsv; a toggleable pointer goes by what the reaction does, not its
  starting side); deaths and survivors reported by it beside R.
- Network regime and two-family onset require a family cycle (largest family SCC >= 2 and >= 1
  reciprocal family pair).
- Fatal boom = the boom whose fall ends in extinction (peak within FATALWIN of extinction; the
  population falls below half and never rises above half again); later booms in that fall and
  unresolved non-recovering booms are excluded. Peak-size strata = the arm's boom-peak quartiles;
  trajectory plots have one row per quartile.
- Windows whose reaction coverage (or molecule coverage, for the non-copier share) is < 0.5 are
  excluded and counted.
- Survivor measures: each condition against the control on seed-matched worlds (Wilcoxon
  signed-rank) instead of a pooled Mann-Whitney; groups report counts of significant conditions.
"""
import collections
import gzip
import hashlib
import json
import os
import re
import shutil
import statistics as st
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor

TOOLS = os.environ.get("TOOLS", os.path.expanduser("~/smol-lang/tools"))
sys.path.insert(0, TOOLS)
REACT = os.environ.get("REACT", os.path.expanduser("~/smol-main-6bfeaaf/target/release/smol-react"))
JOBS = int(os.environ.get("JOBS", "12"))
NAME = re.compile(r"^(I(.)R(.)W(.)F(.))_WORLD(\d)_RND(\d\d)$")
SPAN = 200000; RWIN = 5000; AWIN = 10000; COVER = 0.95; MAXPAIRS = 300
NW = 20; WLEN = 100000; LBIN = 20000; MAXLEN = 150
TRAJ = list(range(-40000, 40001, 10000))     # trajectory offsets around a boom's peak
BCAP = 150                                    # pairs classified per boom window
CCOVER = 0.90; CCAP = 500                     # species tested per composition (non-copier share)
BOOMBACK = SPAN; BOOMHALF = 50000; BOOMMIN = 500
NSEED = int(os.environ.get("NSEED", "5"))       # in-vitro seeds per pair / per self reaction
REGIME_VIABLE = 0.5                             # replicator: abundance-weighted late viable share >= this
NULLGZ = os.environ.get("NULLGZ", "1") == "1"
MINFREE_GB = float(os.environ.get("MINFREE_GB", "100"))
SPACE_POLL = int(os.environ.get("SPACE_POLL", "300"))
NULL_GB = 0.05                                  # per null, gzipped (about 7 MB), with margin
RUN_GB = 5.0                                    # run step: extract/ (1.1 GB for sr4) and caches
TRAJMIN = 0.8                                   # plot an offset only if >= this share of the group's booms has a value
NQ = 4                                          # peak-size strata: the arm's boom-peak quartiles (15 Dec 2026)
FATALWIN = SPAN                                 # a fatal boom's peak lies within this many steps before extinction
MINCOV = 0.5                                    # windows with coverage below this are excluded (and counted)
# VIABLE: file of condition digit codes in scope (batch 2: the arm's viable_<arm>.txt, as given to
# t2_launch.sh); unset = batch 1's classic T1-viable rule. Report groups then follow the R digit.
VIABLE_SET = set(open(os.environ["VIABLE"]).read().split()) if os.environ.get("VIABLE") else None
CLASSES = ["self", "parasitic", "mutual", "hypercycle", "otherrep", "nonrep"]
GROUPS = [
    ("A: I1R0 (all extinct)", ["I1R0W1F1", "I1R0W1F2", "I1R0W2F1", "I1R0W2F2"]),
    ("B: R2, W or F fixed (all extinct)", ["I1R2W1F1", "I1R2W1F2", "I1R2W2F1", "I2R2W1F1", "I2R2W1F2", "I2R2W2F1"]),
    ("C: I2R0 (survivors' conds)", ["I2R0W1F1", "I2R0W1F2", "I2R0W2F1", "I2R0W2F2"]),
    ("D: R2 W2F2 (control + I1)", ["I2R2W2F2", "I1R2W2F2"]),
]


def digits(c):
    return c[1] + c[3] + c[5] + c[7]


def t1_viable(c):
    d = digits(c)
    if VIABLE_SET is not None:
        return d in VIABLE_SET
    return d[0] != "0" and d[1] != "1" and d[2] != "0" and d[3] != "0"


IRREL = {"same/act": "same strand, the active's code copies the active", "same/pas": "same strand, the passive's code copies the passive",
         "other/act": "other strand, the active's code copies the passive", "other/pas": "other strand, the passive's code copies the active",
         "none": "no copy instruction runs in vitro"}
# IRMAP: the arm's seed molecule's irmap_<seed>.tsv (irmap.py): the I-R level of each condition
# measured in vitro (the strand R reads at = and the molecule whose code I executes, with a copy of
# itself, seeds 1-5). David, 15 Dec 2026: toggleable pointers are classified by what happens, not
# by their starting side. Unset: the starting-side rule (a toggleable pointer on its own strand).
IRMAP_D = ({l.split("\t")[1]: l.split("\t")[2] for l in list(open(os.environ["IRMAP"]))[1:]}
           if os.environ.get("IRMAP") else None)


def ir_rel(c):
    """I-R relation of a condition (digits IRWF): same or other strand, and whose code runs"""
    if IRMAP_D is not None:
        return IRMAP_D[c]
    side = lambda x: "0" if x == "0" else "1"
    i, r = side(c[0]), side(c[1])
    return ("same/" if i == r else "other/") + ("act" if i == "1" else "pas")


LOWCOV = collections.Counter()   # (context, "all" | "low") -> windows; windows with coverage < MINCOV are excluded


def unit(n):
    """(layout, seed) of a world name: worlds of different conditions with the same unit share RANDSEED"""
    m = NAME.match(n)
    return (m.group(6), m.group(7))


def op(d, f):
    import gzip
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def worlds(root):
    out = []
    for n in sorted(os.listdir(root)):
        m = NAME.match(n)
        if m and t1_viable(m.group(1)):
            out.append(n)
    return out


def status(root, n):
    with open(os.path.join(root, n, "log.txt"), "rb") as f:
        f.seek(0, 2); f.seek(max(0, f.tell() - 4000)); t = f.read().decode(errors="replace")
    e = re.search(r"EXTINCT at step (\d+)", t)
    return ("ext", int(e.group(1))) if e else ("alive", None)


def md5(p):
    """md5 of a file's contents; a log stored gzipped (p + .gz) is hashed decompressed, so the
    hash is the same either way"""
    import gzip
    h = hashlib.md5()
    with (gzip.open(p + ".gz", "rb") if not os.path.exists(p) and os.path.exists(p + ".gz") else open(p, "rb")) as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------ extraction (per world)
def load_species(d, need=None):
    seq = {}
    for l in op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5 and (need is None or int(f[0]) in need):
            seq[int(f[0])] = f[4]
    return seq


def read_pop(d):
    pop = collections.defaultdict(dict)
    for l in op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3:
            pop[int(p[0])][int(p[1])] = int(p[2])
    return dict(sorted(pop.items()))


def pair_windows(d, wins):
    """wins: [(t0, t1)] -> per window Counter{(act, pas): products} over copies rows t0 < t <= t1
    (copies rows are every COPYEVERY = 1000 steps)"""
    out = [collections.Counter() for _ in wins]
    if not wins:
        return out
    at = collections.defaultdict(list)
    for i, (t0, t1) in enumerate(wins):
        for t in range((t0 // 1000 + 1) * 1000, t1 + 1, 1000):
            at[t].append(i)
    hi = max(w[1] for w in wins)
    for l in op(d, "copies.tsv"):
        f = l.split("\t", 5)
        if len(f) < 5 or not f[0].isdigit():
            continue
        t = int(f[0])
        if t > hi:
            break
        for i in at.get(t, ()):
            out[i][(int(f[1]), int(f[2]))] += int(f[4])
    return out


def cap(cnt, maxpairs=MAXPAIRS):
    """pairs in descending count until COVER of products or maxpairs"""
    tot = sum(cnt.values()); keep = []; s = 0
    for k, v in cnt.most_common():
        if s >= COVER * tot or len(keep) >= maxpairs:
            break
        keep.append((k, v)); s += v
    return keep, tot


def cap_comp(sp):
    """species in descending count until CCOVER of molecules or CCAP species (non-copier share is
    measured over these; coverage reported)"""
    tot = sum(sp.values()); keep = []; s = 0
    for k, v in sorted(sp.items(), key=lambda x: (-x[1], x[0])):
        if s >= CCOVER * tot or len(keep) >= CCAP:
            break
        keep.append((k, v)); s += v
    return keep, tot


def pop_totals(d):
    tot = collections.Counter()
    for l in op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3:
            tot[int(p[0])] += int(p[2])
    return dict(sorted(tot.items()))


def pop_at(d, times):
    out = collections.defaultdict(dict)
    for l in op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3:
            t = int(p[0])
            if t in times:
                out[t][int(p[1])] = int(p[2])
    return out


def up50_of(tot, ts, tp):
    """first sample after the last sample below half the peak in the BOOMBACK steps before tp"""
    P = tot[tp]; below = [t for t in ts if tp - BOOMBACK <= t < tp and tot[t] < 0.5 * P]
    if not below:
        return None
    nxt = [t for t in ts if t > below[-1]]
    return nxt[0]


def find_booms(tot, ts, t_last):
    """peaks: the (last) maximum of population over [t - BOOMHALF, t + BOOMHALF], at least BOOMMIN
    molecules, with t + BOOMHALF <= t_last (confirmed), risen from below half of the peak within
    BOOMBACK steps before it"""
    out = []
    v = [tot[t] for t in ts]
    for i, t in enumerate(ts):
        P = v[i]
        if P < BOOMMIN or t + BOOMHALF > t_last:
            continue
        lo = i; hi = i
        while lo > 0 and ts[lo - 1] >= t - BOOMHALF:
            lo -= 1
        while hi + 1 < len(ts) and ts[hi + 1] <= t + BOOMHALF:
            hi += 1
        win = v[lo:hi + 1]
        if P != max(win) or any(v[j] == P for j in range(i + 1, hi + 1)):
            continue
        if up50_of(tot, ts, t) is not None:
            out.append(t)
    return out


def extract_booms(d, tot, ts, booms, extra=None):
    """booms: [(fate, tp)]; per boom its points (up50, peak, offsets around the peak, and extra
    {label: t} for the fatal one); per distinct time: capped composition and productive pairs over
    the RWIN steps up to it"""
    t_first, t_last = ts[0], ts[-1]
    recs = []; times = set()
    for fate, tp in booms:
        pts = {"up50": up50_of(tot, ts, tp), "peak": tp}
        for o in TRAJ:
            if t_first <= tp + o <= t_last and o:
                pts[f"o{o}"] = tp + o
        pts = {k: t for k, t in pts.items() if t is not None}
        times |= set(pts.values())
        recs.append(dict(fate=fate, P=tot[tp], tp=tp, pts=pts, pop={k: tot.get(t, 0) for k, t in pts.items()}))
    if extra:
        times |= {t for t in extra.values() if t is not None}
    times = sorted(times)
    pw = pair_windows(d, [(t - RWIN, t) for t in times])
    pa = pop_at(d, set(times))
    need = set(); cp = {}; cc = {}
    for t, c in zip(times, pw):
        cp[t] = cap(c, BCAP); need |= {x for (a, b), _ in cp[t][0] for x in (a, b)}
        cc[t] = cap_comp(pa.get(t, {})); need |= {s for s, _ in cc[t][0]}
    seq = load_species(d, need)
    at = {str(t): dict(pairs=dict(total=cp[t][1], pairs=[[seq[a], seq[b], v] for (a, b), v in cp[t][0]]),
                       comp=dict(total=cc[t][1], species=[[seq[s], v] for s, v in cc[t][0]])) for t in times}
    return recs, at


def extract_death(root, n, t_ext):
    d = os.path.join(root, n)
    tot = pop_totals(d)
    ts = sorted(t for t in tot if t <= t_ext and t % 1000 == 0)
    if not ts or max(tot[t] for t in ts) < BOOMMIN:
        # died before ever reaching BOOMMIN molecules (no run-up to analyse; batch 1 has none)
        return dict(world=n, kind="short", t_ext=t_ext, booms=[], at={})
    span = [t for t in ts if t >= t_ext - SPAN]
    P = max(tot[t] for t in span)
    tp = max(t for t in span if tot[t] == P)
    t50 = max(t for t in span if tot[t] >= 0.5 * P)
    t20 = max(t for t in span if tot[t] >= 0.2 * P)
    # booms (one definition for both fates): find_booms on the population padded with zeros for
    # BOOMHALF steps after extinction (so a late boom can be confirmed). Fatal (15 Dec 2026, David
    # after Gemini's review; was: the world's last boom): the boom whose fall ends in extinction,
    # i.e. after its peak the population falls below half of it and never again rises above half
    # before extinction, with the peak within FATALWIN steps of extinction; the earliest such boom
    # (later booms inside its fall are "fall", excluded). Earlier booms that recover above half:
    # survived. A non-recovering boom earlier than FATALWIN before extinction: "unresolved", excluded.
    tp_ = dict(tot); tsp = list(ts)
    for t in range(ts[-1] + 1000, ts[-1] + BOOMHALF + 1, 1000):
        tp_[t] = 0; tsp.append(t)
    bs = find_booms(tp_, tsp, tsp[-1])

    def recovers(tb):
        P_ = tot[tb]; after = [t for t in ts if t > tb]
        i = next((j for j, t in enumerate(after) if tot[t] < 0.5 * P_), None)
        return i is not None and any(tot[t] > 0.5 * P_ for t in after[i + 1:])
    booms = []; fatal = None
    for tb in bs:
        if fatal is not None:
            booms.append(("fall", tb)); continue
        if recovers(tb):
            booms.append(("survived", tb))
        elif tb >= t_ext - FATALWIN:
            fatal = tb; booms.append(("fatal", tb))
        else:
            booms.append(("unresolved", tb))
    up50 = up50_of(tot, ts, tp)
    death = dict(pts={k: v for k, v in dict(up50=up50, peak=tp, t50=t50, t20=t20).items() if v is not None})
    recs, at = extract_booms(d, tp_, tsp, [b for b in booms if b[0] in ("fatal", "survived")], extra=death["pts"])
    recs += [dict(fate=f, P=tp_[t], tp=t, pts={}, pop={}) for f, t in booms if f not in ("fatal", "survived")]
    return dict(world=n, kind="death", t_ext=t_ext, P=P, booms=recs, at=at, death=death)


def extract_alive(root, n, nullroot):
    import lang_readouts as lr
    d = os.path.join(root, n)
    b = [w * WLEN for w in range(NW + 1)]
    wins = [(b[w + 1] - AWIN, b[w + 1]) for w in range(NW)]
    pw = pair_windows(d, wins)
    capped = [cap(c) for c in pw]
    need = {x for keep, _ in capped for (a, bb), _ in keep for x in (a, bb)}
    # length distribution every LBIN steps
    lens = {}
    pop_rows = collections.defaultdict(dict)
    for l in op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3 and int(p[0]) % LBIN == 0:
            pop_rows[int(p[0])][int(p[1])] = int(p[2])
    for sp in pop_rows.values():
        need |= set(sp)
    # (a) novelty, real and null (lang_readouts' Part A definitions)
    A, live, seqa = lr.abundant_sets(d, b)
    a_all = lr.late_sum(lr.new_families(A, live, seqa), NW)
    nd = os.path.join(nullroot, n)
    a_null = None
    if os.path.exists(os.path.join(nd, "popdy001.dat")) or os.path.exists(os.path.join(nd, "popdy001.dat.gz")):
        An, ln, sqn = lr.abundant_sets(nd, b)
        a_null = lr.late_sum(lr.new_families(An, ln, sqn), NW)
    late = list(range(NW - 5, NW))
    abund = set().union(*[set(A[w]) for w in late])
    summed = collections.Counter()
    for w in late:
        summed.update(A[w])
    top = summed.most_common(1)[0][0] if summed else None
    # exact-copy share of births over the late window; who copies the abundant species (classify.py)
    cv = lr.gen_curve(d)
    import bisect
    st_ = [c[0] for c in cv]
    i0 = bisect.bisect_right(st_, b[NW - 5]) - 1; i1 = bisect.bisect_right(st_, b[NW]) - 1
    dG = cv[i1][1] - cv[i0][1]; dGe = cv[i1][3] - cv[i0][3]
    eshare = dGe / dG if dG else 0.0
    from rapidfuzz.distance import Levenshtein
    import net_family
    idig = NAME.match(n).group(2)
    cnt = collections.Counter(); by = collections.defaultdict(collections.Counter); dist = {}
    acts = collections.Counter()      # active species -> placed copies of abundant species (^A bound)
    t0, t1 = b[NW - 5], b[NW]
    xcodes = collections.Counter()    # I R W code -> placed copies of abundant species (exec.tsv only)
    for t, act, pas, x, k_, a, _, code in net_family.copy_rows(d, idig, t0, t1):
        if x not in abund:
            continue
        # the copier is the executing molecule: the passive under I0 (15 Dec 2026); measured from
        # exec.tsv when the world has one (16 Dec 2026), None if I was mixed or never copied
        if code:
            xcodes[code] += k_
        acts[act] += k_
        if a is None:
            continue
        by[x][a] += k_
        if a == x:
            cnt["self"] += k_
        elif a not in abund:
            cnt["rare"] += k_
        else:
            if (a, x) not in dist:
                dist[(a, x)] = Levenshtein.normalized_distance(seqa[a], seqa[x])
            cnt["same" if dist[(a, x)] <= 0.25 else "cross"] += k_
    tc = sum(cnt.values())
    sh = {k: (cnt[k] / tc if tc else 0.0) for k in ("self", "same", "cross", "rare")}
    adj = collections.defaultdict(set)
    for x, cc in by.items():
        s = sum(cc.values())
        for y, v in cc.items():
            if y in abund and v >= 0.05 * s:
                adj[y].add(x)
    recip = sum(1 for y in adj for x in adj[y] if x != y and y in adj.get(x, ()) and y < x)
    selfc = sum(1 for y in adj if y in adj[y])
    sizes = [z for z in scc_sizes(sorted(abund), adj) if z >= 2]
    fnet = {str(t): v for t, v in net_family.family_net(d, idig=idig).items()}
    # toggleable I: copies are credited to the active (I starts there); an executed ^A would move I
    # to the partner. Upper bound on that misattribution: the share of these copies whose active
    # species carries ^A (carrying is not executing)
    sqa = load_species(d, set(acts)) if idig == "2" else {}
    ta = sum(acts.values())
    toggle_a = (sum(k for s, k in acts.items() if "^A" in sqa.get(s, "")) / ta if ta else None) if idig == "2" else None
    seq = load_species(d, need)
    for t, sp in pop_rows.items():
        h = collections.Counter()
        for s, c in sp.items():
            h[min(len(seq[s]), MAXLEN)] += c
        lens[t] = dict(h)
    late_mols = collections.Counter()
    for w in late:
        late_mols.update(A[w])
    tot = pop_totals(d)
    ts = [t for t in tot if t % 1000 == 0]
    recs, at = extract_booms(d, tot, ts, [("survived", t) for t in find_booms(tot, ts, ts[-1])])
    return dict(world=n, kind="alive", booms=recs, at=at,
                pairs=[dict(total=tt, pairs=[[seq[a], seq[bb], v] for (a, bb), v in keep]) for keep, tt in capped],
                lens={str(t): h for t, h in lens.items()}, a_all=a_all, a_null=a_null,
                top=seqa[top] if top is not None else None,
                late_A=[[seqa[s], c] for s, c in late_mols.items()],
                eshare=eshare, copiers=sh, recip=recip, selfcopiers=selfc, largest_scc=max(sizes) if sizes else 0,
                nabund=len(abund), fnet=fnet, toggle_a=toggle_a,
                **({"xcodes": dict(xcodes)} if net_family.has_exec(d) else {}))


def scc_sizes(nodes, adj):
    index = {}; low = {}; on = set(); stack = []; out = []; i = 0
    for v in nodes:
        if v in index:
            continue
        work = [(v, iter(sorted(adj.get(v, ()))))]; index[v] = low[v] = i; i += 1; stack.append(v); on.add(v)
        while work:
            u, it = work[-1]; nxt = next(it, None)
            if nxt is not None:
                if nxt not in index:
                    index[nxt] = low[nxt] = i; i += 1; stack.append(nxt); on.add(nxt)
                    work.append((nxt, iter(sorted(adj.get(nxt, ())))))
                elif nxt in on:
                    low[u] = min(low[u], index[nxt])
            else:
                work.pop()
                if work:
                    low[work[-1][0]] = min(low[work[-1][0]], low[u])
                if low[u] == index[u]:
                    k = 0
                    while True:
                        w = stack.pop(); on.discard(w); k += 1
                        if w == u:
                            break
                    out.append(k)
    return out


def extract(args):
    root, out, n, st_, t_ext, nullroot = args
    p = os.path.join(out, "extract", n + ".json")
    if os.path.exists(p):
        return n
    r = extract_death(root, n, t_ext) if st_ == "ext" else extract_alive(root, n, nullroot)
    with open(p + ".tmp", "w") as f:
        json.dump(r, f)
    os.replace(p + ".tmp", p)
    print(f"extract {n}", flush=True)
    return n


# ------------------------------------------------------------------ in-vitro reactions (cached)
HEAD = re.compile(r"^(\S+)\s+initiates with (\S+)\s+P\(bind\)=([0-9.]+)\s+copier=(\S+)\s+copied=\S+\s+steps=(\d+)\s+(.*)$")


def parse(text):
    out, cur = [], None
    for l in text.splitlines():
        m = HEAD.match(l)
        if m:
            cur = dict(x=m.group(1), y=m.group(2), pb=float(m.group(3)), copier=m.group(4), end=m.group(6).strip(),
                       prods=[], fa="", fp="")
            out.append(cur); continue
        s = l.strip()
        if cur is None:
            continue
        if s.startswith("-> product"):
            cur["prods"].append(s.split()[-1])
        elif s.startswith("final act="):
            fm = re.match(r"final act=(\S+) pas=(\S+)", s)
            cur["fa"], cur["fp"] = fm.group(1), fm.group(2)
    return out


def run_react(lines, extra):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write("".join(lines)); path = f.name
    try:
        return subprocess.run([REACT, path] + extra, capture_output=True, text=True, check=True).stdout
    finally:
        os.unlink(path)


class Cache:
    def __init__(self, path):
        self.path = path; self.d = {}
        if os.path.exists(path):
            for l in open(path):
                k, v = l.rstrip("\n").split("\t", 1)
                self.d[k] = json.loads(v)
        self.f = open(path, "a")

    def __contains__(self, k):
        return k in self.d

    def __getitem__(self, k):
        return self.d[k]

    def put(self, k, v):
        self.d[k] = v; self.f.write(f"{k}\t{json.dumps(v)}\n")

    def flush(self):
        self.f.flush()


def viability_batch(args):
    cond, seqs = args
    lines = [f"R m{i} {s}\n" for i, s in enumerate(seqs)]
    passes = [0] * len(seqs); pb = [0.0] * len(seqs)
    for seed in range(1, 21):
        for r in parse(run_react(lines, ["20000", "--final", "--seed", str(seed), "--self", "--pointers", cond])):
            i = int(r["x"][1:]); s = seqs[i]
            exact = sum(1 for q in r["prods"] if q == s)
            total = sum(1 for q in r["prods"] + [r["fa"], r["fp"]] if q == s)
            pb[i] = r["pb"]
            if r["pb"] > 0 and not r["end"].startswith("ran out") and exact > 0 and total > 2:
                passes[i] += 1
    return cond, seqs, [p >= 15 and b > 0 for p, b in zip(passes, pb)]


def outs_xy(r, x_is):
    """(out of x, out of y, first product) for reaction r with x initiating; x_is = name of x"""
    if r["copier"] == x_is:
        return r["fa"], r["fp"]
    return r["fp"], r["fa"]


def selfrep_one(args):
    """per seed 1..NSEED: does the self reaction replicate (copies of s among the final active,
    final passive and ALL products exceed the 2 inputs)"""
    cond, s = args
    res = []
    for seed in range(1, NSEED + 1):
        r = parse(run_react([f"R a {s}\n"], ["1001", "--final", "--seed", str(seed), "--pointers", cond]))[0]
        outs = [r["fa"], r["fp"]] + r["prods"]
        res.append(r["pb"] > 0 and sum(x == s for x in outs) > 2)
    return cond, s, res


def pair_one(args):
    """per seed 1..NSEED, both directions: [r1, r2, f1, f2] (Repl of a and b when a initiates; of b
    and a when b initiates), counting copies among the final strands and ALL products"""
    cond, a, b = args
    out = []
    for seed in range(1, NSEED + 1):
        rs = parse(run_react([f"R a {a}\n", f"R b {b}\n"], ["1001", "--final", "--seed", str(seed), "--pointers", cond]))
        res = {}
        for r in rs:
            if r["x"] == r["y"]:
                continue
            if r["pb"] <= 0:
                res[(r["x"], r["y"])] = (False, False); continue
            sx, sy = (a, b) if r["x"] == "a" else (b, a)
            outs = [r["fa"], r["fp"]] + r["prods"]
            res[(r["x"], r["y"])] = (sum(q == sx for q in outs) > 1, sum(q == sy for q in outs) > 1)
        r1, r2 = res[("a", "b")]; f1, f2 = res[("b", "a")]   # flip: (b, a) order: f1 about b, f2 about a
        out.append([r1, r2, f1, f2])
    return cond, a, b, out


def pmap(fn, items, label):
    out = []
    with ProcessPoolExecutor(max_workers=JOBS) as ex:
        for i, r in enumerate(ex.map(fn, items, chunksize=4)):
            out.append(r)
            if (i + 1) % 2000 == 0:
                print(f"{label} {i + 1}/{len(items)}", flush=True)
    return out


def classify1(r1, r2, f1, f2, sa, sb):
    """one seed. Parasite and Mutual as the 2021 definitions, except that Mutual (and so Hypercycle)
    now requires the observed reaction itself to replicate (r1 or r2): before 14 Dec 2026 a pair
    whose observed reaction copied nothing could be called mutual on the flip reaction alone"""
    if (r2 and not (r1 or f2)) or (r1 and not (r2 or f1)):
        return "parasitic"
    if (r1 or r2) and (r2 or f1) and (r1 or f2):
        return "hypercycle" if not sa and not sb else "mutual"
    return "otherrep" if (r1 or r2) else "nonrep"


def classify(cond, a, b, PC, SR):
    """{class: share of the NSEED seeds}"""
    c = collections.Counter()
    if a == b:
        v = SR[f"{cond}|{a}"]
        for x in v:
            c["self" if x else "nonrep"] += 1 / len(v)
        return c
    pr = PC[f"{cond}|{a}|{b}"]; sa = SR[f"{cond}|{a}"]; sb = SR[f"{cond}|{b}"]
    for i, (r1, r2, f1, f2) in enumerate(pr):
        c[classify1(r1, r2, f1, f2, sa[i], sb[i])] += 1 / len(pr)
    return c


def shares(win, cond, PC, SR, ctx=None):
    from rapidfuzz.distance import Levenshtein
    c = collections.Counter(); xf = 0
    for a, b, v in win["pairs"]:
        for k, w in classify(cond, a, b, PC, SR).items():
            c[k] += v * w
            # parasitic between families (normalised edit distance > 0.25, L2's family rule), as
            # against a mutant asymmetry within one family
            if k == "parasitic" and Levenshtein.normalized_distance(a, b) > 0.25:
                xf += v * w
    tot = win["total"]; cov = sum(c.values())
    if not tot or not cov:
        return None
    if ctx:
        LOWCOV[(ctx, "all")] += 1
    if cov / tot < MINCOV:      # too little of the window classified: excluded (15 Dec 2026)
        if ctx:
            LOWCOV[(ctx, "low")] += 1
        return None
    # shares of the classified products (normalised by coverage, 14 Dec 2026); coverage reported
    r = {k: c[k] / cov for k in CLASSES}
    r["parasitic_xfam"] = xf / cov
    r["parasitic_same"] = r["parasitic"] - r["parasitic_xfam"]
    r["mutual_all"] = r["mutual"] + r["hypercycle"]
    r["coverage"] = cov / tot; r["products"] = tot
    return r


# ------------------------------------------------------------------ commands
def free_gb(path):
    s = os.statvfs(path)
    return s.f_bavail * s.f_frsize / 1e9


_space_lock = threading.Lock()


def space_wait(path, need_gb, what):
    """Free-space guard: wait until path's filesystem has MINFREE_GB + need_gb free."""
    with _space_lock:
        want = MINFREE_GB + need_gb
        if free_gb(path) >= want:
            return
        stamp = lambda: time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())
        print(f"{stamp()} LOW SPACE {what}: {free_gb(path):.0f} GB free, need {want:.0f}; waiting", flush=True)
        while free_gb(path) < want:
            time.sleep(SPACE_POLL)
        print(f"{stamp()} SPACE OK {what}: {free_gb(path):.0f} GB free", flush=True)


def gzip_in_place(p):
    """p -> p.gz (fixed header time, so identical content gives identical bytes), p removed."""
    with open(p, "rb") as i, open(p + ".gz.tmp", "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=6, mtime=0) as o:
            shutil.copyfileobj(i, o, 1 << 20)
    os.replace(p + ".gz.tmp", p + ".gz")
    os.remove(p)


def cmd_nulls(root, out):
    py = os.environ.get("PY", os.path.expanduser("~/smenv/bin/python"))
    nr = os.path.join(out, "nulls"); os.makedirs(nr, exist_ok=True)
    bounds = ",".join(str(w * WLEN) for w in range(NW + 1))
    jobs = []
    for n in worlds(root):
        if status(root, n)[0] != "alive" or os.path.exists(os.path.join(nr, n, "done")):
            continue
        dec = "0.0005"
        jobs.append([py, os.path.join(TOOLS, "neutral_null.py"), os.path.join(root, n), os.path.join(nr, n),
                     "--start", str((NW - 6) * WLEN), "--end", str(NW * WLEN), "--calib", str(WLEN), "--bounds", bounds,
                     "--placed", "--lang", "1010", "--decay", dec, "--rpoint", "0.0002"])

    space_wait(nr, len(jobs) * NULL_GB + JOBS * 0.05, f"nulls ({len(jobs)} to make)")

    def one(j):
        n = os.path.basename(j[3])
        space_wait(nr, JOBS * 0.05, "nulls")      # a null is about 34 MB before it is gzipped
        with open(os.path.join(nr, n + ".log"), "w") as lg:
            rc = subprocess.run(["nice"] + j, stdout=lg, stderr=subprocess.STDOUT).returncode
        if rc == 0:
            if NULLGZ:   # readers (lang_readouts) open .gz; exact.tsv is read plain, so it stays
                for f in ("popdy001.dat", "species.tsv"):
                    gzip_in_place(os.path.join(nr, n, f))
            open(os.path.join(nr, n, "done"), "w").close()
        print(f"null {n} rc={rc}", flush=True)
    with ThreadPoolExecutor(max_workers=JOBS) as ex:
        list(ex.map(one, jobs))


def med(v, f="{:.2f}"):
    v = [x for x in v if x is not None]
    return f.format(st.median(v)) if v else "-"


def cmd_run(root, out):
    os.makedirs(os.path.join(out, "extract"), exist_ok=True)
    space_wait(out, RUN_GB, "run")
    ws = worlds(root)
    stat = {n: status(root, n) for n in ws}
    # duplicate worlds: identical popdy to the matched world of an earlier condition
    h = {n: md5(os.path.join(root, n, "popdy001.dat")) for n in ws}
    dup = {}
    seen = {}
    for n in ws:
        m = NAME.match(n); key = (m.group(6), m.group(7), h[n])
        if key in seen:
            dup[n] = seen[key]
        else:
            seen[key] = n
    jobs = [(root, out, n, stat[n][0], stat[n][1], os.path.join(out, "nulls")) for n in ws]
    jobs.sort(key=lambda j: j[3] != "alive")   # slow (alive) worlds first
    with ProcessPoolExecutor(max_workers=min(JOBS, 8)) as ex:
        list(ex.map(extract, jobs))
    X = {n: json.load(open(os.path.join(out, "extract", n + ".json"))) for n in ws}
    cond = {n: digits(NAME.match(n).group(1)) for n in ws}
    # what to react
    VI = Cache(os.path.join(out, "cache_viable.tsv")); SR = Cache(os.path.join(out, f"cache_selfrep_s{NSEED}.tsv"))
    PC = Cache(os.path.join(out, f"cache_pairs_s{NSEED}.tsv"))
    need_v = collections.defaultdict(set); need_p = set(); need_s = set()
    for n, x in X.items():
        c = cond[n]
        wins = [v["pairs"] for v in x["at"].values()] + (x["pairs"] if x["kind"] == "alive" else [])
        for w in wins:
            for a, b, _ in w["pairs"]:
                need_s.add((c, a)); need_s.add((c, b))
                if a != b:
                    need_p.add((c, a, b))
        for v in x["at"].values():
            need_v[c] |= {s for s, _ in v["comp"]["species"]}
        if x["kind"] == "alive":
            need_v[c] |= {s for s, _ in x["late_A"]}
            if x["top"]:
                need_v[c].add(x["top"])
    vjobs = []
    for c, ss in need_v.items():
        todo = sorted(s for s in ss if f"{c}|{s}" not in VI)
        for i in range(0, len(todo), 50):
            vjobs.append((c, todo[i:i + 50]))
    sjobs = sorted(k for k in need_s if f"{k[0]}|{k[1]}" not in SR)
    pjobs = sorted(k for k in need_p if f"{k[0]}|{k[1]}|{k[2]}" not in PC)
    print(f"to react: viability {sum(len(j[1]) for j in vjobs)} species in {len(vjobs)} batches; "
          f"selfrep {len(sjobs)}; pairs {len(pjobs)}", flush=True)
    for c, s, ok in pmap(selfrep_one, sjobs, "selfrep"):
        SR.put(f"{c}|{s}", ok)
    SR.flush()
    for c, a, b, r in pmap(pair_one, pjobs, "pairs"):
        PC.put(f"{c}|{a}|{b}", r)
    PC.flush()
    for c, seqs, oks in pmap(viability_batch, vjobs, "viability batches"):
        for s, ok in zip(seqs, oks):
            VI.put(f"{c}|{s}", ok)
    VI.flush()
    report(root, out, ws, stat, dup, X, cond, VI.d, PC.d, SR.d)


def mw(x, y):
    from scipy.stats import mannwhitneyu
    x = [v for v in x if v is not None]; y = [v for v in y if v is not None]
    if len(x) < 2 or len(y) < 2:
        return "-"
    return f"{mannwhitneyu(x, y, alternative='two-sided').pvalue:.3g}"


def point(x, t, c, PC, SR, VI, ctx=None):
    """measures at time t of world record x: reaction shares over the RWIN steps up to t and the
    non-copier share of the tested (capped) molecules"""
    if t is None or str(t) not in x["at"]:
        return None
    v = x["at"][str(t)]
    m = shares(v["pairs"], c, PC, SR, ctx) or {}
    sp = v["comp"]["species"]; tested = sum(k for _, k in sp)
    m["comp_coverage"] = tested / v["comp"]["total"] if v["comp"]["total"] else None
    m["noncopier"] = sum(k for q, k in sp if not VI[f"{c}|{q}"]) / tested if tested else None
    if ctx and m["comp_coverage"] is not None:
        LOWCOV[(ctx + " composition", "all")] += 1
        if m["comp_coverage"] < MINCOV:
            LOWCOV[(ctx + " composition", "low")] += 1; m["noncopier"] = None
    return m


def report(root, out, ws, stat, dup, X, cond, VI, PC, SR):
    R = open(os.path.join(out, "report.txt"), "w")

    def P(*a):
        print(*a); print(*a, file=R)
    name = lambda c: f"I{c[0]}R{c[1]}W{c[2]}F{c[3]}"
    if VIABLE_SET is None:
        P(f"worlds in scope: {len(ws)} (16 T1-viable conditions x 2 layouts x 20 seeds); "
          f"alive {sum(s[0] == 'alive' for s in stat.values())}, extinct {sum(s[0] == 'ext' for s in stat.values())}")
    else:
        P(f"worlds in scope: {len(ws)} ({len({cond[n] for n in ws})} conditions from {os.environ['VIABLE']} x 2 layouts x seeds); "
          f"alive {sum(s[0] == 'alive' for s in stat.values())}, extinct {sum(s[0] == 'ext' for s in stat.values())}; "
          f"extinct before ever reaching {BOOMMIN} molecules (no run-up analysed): {sum(1 for x in X.values() if x['kind'] == 'short')}")
    cs_all = sorted({name(cond[n]) for n in ws})
    if VIABLE_SET is None:
        groups_d = GROUPS
    else:
        groups_d = [(f"R{r}: all in-scope R{r} conditions", [c for c in cs_all if c[3] == r]) for r in "012"]
        groups_d = [g for g in groups_d if g[1]]
    # the I-R relation factor (15 Dec 2026), reported alongside the R groups
    groups_f = [(f"{k}: {v}", [c for c in cs_all if ir_rel(digits(c)) == k]) for k, v in IRREL.items()]
    groups_f = [g for g in groups_f if g[1]]
    P(f"duplicates (popdy byte-identical to the matched world of another condition): {len(dup)}; flagged only: "
      "every world is counted everywhere (no dedup, 15 Dec 2026)")
    dc = collections.Counter((NAME.match(n).group(1), NAME.match(dup[n]).group(1)) for n in dup)
    for (a, b), k in sorted(dc.items()):
        P(f"  {a} = {b}: {k} worlds")
    P(f"I-R relation ({'measured in vitro per condition for this seed: ' + os.environ['IRMAP'] if IRMAP_D is not None else 'starting-side rule: IRMAP unset'}): "
      + "; ".join(f"{k} = {v}" for k, v in IRREL.items()) + "; per condition: "
      + " ".join(f"{c}:{ir_rel(digits(c))}" for c in cs_all))
    P("copier = the executing molecule: the passive under I0, else the active (a toggleable I starts on the active; "
      "an executed ^A cannot be seen in copies.tsv; see the ^A bound below)")
    # ---------------- death
    rows = []
    for n in ws:
        x = X[n]
        if x["kind"] != "death":
            continue
        c = cond[n]
        r = dict(world=n, cond=name(c), irrel=ir_rel(c), layout="W" + NAME.match(n).group(6), dup=dup.get(n, ""), t_ext=x["t_ext"], P=x["P"])
        for k in ("up50", "peak", "t50", "t20"):
            t = x["death"]["pts"].get(k)
            r[f"t_{k}"] = t
            m = point(x, t, c, PC, SR, VI, "death")
            for cl in ("noncopier", "comp_coverage", "self", "parasitic", "parasitic_xfam", "parasitic_same", "mutual_all",
                       "hypercycle", "nonrep", "coverage", "products"):
                r[f"{cl}_{k}"] = m.get(cl) if m else None
        rose = lambda u, v: None if u is None or v is None else int(v >= u + 0.10)
        r["para_rose_by_peak"] = rose(r["parasitic_up50"], r["parasitic_peak"])
        r["para_rose_first"] = rose(r["parasitic_up50"], r["parasitic_t50"])
        r["noncopier_rose_by_peak"] = rose(r["noncopier_up50"], r["noncopier_peak"])
        r["noncopier_rose_first"] = rose(r["noncopier_up50"], r["noncopier_t50"])
        rows.append(r)
    if rows:
        cols = list(rows[0].keys())
        with open(os.path.join(out, "death_worlds.tsv"), "w") as f:
            f.write("\t".join(cols) + "\n")
            for r in rows:
                f.write("\t".join("" if r[k] is None else (f"{r[k]:.4f}" if isinstance(r[k], float) else str(r[k])) for k in cols) + "\n")

    def death_line(label, u):
        fr = lambda k: (f"{sum(r[k] for r in u if r[k] is not None)}/{sum(1 for r in u if r[k] is not None)}")
        return (f"{label:<46} {len(u):>3} {med([r['t_ext'] for r in u], '{:.0f}'):>7} {med([r['P'] for r in u], '{:.0f}'):>6} "
                f"{med([r['t_t50'] - r['t_peak'] for r in u], '{:.0f}'):>6} | "
                + " ".join(f"{med([r['noncopier_' + k] for r in u]):>5}" for k in ("up50", "peak", "t50", "t20")) + " | "
                + " ".join(f"{med([r['parasitic_' + k] for r in u]):>5}" for k in ("up50", "peak", "t50", "t20")) + " | "
                + " ".join(f"{med([r[cl + '_t50'] for r in u]):>5}" for cl in ("parasitic_xfam", "parasitic_same", "self", "mutual_all", "nonrep")) + " | "
                + f"{fr('para_rose_by_peak'):>7} {fr('para_rose_first'):>7} {fr('noncopier_rose_by_peak'):>7} {fr('noncopier_rose_first'):>7} "
                + f"{med([r['coverage_t50'] for r in u]):>5} {med([r['comp_coverage_t50'] for r in u]):>5}")
    hdr = (f"{'condition / group':<46} {'n':>3} {'t_ext':>7} {'peak':>6} {'pk->50':>6} | "
           f"non-copier mol share: up50 peak t50 t20 | parasitic share: up50 peak t50 t20 | at t50: par-crossfam par-samefam self mutual nonrep | "
           f"para rose: by-peak by-t50 | noncop rose: by-peak by-t50 | cov(react, mol)")
    P("\n=== Death analysis: extinct worlds of the in-scope conditions (medians over every world) ===")
    P("non-copier = molecules of species that fail T1's self-copy test (species tested: the commonest, to 90% of molecules or 500); "
      "shares of productive reactions over the 5k steps before each point; a point whose reaction or molecule coverage is "
      f"< {MINCOV} is excluded (counts at the end)")
    P("parasitic reactions split by family (normalised edit distance between the pair > 0.25: cross-family, else same-family); "
      "neither side is 'real': a truncated host fragment can fall on either side of 0.25 depending on how much was cut")
    P(hdr)
    for label, cs in groups_d + groups_f:
        P(death_line(label, [r for r in rows if r["cond"] in cs]))
    P("by condition (both layouts):")
    for c in cs_all:
        P(death_line("  " + c, [r for r in rows if r["cond"] == c]))
    P("by layout:")
    for lay in ("W1", "W3"):
        P(death_line(f"  {lay} (all groups)", [r for r in rows if r["layout"] == lay]))
    # ---------------- survivors
    import net_family
    al = []
    anyx = any("xcodes" in X[n] for n in ws if X[n]["kind"] == "alive")
    for n in ws:
        x = X[n]
        if x["kind"] != "alive":
            continue
        c = cond[n]
        r = dict(world=n, cond=name(c), irrel=ir_rel(c), layout="W" + NAME.match(n).group(6), dup=dup.get(n, ""))
        for w in range(NW):
            sh = shares(x["pairs"][w], c, PC, SR, "survivor windows")
            for cl in ("self", "parasitic", "parasitic_xfam", "parasitic_same", "mutual_all", "hypercycle", "otherrep", "nonrep", "coverage"):
                r[f"{cl}_w{w}"] = sh[cl] if sh else None
        r["a_all"] = x["a_all"]; r["a_null"] = x["a_null"]
        r["a_diff"] = None if x["a_all"] is None or x["a_null"] is None else x["a_all"] - x["a_null"]
        top_v = VI.get(f"{c}|{x['top']}") if x["top"] else None
        late_tot = sum(v for _, v in x["late_A"])
        r["late_viable_share"] = sum(v for s, v in x["late_A"] if VI[f"{c}|{s}"]) / late_tot if late_tot else None
        r["exact_share"] = x["eshare"]; r["cross_share"] = x["copiers"]["cross"]; r["selfcopy_share"] = x["copiers"]["self"]
        r["top_viable"] = int(bool(top_v))
        r["recip_pairs_sp"] = x["recip"]; r["largest_scc_sp"] = x["largest_scc"]; r["abundant"] = x["nabund"]
        r["toggle_a_share"] = x.get("toggle_a")
        if anyx:
            xc = x.get("xcodes"); xt = sum(xc.values()) if xc else 0
            r["exec_I_mixed"] = sum(v for k, v in xc.items() if k[0] == "m") / xt if xt else None
            r["exec_I_none"] = sum(v for k, v in xc.items() if k[0] == "-") / xt if xt else None
            r["exec_R_mixed"] = sum(v for k, v in xc.items() if k[1] == "m") / xt if xt else None
            r["exec_codes"] = ",".join(f"{k}:{v / xt:.4f}" for k, v in sorted(xc.items(), key=lambda kv: -kv[1])) if xt else None
        fs = net_family.summary({int(t): v for t, v in x["fnet"].items()})
        for k in net_family.MEASURES:
            r[f"fam_{k}"] = fs[k]
        # regime: replicator if the abundance-weighted viable share of the late abundant species >= 0.5;
        # else network if exact copying dominates, cross-family copying >= 0.5 AND (15 Dec 2026) the
        # family graph has a cycle: median largest SCC >= 2 families and median reciprocal family
        # pairs >= 1 (net_family, over 1.5M/1.75M/2M); else collapsed
        lv = r["late_viable_share"]
        cyc = (fs["scc_fam"] or 0) >= 2 and (fs["recip_fam"] or 0) >= 1
        r["family_cycle"] = int(cyc)
        r["regime"] = ("replicator" if lv is not None and lv >= REGIME_VIABLE else
                       ("network" if x["eshare"] >= 0.5 and x["copiers"]["cross"] >= 0.5 and cyc else "collapsed"))
        r["regime_v2"] = ("replicator" if lv is not None and lv >= REGIME_VIABLE else
                          ("network" if x["eshare"] >= 0.5 and x["copiers"]["cross"] >= 0.5 else "collapsed"))
        h = x["lens"].get(str(NW * WLEN), {})
        tot = sum(h.values()); acc = 0; ml = None
        for L in sorted(h, key=int):
            acc += h[L]
            if acc >= tot / 2:
                ml = int(L); break
        r["median_len_2M"] = ml
        r["top_len"] = len(x["top"]) if x["top"] else None
        al.append(r)
    cols = list(al[0].keys()) if al else []
    with open(os.path.join(out, "alive_worlds.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in al:
            f.write("\t".join("" if r[k] is None else (f"{r[k]:.4f}" if isinstance(r[k], float) else str(r[k])) for k in cols) + "\n")
    late = lambda r, cl: (lambda v: st.mean(v) if v else None)([r[f"{cl}_w{w}"] for w in range(NW - 5, NW) if r[f"{cl}_w{w}"] is not None])
    if VIABLE_SET is None:
        SG = [("R0: I2R0W*F*", ["I2R0W1F1", "I2R0W1F2", "I2R0W2F1", "I2R0W2F2"]), ("control I2R2W2F2", ["I2R2W2F2"]),
              ("I1R2W2F2", ["I1R2W2F2"])]
    else:
        SG = ([(f"R{d}: pooled", [c for c in cs_all if c[3] == d]) for d in "012" if any(c[3] == d for c in cs_all)]
              + [("control I2R2W2F2", ["I2R2W2F2"])])
    SGF = [(k, cs) for k, cs in ((k, [c for c in cs_all if ir_rel(digits(c)) == k]) for k in IRREL) if cs]
    SG_each = [(c, [c]) for c in cs_all]
    P("\n=== Surviving worlds (2M): reaction-class shares of productive reactions (last 10k of each 100k window; every world) ===")
    for label, cs in SG + SGF + SG_each:
        rs = [r for r in al if r["cond"] in cs]
        P(f"{label}: {len(rs)} worlds")
        P("   window end   self  paras(cross-fam/same-fam) mutual(hyper) nonrep  cov")
        for w in (0, 1, 2, 4, 9, 14, 19):
            P(f"   {(w + 1) * WLEN:>9}  {med([r[f'self_w{w}'] for r in rs]):>5} {med([r[f'parasitic_w{w}'] for r in rs]):>5}"
              f"({med([r[f'parasitic_xfam_w{w}'] for r in rs])}/{med([r[f'parasitic_same_w{w}'] for r in rs])})"
              + f" {med([r[f'mutual_all_w{w}'] for r in rs]):>5}({med([r[f'hypercycle_w{w}'] for r in rs])})"
              + f" {med([r[f'nonrep_w{w}'] for r in rs]):>5} {med([r[f'coverage_w{w}'] for r in rs]):>5}")
    P("\n=== Surviving worlds: late window (1.5-2M) summary, medians over every world ===")
    P("tests (15 Dec 2026; replaces the pooled Mann-Whitney): each condition against the control I2R2W2F2 on seed-matched worlds "
      "(same layout and RANDSEED, both alive), two-sided Wilcoxon signed-rank (zsplit); one condition: 'median (p)'; a group: "
      "'median [h+/l-/n]' = of its n testable conditions, h significantly higher and l lower than the control at p < 0.05 "
      "(uncorrected; per-condition p values in late_tests.tsv). With < 5 seed units where both are alive (e.g. a "
      "control with few survivors), the condition's survivors against the control's by a two-sided Mann-Whitney, one "
      "condition at a time, marked 'U' (worlds of one seed in the two conditions are not independent)")
    ctl = {unit(r["world"]): r for r in al if r["cond"] == "I2R2W2F2"}
    keys = [("self (late)", lambda r: late(r, "self")), ("parasitic (late)", lambda r: late(r, "parasitic")),
            ("  cross-family (late)", lambda r: late(r, "parasitic_xfam")),
            ("  same-family (late)", lambda r: late(r, "parasitic_same")),
            ("mutual+hyper (late)", lambda r: late(r, "mutual_all")), ("hypercycle (late)", lambda r: late(r, "hypercycle")),
            ("nonrep (late)", lambda r: late(r, "nonrep")),
            ("novelty a_all", lambda r: r["a_all"]), ("point null", lambda r: r["a_null"]), ("a_all - null", lambda r: r["a_diff"]),
            ("median length 2M", lambda r: r["median_len_2M"]), ("top species length", lambda r: r["top_len"]),
            ("late viable share", lambda r: r["late_viable_share"]), ("exact share of births", lambda r: r["exact_share"]),
            ("cross-family copy share", lambda r: r["cross_share"]),
            ("families (abundant)", lambda r: r["fam_families"]), ("recip. family pairs", lambda r: r["fam_recip_fam"]),
            ("largest cycle: families", lambda r: r["fam_scc_fam"]), ("  its species", lambda r: r["fam_scc_species"]),
            ("  its molecule share", lambda r: r["fam_scc_mol_share"]), ("family cycle (share)", lambda r: r["family_cycle"]),
            ("exact share of copies", lambda r: r["fam_exact_share"]),
            ("cross-fam exact copies", lambda r: r["fam_cross_exact"]),
            ("(old) recip. sp. pairs", lambda r: r["recip_pairs_sp"]), ("(old) largest SCC sp.", lambda r: r["largest_scc_sp"])]

    def ptest(c, fn):
        """(p, sign, n, test) for condition c vs the control: seed-matched Wilcoxon signed-rank ('W')
        when >= 5 seed units have both worlds alive; else (few control survivors, e.g. batch 1's
        12/40) a two-sided Mann-Whitney of this one condition's survivors against the control's
        ('U'; one condition at a time, never pooled; worlds of one seed in the two conditions are
        not independent, so read U as descriptive-plus)"""
        from scipy.stats import mannwhitneyu, wilcoxon
        xs = [(fn(r), fn(ctl[unit(r["world"])])) for r in al if r["cond"] == c and unit(r["world"]) in ctl]
        xs = [(a_, b_) for a_, b_ in xs if a_ is not None and b_ is not None]
        if len(xs) >= 5:
            dd = [a_ - b_ for a_, b_ in xs]
            if all(v == 0 for v in dd):
                return 1.0, 0, len(xs), "W"
            p = wilcoxon([a_ for a_, _ in xs], [b_ for _, b_ in xs], zero_method="zsplit").pvalue
            md = st.median(dd)
            return p, (1 if md > 0 else -1 if md < 0 else (1 if sum(dd) > 0 else -1)), len(xs), "W"
        a = [v for v in (fn(r) for r in al if r["cond"] == c) if v is not None]
        b = [v for v in (fn(r) for r in ctl.values()) if v is not None]
        if len(a) < 5 or len(b) < 5:
            return None
        if len(set(a + b)) == 1:
            return 1.0, 0, len(a), "U"
        p = mannwhitneyu(a, b, alternative="two-sided").pvalue
        md = st.median(a) - st.median(b)
        return p, (1 if md > 0 else -1 if md < 0 else (1 if st.mean(a) > st.mean(b) else -1)), len(a), "U"
    groups = SG + SGF + SG_each
    TT = open(os.path.join(out, "late_tests.tsv"), "w")
    TT.write("measure\tcondition\tirrel\ttest\tn\tmedian_cond\tmedian_control\tsign\tp\n")
    P(f"{'measure':<24}" + "".join(f"{g[0]:>24}" for g in groups))
    for k, fn in keys:
        line = f"{k:<24}"
        tests = {}
        for c in cs_all:
            if c != "I2R2W2F2" and "I2R2W2F2" in cs_all:
                tests[c] = ptest(c, fn)
                t_ = tests[c]
                if t_:
                    TT.write(f"{k.strip()}\t{c}\t{ir_rel(digits(c))}\t{t_[3]}\t{t_[2]}\t{med([fn(r) for r in al if r['cond'] == c], '{:.4f}')}\t"
                             f"{med([fn(r) for r in ctl.values()], '{:.4f}')}\t{t_[1]}\t{t_[0]:.4g}\n")
        for label, cs in groups:
            v = [fn(r) for r in al if r["cond"] in cs]
            if label == "control I2R2W2F2" or cs == ["I2R2W2F2"]:
                cell = med(v)
            elif len(cs) == 1:
                t_ = tests.get(cs[0])
                cell = med(v) + (f" ({t_[0]:.3g}{'' if t_[3] == 'W' else ' U'})" if t_ else "")
            else:
                ts_ = [tests.get(c) for c in cs if tests.get(c)]
                cell = med(v) + f" [{sum(1 for t_ in ts_ if t_[0] < 0.05 and t_[1] > 0)}+/{sum(1 for t_ in ts_ if t_[0] < 0.05 and t_[1] < 0)}-/{len(ts_)}{'' if all(t_[3] == 'W' for t_ in ts_) else ' U'}]"
            line += f"{cell:>24}"
        P(line)
    TT.close()
    P("above null: " + "  ".join(f"{g[0]} {sum(1 for r in al if r['cond'] in g[1] and r['a_diff'] is not None and r['a_diff'] > 0)}"
                                  f"/{sum(1 for r in al if r['cond'] in g[1] and r['a_diff'] is not None)}" for g in groups))
    P("regimes:    " + "  ".join(f"{g[0]} " + ",".join(f"{k} {v}" for k, v in sorted(collections.Counter(
        r['regime'] for r in al if r['cond'] in g[1]).items())) for g in groups))
    P("(v2 rule, no cycle required): " + "  ".join(f"{g[0]} " + ",".join(f"{k} {v}" for k, v in sorted(collections.Counter(
        r['regime_v2'] for r in al if r['cond'] in g[1]).items())) for g in groups))
    P(f"regime: replicator if the abundance-weighted viable share of the late abundant species >= {REGIME_VIABLE}; "
      "else network if exact share of births >= 0.5, cross-family copying >= 0.5 and the family graph has a cycle "
      "(median largest SCC >= 2 families and median reciprocal family pairs >= 1); else collapsed. "
      "Family networks (net_family.py): median over 1.5M, 1.75M, 2M of single-point measures, exact copies only, families at 0.25.")
    tg = [r["toggle_a_share"] for r in al if r.get("toggle_a_share") is not None]
    if tg:
        P(f"^A bound (toggleable-I conditions, {len(tg)} worlds): share of late copies of abundant species whose active carries ^A "
          f"(so might have run with I moved to the partner): median {med(tg, '{:.4f}')}, max {max(tg):.4f}, worlds > 0.05: "
          f"{sum(1 for v in tg if v > 0.05)}")
    boom_section(P, out, ws, dup, X, cond, name, VI, PC, SR)
    # length heat maps (per condition, pooled over every surviving world: mean of per-world shares)
    heat = {}
    for c in cs_all:
        rs = [r["world"] for r in al if r["cond"] == c]
        if not rs:
            continue
        ts = sorted({int(t) for n in rs for t in X[n]["lens"]})
        M = []
        for t in ts:
            row = [0.0] * (MAXLEN + 1)
            k = 0
            for n in rs:
                h = X[n]["lens"].get(str(t))
                if not h:
                    continue
                tot = sum(h.values()); k += 1
                for L, v in h.items():
                    row[int(L)] += v / tot
            M.append([v / k if k else 0.0 for v in row])
        heat[c] = (ts, M, len(rs))
    json.dump({c: dict(steps=v[0], share=v[1], worlds=v[2]) for c, v in heat.items()}, open(os.path.join(out, "length_heat.json"), "w"))
    try:
        plot_heat(heat, os.path.join(out, "length_heat.png"))
        P(f"\nlength heat maps: {os.path.join(out, 'length_heat.png')}")
    except Exception as e:
        P(f"heat map plot failed: {e}")
    P(f"\nwindows excluded for coverage < {MINCOV} (classified products / products, or tested molecules / molecules):")
    for ctx in sorted({k[0] for k in LOWCOV}):
        P(f"  {ctx}: {LOWCOV[(ctx, 'low')]} of {LOWCOV[(ctx, 'all')]}")
    R.close()


BM = ("parasitic", "parasitic_xfam", "parasitic_same", "noncopier", "self", "mutual_all")


def boom_section(P, out, ws, dup, X, cond, name, VI, PC, SR):
    """the control for the death run-up: the same 'rose by the peak' test on booms that did not end
    in extinction, within peak-size strata; trajectories around the peak for both. Every world
    (no dedup, 15 Dec 2026)."""
    from scipy.stats import fisher_exact
    B = []; other = collections.Counter()
    for n in ws:
        x = X[n]; c = cond[n]
        for b in x["booms"]:
            if b["fate"] not in ("fatal", "survived"):
                other[b["fate"]] += 1
        bb = [b for b in x["booms"] if b["fate"] in ("fatal", "survived")]
        t0 = min(b["tp"] for b in bb) if bb else None
        for b in bb:
            row = dict(world=n, cond=name(c), irrel=ir_rel(c), world_fate="extinct" if x["kind"] == "death" else "alive",
                       fate=b["fate"], P=b["P"], tp=b["tp"], first=int(b["tp"] == t0), dup=dup.get(n, ""))
            for k, t in b["pts"].items():
                m = point(x, t, c, PC, SR, VI, "boom" if k in ("up50", "peak") else None) or {}
                for cl in BM:
                    row[f"{cl}@{k}"] = m.get(cl)
                row[f"pop@{k}"] = b["pop"][k] / b["P"]
            for cl in BM[:4]:
                u, v = row.get(f"{cl}@up50"), row.get(f"{cl}@peak")
                row[f"rose_{cl}"] = None if u is None or v is None else int(v >= u + 0.10)
                row[f"d_{cl}"] = None if u is None or v is None else v - u
            B.append(row)
    # peak-size strata: the arm's own quartiles of boom peaks (fatal and survived pooled; 15 Dec
    # 2026, replacing the fixed 4000/6000/8000/10000)
    qs = sorted(r["P"] for r in B)
    edges = [0] + sorted({qs[len(qs) * i // NQ] for i in range(1, NQ)} if qs else set()) + [10 ** 9]
    sbin = lambda Pk: next(i for i in range(len(edges) - 1) if edges[i] <= Pk < edges[i + 1])
    bins = lambda i: f"[{edges[i]}, {edges[i + 1] if edges[i + 1] < 10 ** 9 else 'inf'})"
    for r in B:
        r["pbin"] = sbin(r["P"])
    keys = sorted({k for r in B for k in r}, key=lambda k: (k not in ("world", "cond", "irrel", "world_fate", "fate", "P", "pbin", "tp", "first", "dup"), k))
    with open(os.path.join(out, "booms.tsv"), "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in B:
            f.write("\t".join("" if r.get(k) is None else (f"{r[k]:.4f}" if isinstance(r[k], float) else str(r[k])) for k in keys) + "\n")
    fat = [r for r in B if r["fate"] == "fatal"]
    sv = [r for r in B if r["fate"] == "survived"]
    sva = [r for r in sv if r["world_fate"] == "alive"]; sve = [r for r in sv if r["world_fate"] == "extinct"]

    def frac(rs, k):
        v = [r[k] for r in rs if r.get(k) is not None]
        return f"{sum(v)}/{len(v)}"

    def line(label, rs):
        return (f"{label:<40} {len(rs):>5} {len({r['world'] for r in rs}):>5} {med([r['P'] for r in rs], '{:.0f}'):>6} | "
                + " ".join(f"{frac(rs, 'rose_' + cl):>9}" for cl in BM[:4]) + " | "
                + " ".join(f"{med([r.get('d_' + cl) for r in rs]):>6}" for cl in BM[:4]))
    P("\n=== Boom control: does the parasite rise separate fatal from survived booms? (every world) ===")
    P(f"boom = a population maximum over +-{BOOMHALF // 1000}k steps, >= {BOOMMIN} molecules, risen from below half of it within "
      f"{BOOMBACK // 1000}k (an extinct world's population is taken as 0 for {BOOMHALF // 1000}k after extinction so a late boom "
      f"can be confirmed). fatal = the boom whose fall ends in extinction: its peak within {FATALWIN // 1000}k of extinction, and "
      "after it the population falls below half the peak and never rises above half again (the earliest such boom of the world); "
      "survived = a boom after which the population recovers above half its peak, and every boom of a surviving world. "
      "rose = share at the peak >= share at up50 + 0.10")
    P(f"excluded booms: {dict(other) or 'none'} (fall = a later boom inside a fatal fall; unresolved = an extinct world's boom that "
      f"never recovered but peaked more than {FATALWIN // 1000}k before extinction)")
    nofat = [n for n in ws if X[n]["kind"] == "death" and not any(b["fate"] == "fatal" for b in X[n]["booms"])]
    P(f"extinct worlds without a fatal boom: {len(nofat)} of {sum(1 for n in ws if X[n]['kind'] == 'death')}")
    hd = (f"{'booms':<40} {'n':>5} {'worlds':>5} {'P med':>6} | rose by peak: parasitic  crossfam  samefam  noncop | "
          f"median change up50->peak: para crossf samef noncop")
    P(hd)
    for label, rs in (("fatal", fat), ("survived, all", sv), ("survived, surviving worlds", sva), ("survived, extinct worlds", sve),
                      ("fatal, world's first boom", [r for r in fat if r["first"]]),
                      ("survived, world's first boom", [r for r in sv if r["first"]])):
        P(line(label, rs))
    xa = [r["rose_parasitic"] for r in fat if r["first"] and r.get("rose_parasitic") is not None]
    xb = [r["rose_parasitic"] for r in sv if r["first"] and r.get("rose_parasitic") is not None]
    if xa and xb:
        P(f"first booms, parasitic share rose by the peak: fatal {sum(xa)}/{len(xa)} vs survived {sum(xb)}/{len(xb)}, Fisher p "
          f"{fisher_exact([[sum(xa), len(xa) - sum(xa)], [sum(xb), len(xb) - sum(xb)]])[1]:.3g} (pooled over conditions and peak "
          "sizes, which share seeds: descriptive; the stratified CMH below is the test)")
    from scipy.stats import chi2

    def cmh(rs, cl):
        """rs: booms; strata (cond, peak quartile); 2x2 per stratum: fatal/survived x rose/not"""
        S = collections.defaultdict(lambda: [0, 0, 0, 0])
        for r in rs:
            v = r.get(f"rose_{cl}")
            if v is None:
                continue
            S[(r["cond"], r["pbin"])][(0 if r["fate"] == "fatal" else 2) + (0 if v else 1)] += 1
        num = den = va = ea = sa = 0.0; inf = []
        for k, (a_, b_, c_, d_) in sorted(S.items()):
            n = a_ + b_ + c_ + d_
            if a_ + b_ == 0 or c_ + d_ == 0 or n < 2:
                continue
            inf.append((k, a_, b_, c_, d_))
            sa += a_; ea += (a_ + b_) * (a_ + c_) / n
            va += (a_ + b_) * (c_ + d_) * (a_ + c_) * (b_ + d_) / (n * n * (n - 1))
            num += a_ * d_ / n; den += b_ * c_ / n
        if not inf or va == 0:
            return inf, None, None
        stat = max(0.0, abs(sa - ea) - 0.5) ** 2 / va
        return inf, (num / den if den else float("inf")), chi2.sf(stat, 1)

    P(f"\npeak-size strata (this arm's boom-peak quartiles): {[bins(i) for i in range(len(edges) - 1)]}")
    for label, rs in (("first booms (one per world)", [r for r in B if r["first"]]), ("all booms", B)):
        P(f"\nStratified by condition x peak quartile ({label}); Cochran-Mantel-Haenszel "
          "(continuity-corrected), only strata holding both fatal and survived booms:")
        for cl in ("parasitic", "parasitic_xfam", "noncopier"):
            inf, orr, p = cmh(rs, cl)
            fa = sum(x[1] for x in inf); fn = sum(x[1] + x[2] for x in inf)
            sa_ = sum(x[3] for x in inf); sn = sum(x[3] + x[4] for x in inf)
            P(f"  rose_{cl}: {len(inf)} informative strata; within them fatal {fa}/{fn} vs survived {sa_}/{sn}; "
              f"MH odds ratio {'-' if orr is None else f'{orr:.3g}'}, p {'-' if p is None else f'{p:.3g}'}")
        inf, _, _ = cmh(rs, "parasitic")
        P("  strata (parasitic rose by the peak): condition, peak bin: fatal rose/n | survived rose/n")
        for (c, i), a_, b_, c_, d_ in inf:
            P(f"    {c} {bins(i):<18} {a_:>3}/{a_ + b_:<3} | {c_:>3}/{c_ + d_:<3}")
        if label.startswith("all"):
            P("  (booms of one world are not independent; the first-boom test is the clean one)")
    ff = [r for r in fat if r["first"]]; sf = [r for r in sv if r["first"]]
    P("\nfirst booms only (one per world), by peak quartile (conditions pooled: descriptive); Fisher exact two-sided:")
    for i in range(len(edges) - 1):
        a = [r for r in ff if r["pbin"] == i]; b = [r for r in sf if r["pbin"] == i]
        ln = f"  P {bins(i)}: fatal {len(a):>3}, survived {len(b):>3} |"
        for cl in ("parasitic", "parasitic_xfam", "parasitic_same", "noncopier"):
            x = [r[f"rose_{cl}"] for r in a if r.get(f"rose_{cl}") is not None]
            y = [r[f"rose_{cl}"] for r in b if r.get(f"rose_{cl}") is not None]
            p = fisher_exact([[sum(x), len(x) - sum(x)], [sum(y), len(y) - sum(y)]])[1] if x and y else float("nan")
            ln += f" {cl} {sum(x)}/{len(x)} vs {sum(y)}/{len(y)} (p {p:.2g}) |"
        P(ln)
    for rs_f, rs_s, fn_, what in ((ff, sf, "boom_trajectories_first.png", "first booms"), (fat, sv, "boom_trajectories.png", "all booms")):
        try:
            plot_booms(rs_f, rs_s, edges, os.path.join(out, fn_), what)
            P(f"trajectories ({what}, one row per peak quartile, both fates): {os.path.join(out, fn_)} "
              f"(an offset is drawn only where >= {TRAJMIN:.0%} of the group's booms in that quartile have a value)")
        except Exception as e:
            P(f"{what} plot failed: {e}")


def plot_booms(fat, sv, edges, path, what):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    panels = [("pop", "population / peak"), ("parasitic", "parasitic share"), ("parasitic_xfam", "parasitic, cross-family"),
              ("parasitic_same", "parasitic, same-family"), ("noncopier", "non-copier molecule share")]
    offs = [o for o in TRAJ]
    lab = lambda o: "peak" if o == 0 else f"o{o}"
    nb = len(edges) - 1
    fig, axs = plt.subplots(nb, len(panels), figsize=(3.1 * len(panels), 2.6 * nb), sharex=True, constrained_layout=True, squeeze=False)
    for i in range(nb):
        hi = edges[i + 1] if edges[i + 1] < 10 ** 9 else "inf"
        fi = [r for r in fat if r["pbin"] == i]; si = [r for r in sv if r["pbin"] == i]
        for j, (k, title) in enumerate(panels):
            ax = axs[i][j]
            for rs, col, nm in ((si, "#257de0", f"survived (n={len(si)})"), (fi, "#f47230", f"fatal (n={len(fi)})")):
                xs, md, q1, q3 = [], [], [], []
                for o in offs:
                    v = [r.get(f"{k}@{lab(o)}") for r in rs]
                    v = [z for z in v if z is not None]
                    if len(v) >= int(os.environ.get("MINPLOT", "5")) and len(v) >= TRAJMIN * len(rs):
                        xs.append(o / 1000); md.append(np.median(v)); q1.append(np.percentile(v, 25)); q3.append(np.percentile(v, 75))
                ax.fill_between(xs, q1, q3, color=col, alpha=0.18, linewidth=0)
                ax.plot(xs, md, color=col, linewidth=2, label=nm)
            ax.axvline(0, color="#9c9c9c", linewidth=0.8)
            ax.set_title(f"{title}" + (f"\npeak [{edges[i]}, {hi})" if j == 0 else ""), fontsize=8, loc="left")
            if i == nb - 1:
                ax.set_xlabel("steps from peak (thousands)", fontsize=8)
            ax.tick_params(labelsize=7); ax.grid(alpha=0.25, linewidth=0.5)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            if j == 0:
                ax.legend(fontsize=6, frameon=False, loc="lower center")
    fig.suptitle(f"{what}: shares around population peaks (median, IQR band), one row per peak-size quartile of this arm's booms; "
                 "shares of productive reactions over the 5k steps up to each point", fontsize=8)
    fig.savefig(path, dpi=110)


def plot_heat(heat, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import LogNorm
    order = ["I2R2W2F2", "I1R2W2F2", "I2R0W1F1", "I2R0W2F1", "I2R0W1F2", "I2R0W2F2"]
    cs = [c for c in order if c in heat] + sorted(c for c in heat if c not in order)
    fig, axs = plt.subplots(len(cs), 1, figsize=(9, 2.1 * len(cs)), sharex=True, constrained_layout=True)
    for ax, c in zip(np.atleast_1d(axs), cs):
        ts, M, k = heat[c]
        A = np.array(M).T[1:81]
        im = ax.imshow(np.maximum(A, 1e-4), aspect="auto", origin="lower", cmap="viridis", norm=LogNorm(1e-4, 1),
                       extent=[ts[0] / 1e6, ts[-1] / 1e6, 0.5, 80.5])
        ax.set_ylabel("length"); ax.set_title(f"{c} ({k} surviving worlds)", fontsize=9, loc="left")
    np.atleast_1d(axs)[-1].set_xlabel("step (millions)")
    fig.colorbar(im, ax=axs, label="share of molecules (mean over worlds)", shrink=0.6)
    fig.savefig(path, dpi=130)


def main():
    cmd, root, out = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(out, exist_ok=True)
    if cmd == "nulls":
        cmd_nulls(root, out)
    elif cmd == "run":
        cmd_run(root, out)
    else:
        sys.exit("usage: t2_analysis.py nulls|run ROOT OUT")
    print("done", flush=True)


if __name__ == "__main__":
    main()
