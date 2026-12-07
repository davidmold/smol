#!/usr/bin/env python3
"""Gate G3 (docs/b2b_durability.md section 3): check V_DECAY_CHEM runs made with V_DEBUG 1 against
the spec, from their debug logs alone. Written from the spec and the debug log format
(smol-gpu/src/ves.rs: Debug::dump, dump_strands, records; kernels/vesicles.cu R_* numbers), not
from the kernel code.

    check_b2b.py RUN_DIR [RUN_DIR ...]                       invariants + statistics (one arm)
    check_b2b.py --fillers EXPECTED.tsv RUN_DIR [RUN_DIR ...]   also the filler weights

The spec's rules (section 2): symbol weights S^u, u uniform in -1..1 (xoshiro256++ seeded by
splitmix64 from V_DECAY_CHEM_SEED, one draw per symbol in alphabet order, u = 2 f64 - 1),
normalised to mean 1; a molecule's weight is the mean weight of its strand's symbols (or its
filler override); a vesicle's w is the mean of its molecules' weights after the reactions; it dies
with probability min(1, V_DECAY w_d / w_seed), w_d its own w (coupled) or a uniformly random other
occupied vesicle's (decoupled); w_seed is the first AGENT's weight.

Log lines used, per step t: S1 t v k:slot:state:partner[:h] (membership after the reactions),
W1 t v k:strand:override (strand, f32 override bits in hex or -), R t 13 v 0 w_lo w_hi donor p_lo
p_hi died (each occupied vesicle's death roll; donor -1 when coupled), R t 3 v k slot cell (a
molecule of a vesicle that died).

Invariants: the symbol table equals the spec's (and decay_weights.tsv); every occupied vesicle
(S1) is rolled once and only those; the logged w equals the w recomputed from W1 to 1e-9; the
logged p equals min(1, V_DECAY w_donor / w_seed) to 1e-12 (relative); the donor is -1 when coupled,
a different occupied vesicle when decoupled; the vesicles with death records are exactly those
logged as died. Statistics (arm pooled): deaths against predicted p in deciles of p (chi-square,
p > 0.01); decoupled: donor rank (among the other occupied vesicles, index order) uniform
(chi-square pooled over the number occupied, p > 0.01), and own w does not predict death given p
(stratified by decile of p, own w above / below the stratum median: observed minus expected
deaths in the upper half, z test; reported).
Fillers (--fillers, rows "slot override_hex" of the knockout checkpoint): every listed molecule
keeps exactly that override for as long as its slot holds a filler strand, through divisions,
migration and resume; no other molecule ever has an override; overrides only disappear.
"""
import gzip, math, os, struct, sys
from collections import defaultdict

KEY = b"ABC$DEF%GH^IJK?LMN}OPQ>RST=UVWXYZ"
M64 = (1 << 64) - 1

def mix64(z):
    z = (z + 0x9E3779B97F4A7C15) & M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)

def rotl(x, k):
    return ((x << k) | (x >> (64 - k))) & M64

def spec_table(S, seed):
    s = [mix64((seed + k * 0x9E3779B97F4A7C15) & M64) for k in range(4)]
    def nxt():
        r = (rotl((s[0] + s[3]) & M64, 23) + s[0]) & M64
        t = (s[1] << 17) & M64
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45)
        return r
    w = [1.0] * 256
    raw = []
    for c in KEY:
        u = ((nxt() >> 11) * (1.0 / (1 << 53))) * 2.0 - 1.0
        raw.append((c, S ** u))
    mean = sum(x for _, x in raw) / len(KEY)
    for c, x in raw:
        w[c] = x / mean
    return w

def conf(run):
    c = {}
    agents = []
    for l in open(os.path.join(run, "run.conf")):
        p = l.split()
        if len(p) >= 2 and not l.startswith(("%", "#")):
            c[p[0]] = p[1]
            if p[0] == "AGENT":
                agents.append(p[1])
    g = lambda k, d: type(d)(float(c[k])) if k in c else d
    return dict(cap=g("V_CAP", 40), vdecay=g("V_DECAY", 0.0002), S=g("V_DECAY_CHEM", 0.0), seed=g("V_DECAY_CHEM_SEED", 1),
                dec=g("V_DECAY_CHEM_DECOUPLE", 0), agent=agents[0] if agents else None)

def f64(lo, hi):
    return struct.unpack("<d", struct.pack("<II", lo & 0xffffffff, hi & 0xffffffff))[0]

def f32(hexs):
    return struct.unpack("<f", struct.pack("<I", int(hexs, 16)))[0]

def mol_weight(tab, strand, ov):
    if ov != "-":
        return f32(ov)
    if not strand:
        return 1.0
    return sum(tab[c] for c in strand.encode()) / len(strand)

def steps(path):
    cur, S1, W1, R = None, {}, {}, []
    with gzip.open(path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            t = int(p[1])
            if t != cur:
                if cur is not None:
                    yield cur, S1, W1, R
                cur, S1, W1, R = t, {}, {}, []
            if p[0] == "R":
                R.append([int(x) for x in p[2:]])
            elif p[0] == "S1":
                v = int(p[2])
                for m in p[3:]:
                    q = m.split(":")
                    S1[(v, int(q[0]))] = int(q[1])   # slot label
            elif p[0] == "W1":
                v = int(p[2])
                for m in p[3:]:
                    k, rest = m.split(":", 1)
                    strand, ov = rest.rsplit(":", 1)
                    W1[(v, int(k))] = (strand, ov)
    if cur is not None:
        yield cur, S1, W1, R

def chisq(obs, exp, minexp=5.0):
    o2, e2, ao, ae = [], [], 0.0, 0.0
    for o, e in zip(obs, exp):
        ao += o; ae += e
        if ae >= minexp:
            o2.append(ao); e2.append(ae); ao = ae = 0.0
    if ae > 0:
        if e2: o2[-1] += ao; e2[-1] += ae
        else: o2.append(ao); e2.append(ae)
    return sum((o - e) ** 2 / e for o, e in zip(o2, e2)), len(o2)

def sf(x, df):
    from scipy import stats
    return stats.chi2.sf(x, df) if df > 0 else 1.0

def check_run(run, stats, fillers):
    c = conf(run)
    errs = []
    def err(t, msg):
        if len(errs) < 20: errs.append(f"step {t}: {msg}")
    tab = spec_table(c["S"], c["seed"])
    # the file's table and w_seed
    ftab, fseed = {}, None
    for l in open(os.path.join(run, "decay_weights.tsv")):
        p = l.rstrip("\n").split("\t")
        if p[0] == "# w_seed":
            fseed = float(p[1])
        elif len(p) == 2 and p[0] != "symbol":
            ftab[p[0]] = float(p[1])
    for ch in KEY:
        if abs(ftab.get(chr(ch), -1) - tab[ch]) > 1e-12 * tab[ch]:
            err(0, f"decay_weights.tsv {chr(ch)} {ftab.get(chr(ch))} vs spec {tab[ch]}")
    w_seed = sum(tab[x] for x in c["agent"].encode()) / len(c["agent"])
    if fseed is None or abs(fseed - w_seed) > 1e-12:
        err(0, f"w_seed {fseed} vs spec {w_seed}")
    dec = bool(c["dec"])
    ov_of = {}           # filler slot -> override hex (expected; --fillers)
    if fillers:
        for l in open(fillers):
            p = l.split()
            if len(p) == 2:
                ov_of[int(p[0])] = p[1]
    seen_ov = {}         # slot -> override seen
    n_ov_prev = None
    nsteps = 0
    for t, S1, W1, R in steps(os.path.join(run, "vdebug.tsv.gz")):
        nsteps += 1
        if set(S1) != set(W1):
            err(t, "S1 and W1 list different molecules")
        occ = sorted({v for v, k in S1})
        # recompute w per vesicle (sub-slot order)
        wre = {}
        for v in occ:
            ks = sorted(k for vv, k in W1 if vv == v)
            ws = [mol_weight(tab, *W1[(v, k)]) for k in ks]
            wre[v] = sum(ws) / len(ws)
        rolls = [r for r in R if r[0] == 13]
        died_rec = {r[1] for r in R if r[0] == 3}
        if sorted(r[1] for r in rolls) != occ:
            err(t, f"rolled vesicles {sorted(r[1] for r in rolls)[:8]}... vs occupied {occ[:8]}...")
            continue
        logged = {r[1]: (f64(r[3], r[4]), r[5], f64(r[6], r[7]), r[8]) for r in rolls}
        died_log = {v for v, x in logged.items() if x[3]}
        if died_log != died_rec:
            err(t, f"died flags {sorted(died_log)} vs death records {sorted(died_rec)}")
        for v in occ:
            w, donor, p, d = logged[v]
            if abs(w - wre[v]) > 1e-9:
                err(t, f"vesicle {v}: logged w {w!r}, recomputed {wre[v]!r}")
            if dec:
                if donor in (-1, v) or donor not in wre:
                    if not (donor == v and len(occ) == 1):
                        err(t, f"vesicle {v}: donor {donor} is not another occupied vesicle")
                        continue
                wd = wre[donor] if donor in wre else wre[v]
                others = [x for x in occ if x != v]
                if donor in others:
                    stats["rank"][len(others)][others.index(donor)] += 1
            else:
                if donor != -1:
                    err(t, f"vesicle {v}: coupled but donor {donor}")
                wd = wre[v]
            pre = min(1.0, c["vdecay"] * wd / w_seed)
            if abs(p - pre) > 1e-12 * max(pre, 1e-300):
                err(t, f"vesicle {v}: logged p {p!r}, predicted {pre!r}")
            stats["rolls"].append((p, d, wre[v]))
        # fillers: overrides only on listed slots, constant, only disappearing
        slot_at = S1
        n_ov = 0
        for key, (strand, ov) in W1.items():
            if ov == "-":
                continue
            n_ov += 1
            slot = slot_at[key]
            if fillers:
                if slot not in ov_of:
                    err(t, f"molecule {slot} has override {ov} but was not a filler")
                elif ov_of[slot] != ov:
                    err(t, f"filler {slot}: override {ov}, expected {ov_of[slot]}")
            if seen_ov.setdefault(slot, ov) != ov:
                err(t, f"filler {slot}: override changed {seen_ov[slot]} -> {ov}")
        if n_ov_prev is not None and n_ov > n_ov_prev:
            err(t, f"overrides rose {n_ov_prev} -> {n_ov}")
        n_ov_prev = n_ov
        stats["ov_counts"].append(n_ov)
        # divisions and migrations moving fillers (for the record)
        for r in R:
            if r[0] == 5 and r[4] == 1:          # R_DIVM: member to B
                if slot_at.get((r[1], r[2])) in seen_ov:
                    stats["filler_to_B"] += 1
            if r[0] == 12 and r[7] != -1:         # R_MIGU swapped (target unit found)
                stats["mig_swaps"] += 1
    return errs, nsteps

def main():
    a = sys.argv[1:]
    fillers = None
    if a and a[0] == "--fillers":
        fillers, a = a[1], a[2:]
    stats = dict(rolls=[], rank=defaultdict(lambda: defaultdict(int)), ov_counts=[], filler_to_B=0, mig_swaps=0)
    ok = True
    decs = set()
    for run in a:
        errs, n = check_run(run, stats, fillers)
        decs.add(conf(run)["dec"])
        ok &= not errs
        print(f"G3 {run}: {n} steps, {'PASS' if not errs else 'FAIL'}")
        for e in errs:
            print("    " + e)
    print(f"G3 invariants, {len(a)} runs: {'PASS' if ok else 'FAIL'}")
    sok = True
    rolls = stats["rolls"]
    if rolls:
        rs = sorted(rolls, key=lambda r: r[0])
        n = len(rs); B = 10
        obs, exp, var = [], [], []
        for b in range(B):
            part = rs[b * n // B:(b + 1) * n // B]
            obs.append(sum(r[1] for r in part)); exp.append(sum(r[0] for r in part))
        x, nb = chisq(obs, exp)
        p = sf(x, nb)
        sok &= p > 0.01
        print(f"G3s deaths vs predicted p, {n} rolls, {sum(obs)} deaths (expected {sum(exp):.1f}), deciles of p "
              f"[{rs[0][0]:.3g} .. {rs[-1][0]:.3g}]: chi-square {x:.1f} df {nb} p {p:.3f}")
        print("     by decile (observed / expected): " + " ".join(f"{o}/{e:.1f}" for o, e in zip(obs, exp)))
    if 1 in decs:
        X = DF = 0; tot = 0
        for m, h in stats["rank"].items():
            cnt = sum(h.values()); tot += cnt
            if m > 1:
                x, nb = chisq([h[i] for i in range(m)], [cnt / m] * m)
                X += x; DF += nb - 1
        p = sf(X, DF)
        sok &= p > 0.01
        print(f"G3s donor rank, {tot} decoupled rolls: pooled chi-square {X:.1f} df {DF} p {p:.3f}")
        # own w given p: deciles of p, own w above vs below the stratum median
        rs = sorted(rolls, key=lambda r: r[0])
        n = len(rs); O = E = V = 0.0
        for b in range(10):
            part = rs[b * n // 10:(b + 1) * n // 10]
            if not part:
                continue
            med = sorted(r[2] for r in part)[len(part) // 2]
            hi = [r for r in part if r[2] > med]
            O += sum(r[1] for r in hi); E += sum(r[0] for r in hi); V += sum(r[0] * (1 - r[0]) for r in hi)
        z = (O - E) / math.sqrt(V) if V > 0 else 0.0
        pz = math.erfc(abs(z) / math.sqrt(2))
        print(f"G3s decoupled: deaths among rolls with own w above the stratum median: {O:.0f} observed, {E:.1f} predicted from p; z {z:+.2f}, p {pz:.3f} (reported)")
    if fillers:
        print(f"G3 fillers: overrides per step from {stats['ov_counts'][0] if stats['ov_counts'] else 0} to "
              f"{stats['ov_counts'][-1] if stats['ov_counts'] else 0}; filler molecules sent to daughter B {stats['filler_to_B']} times; migration swaps {stats['mig_swaps']}")
    print(f"G3s statistics: {'PASS' if sok else 'FAIL'}")
    sys.exit(0 if ok and sok else 1)

main()
