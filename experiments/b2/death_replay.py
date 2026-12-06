#!/usr/bin/env python3
"""Replay a V_DEBUG run's vesicle-death draws from RANDSEED, independently of the simulator, and
compare them with the logged deaths (the V3s (c) follow-up, docs/b2_vesicles.md sections 3, 7).

    death_replay.py RUN_DIR [RUN_DIR ...]

The spec's draws (section 3): per step one world-RNG draw (the step key, xoshiro256++ seeded
through splitmix64 from RANDSEED), then the colour order (Fisher-Yates, below(i + 1) for
i = ncol - 1 .. 1), then on V_SHUFFLE / V_MIGRATE (m > 0) steps one more draw (that event's
seed). Vesicle v's death draw is the first f64 of the stream seeded by
mix64(key ^ mix64(3 << 56 ^ v)); it dies if that is below V_DECAY. Every occupied vesicle (in
the S1 dump) is rolled. Prints, per run: predicted vs logged deaths (they must agree exactly),
and the death draws' uniformity (KS on all occupied rolls; the fraction below V_DECAY on
migration-adjacent and other steps).
"""
import gzip, math, os, sys
from collections import defaultdict

M64 = (1 << 64) - 1
G = 0x9E3779B97F4A7C15

def mix64(z):
    z = (z + G) & M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)

def rotl(x, k):
    return ((x << k) | (x >> (64 - k))) & M64

class X:
    def __init__(self, seed):
        self.s = [mix64((seed + k * G) & M64) for k in range(4)]
    def u64(self):
        s = self.s
        r = (rotl((s[0] + s[3]) & M64, 23) + s[0]) & M64
        t = (s[1] << 17) & M64
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45)
        return r
    def f64(self):
        return (self.u64() >> 11) * (1.0 / (1 << 53))
    def below(self, n):
        return min(int(self.f64() * n), n - 1)

def conf(run):
    c = {}
    for l in open(os.path.join(run, "run.conf")):
        p = l.split()
        if len(p) >= 2 and not l.startswith(("%", "#")):
            c[p[0]] = p[1]
    return c

def ncolours(gx, gy, S=3):
    ax = lambda n: S + (n - S * (n // S)) if n // S else n
    return ax(gx) * ax(gy)

def log_steps(run):
    """t -> (occupied vesicles after the reactions, vesicles that died)"""
    occ, died = defaultdict(set), defaultdict(set)
    with gzip.open(os.path.join(run, "vdebug.tsv.gz"), "rt") as f:
        for l in f:
            if l.startswith("S1\t"):
                p = l.split("\t", 3)
                occ[int(p[1])].add(int(p[2]))
            elif l.startswith("R\t"):
                p = l.split("\t", 4)
                if p[2] == "3":
                    died[int(p[1])].add(int(p[3]))
    return occ, died

def main():
    pooled = defaultdict(lambda: [0, 0])
    allu = []
    for run in sys.argv[1:]:
        c = conf(run)
        g = lambda k, d: type(d)(float(c[k])) if k in c else d
        seed, gx, gy, vd = g("RANDSEED", 1), g("VGRIDX", 20), g("VGRIDY", 20), g("V_DECAY", 0.0002)
        shuf, mig, mf = g("V_SHUFFLE", 0), g("V_MIGRATE", 0), g("V_MIGRATE_FRAC", 1.0)
        ncol = ncolours(gx, gy)
        occ, died = log_steps(run)
        last = max(occ)
        r = X(seed)
        bad = 0; pred = logged = rolls = 0
        for t in range(1, last + 1):
            key = r.u64()
            for i in range(ncol - 1, 0, -1):
                r.below(i + 1)
            if (shuf and t % shuf == 0) or (mig and mf > 0 and t % mig == 0):
                r.u64()
            ev = shuf or mig
            # steps since the last mixing event (0 = an event step; its deaths come before it)
            ph = "event step" if ev and t % ev == 0 else ("1-10 after" if ev and 0 < t % ev <= 10 else "other")
            pd = set()
            for v in occ.get(t, ()):
                q = X(mix64(key ^ mix64((3 << 56) ^ v)))
                u = q.f64()
                allu.append(u)
                rolls += 1
                pooled[ph][0] += 1
                if u < vd:
                    pd.add(v); pooled[ph][1] += 1
            lg = died.get(t, set())
            if pd != lg:
                bad += 1
                if bad <= 3:
                    print(f"  {run} step {t}: predicted deaths {sorted(pd)}, logged {sorted(lg)}")
            pred += len(pd); logged += len(lg)
        mu, sd = rolls * vd, math.sqrt(rolls * vd * (1 - vd))
        print(f"{run}: steps {last}, rolls {rolls}, deaths predicted {pred}, logged {logged}, steps disagreeing {bad}; "
              f"z vs V_DECAY {(logged - mu) / sd:+.2f}")
    # uniformity of all the death draws
    allu.sort(); n = len(allu)
    D = max(max((i + 1) / n - u, u - i / n) for i, u in enumerate(allu))
    lam = (math.sqrt(n) + 0.12 + 0.11 / math.sqrt(n)) * D
    pks = 2 * sum((-1) ** (k - 1) * math.exp(-2 * k * k * lam * lam) for k in range(1, 100))
    print(f"all runs: {n} death draws, KS D {D:.5f} p {min(max(pks, 0), 1):.3f}")
    for ph, (k, d) in sorted(pooled.items()):
        print(f"  {ph}: {d} deaths in {k} rolls = {d / max(k, 1):.6f}")

if __name__ == "__main__":
    main()
