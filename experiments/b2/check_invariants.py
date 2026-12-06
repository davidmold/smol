#!/usr/bin/env python3
"""Gates V3 and V3s (docs/b2_vesicles.md section 5), and the gates of section 7's switches
(V_BREAK, V_MIGRATE): check VESICLES runs made with V_DEBUG 1 against the spec, from their
debug logs alone.

    check_invariants.py RUN_DIR [RUN_DIR ...]

Written from the spec (section 2) and the debug log's format (smol-gpu/src/ves.rs, Debug), not
from the kernels. For every step it replays the vesicle rules on the logged membership and checks
the result, then tests the logged random choices against their distributions.

The log (vdebug.tsv.gz), per step t (cells counted within the world, vesicle = cell // V_CAP):
  S1 t v k:slot:state:partner:h ...        membership after the reaction phase
  S2 t v k:slot:species:state:partner:key:h  at the end of the step (key: a free molecule's
                                           sequence key, low word; - when bound; h: a bound
                                           molecule's reaction state, hashed; older logs lack h)
  R t kind v seq x0..x12                   events (-1: none):
     1 death roll: x0 occupied vesicles, x1 deaths       2 colour order (13 per record, seq chunk)
     3 a molecule of dying v: x0 slot, x1 cell            4 division of v: x0 phase, x1 u, x2 u was
       occupied, x3 molecules to B, x4 empty neighbours m, x5.. the m empty neighbours
     5 member seq of dividing v: x0 slot, x1 to B, x2 cell after, x3 state before (1 F, 2 A,
       3 P), x4 partner's slot                            6 molecule of the neighbour replaced
       by v's daughter: x0 slot, x1 cell                  7 shuffle: x0 molecules
     8 shuffle, rank seq: x0 slot, x1 cell before, x2 cell after
     9 product of an action in v: x0 cell placed (-1 lost), x1 v's molecules before, x2 maker's cell
    10 V_BREAK: x0 molecules that were bound
    11 V_MIGRATE event: x0 units, x1 chosen, x2 swaps, x3 skips, x4 occupied vesicles
    12 a chosen unit, in v, seq its rank among the chosen: x0 size, x1 x2 its cells (x2 -1: free),
       x3 target vesicle, x4 x5 the target unit's cells (-1: skipped), x6 tries, x7 its rank in
       unit order (the free and active molecules in cell order)
and vdebug_partner.tsv: partner choices (eligible n, rank of the chosen one, count).

Invariants (V3): no vesicle exceeds V_CAP; every bond is within one vesicle (and reciprocal); each
molecule is in exactly one vesicle (slot labels unique); molecules do not move in the reaction
phase, and a new molecule is a product placed there; products land in the maker's vesicle or are
lost, and lost only from a full vesicle; deaths remove exactly the molecules of the vesicles
concerned, and every occupied vesicle is rolled; every full vesicle not overwritten or made this
step divides in its colour's phase, and no other; division conserves molecules (apart from the
replaced neighbour's, which are removed exactly); daughter B goes to an empty Moore neighbour if
there is one, else replaces a neighbour; no bond survives a division or shuffle; same-colour
divisions are at least 3 apart (no shared neighbour); a shuffle moves every molecule (a bijection
of the occupied cells: every vesicle keeps its count, the molecules are the same); the replay
gives exactly the logged end-of-step membership; the counters in vesicles.tsv agree. Section 7:
a break frees every molecule and moves none; a migration swaps units (a free molecule, or a
bound pair, active to active's cell) between distinct occupied vesicles, same size with same
size, the chosen units in unit order, each at most once, a skip only after 10 tries (or with one
occupied vesicle), so every vesicle keeps its count and no bond crosses vesicles; a molecule
bound at the end of a step was bound after the reactions, with the same reaction state (h). Added to
the spec's list: species labels match sequences (a free molecule's species is its sequence's:
over the run, one key per species id and one id per key; SPECIESFORGET is off in these runs).

Statistics (V3s, all runs pooled, chi-square p > 0.01 required): (a) daughter B's share is
Binomial(V_CAP, 1/2); (b) B's vesicle is uniform over the empty neighbours; (c) vesicle deaths
per occupied vesicle-step lie in the 99% binomial interval for V_DECAY; (d) partner choice is
uniform over the eligible molecules; (e, V_MIGRATE) the chosen units per event are
Binomial(units, V_MIGRATE_FRAC) (all of them at 1, none at 0).
"""
import gzip, math, os, sys
from collections import defaultdict

ST = {"F": 1, "A": 2, "P": 3}

def conf(run):
    c = {}
    for l in open(os.path.join(run, "run.conf")):
        p = l.split()
        if len(p) >= 2 and not l.startswith(("%", "#")):
            c[p[0]] = p[1]
    g = lambda k, d: type(d)(float(c[k])) if k in c else d
    return dict(vgx=g("VGRIDX", 20), vgy=g("VGRIDY", 20), cap=g("V_CAP", 40), vdecay=g("V_DECAY", 0.0002),
                shuffle=g("V_SHUFFLE", 0), copyevery=g("COPYEVERY", 1000), brk=g("V_BREAK", 0),
                mig=g("V_MIGRATE", 0), mfrac=g("V_MIGRATE_FRAC", 1.0))

def axis_colours(n, S=3):
    full = S * (n // S)
    if full == 0:
        return list(range(n)), n
    return [i % S if i < full else S + (i - full) for i in range(n)], S + (n - full)

def colour_of(vgx, vgy):
    """Colour of each vesicle: spec section 2 (the axis_colours rule at spacing 3, colour
    cx * ny + cy, as PHASED numbers the colours of a grid)."""
    cx, nx = axis_colours(vgx)
    cy, ny = axis_colours(vgy)
    return [cx[v % vgx] * ny + cy[v // vgx] for v in range(vgx * vgy)], nx * ny

def tdist(a, b, vgx, vgy):
    dx = abs(a % vgx - b % vgx); dy = abs(a // vgx - b // vgx)
    return max(min(dx, vgx - dx), min(dy, vgy - dy))

def moore(v, vgx, vgy):
    x, y = v % vgx, v // vgx
    return [((y + dy) % vgy) * vgx + (x + dx) % vgx for dy in (-1, 0, 1) for dx in (-1, 0, 1) if dx or dy]

# ---- chi-square tail (regularized upper incomplete gamma), no scipy needed ----
def gammq(a, x):
    if x <= 0: return 1.0
    if x < a + 1:
        s = t = 1.0 / a; n = a
        while abs(t) > abs(s) * 1e-15:
            n += 1; t *= x / n; s += t
        return max(0.0, 1.0 - s * math.exp(-x + a * math.log(x) - math.lgamma(a)))
    b = x + 1 - a; c = 1e300; d = 1 / b; h = d
    for i in range(1, 10000):
        an = -i * (i - a); b += 2
        d = an * d + b; d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c; c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d; e = d * c; h *= e
        if abs(e - 1) < 1e-15: break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h

def chi2_sf(x, df):
    return gammq(df / 2.0, x / 2.0) if df > 0 else 1.0

def chisq(obs, exp, minexp=5.0):
    """Chi-square of observed vs expected counts, adjacent cells pooled (in order) until each
    expects >= minexp. Returns (statistic, df)."""
    o2, e2, ao, ae = [], [], 0.0, 0.0
    for o, e in zip(obs, exp):
        ao += o; ae += e
        if ae >= minexp:
            o2.append(ao); e2.append(ae); ao = ae = 0.0
    if ae > 0:
        if e2: o2[-1] += ao; e2[-1] += ae
        else: o2.append(ao); e2.append(ae)
    return sum((o - e) ** 2 / e for o, e in zip(o2, e2)), len(o2) - 1

# ---- the log ----
def steps(path):
    """Yield (t, S1, S2, records) per step; S1/S2: {cell: (slot, species, state, partner)}."""
    cur, s1, s2, recs = None, {}, {}, []
    with gzip.open(path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            t = int(p[1])
            if t != cur:
                if cur is not None:
                    yield cur, s1, s2, recs
                cur, s1, s2, recs = t, {}, {}, []
            if p[0] == "R":
                recs.append([int(x) for x in p[2:]])
                continue
            v = int(p[2]); d = s1 if p[0] == "S1" else s2
            for m in p[3:]:
                q = m.split(":")
                if p[0] == "S1":
                    k, slot, st, pc = int(q[0]), int(q[1]), q[2], q[3]; sp = None
                    key = None; h = q[4] if len(q) > 4 else None
                else:
                    k, slot, sp, st, pc, key = int(q[0]), int(q[1]), int(q[2]), q[3], q[4], q[5]
                    h = q[6] if len(q) > 6 else None
                d[(v, k)] = (slot, sp, ST[st], None if pc == "-" else int(pc), None if key in (None, "-") else key,
                             None if h in (None, "-") else h)
    if cur is not None:
        yield cur, s1, s2, recs

class Fail(Exception):
    pass

def check_run(run, stats):
    c = conf(run); cap, vgx, vgy = c["cap"], c["vgx"], c["vgy"]; nv = vgx * vgy
    col, ncol = colour_of(vgx, vgy)
    of_colour = [[v for v in range(nv) if col[v] == k] for k in range(ncol)]
    errs = []
    def err(t, msg):
        if len(errs) < 20: errs.append(f"step {t}: {msg}")
    tot = defaultdict(int)
    # counters per vesicles.tsv window, from the records
    win = defaultdict(lambda: defaultdict(int))
    prev = None
    nsteps = 0
    sp2key, key2sp = {}, {}
    for t, s1r, s2r, recs in steps(os.path.join(run, "vdebug.tsv.gz")):
        nsteps += 1
        R = defaultdict(list)
        for r in recs:
            R[r[0]].append(r)
        # -- structure of both dumps --
        def cellmap(d, tag):
            out = {}
            slots = set()
            for (v, k), (slot, sp, st, pc, key, h) in d.items():
                if not (0 <= v < nv and 0 <= k < cap):
                    err(t, f"{tag}: vesicle {v} sub-slot {k} out of range (V_CAP {cap})")
                if slot in slots:
                    err(t, f"{tag}: slot {slot} in two places")
                slots.add(slot)
                out[v * cap + k] = (slot, sp, st, pc)
                if key is not None:
                    # species labels: a free molecule's species is its sequence's
                    if sp2key.setdefault(sp, key) != key: err(t, f"{tag}: species {sp} labels sequences {sp2key[sp]} and {key} (slot {slot})")
                    if key2sp.setdefault(key, sp) != sp: err(t, f"{tag}: sequence {key} labelled {key2sp[key]} and {sp} (slot {slot})")
            for cell, (slot, sp, st, pc) in out.items():
                if st == 1:
                    if pc is not None: err(t, f"{tag}: free molecule {slot} has a partner")
                    continue
                q = out.get(pc)
                want = 3 if st == 2 else 2
                if q is None or q[2] != want or q[3] != cell:
                    err(t, f"{tag}: bond of cell {cell} (slot {slot}) to cell {pc} is not reciprocal")
                elif pc // cap != cell // cap:
                    err(t, f"{tag}: bond between vesicles {cell // cap} and {pc // cap}")
            return out
        S1 = cellmap(s1r, "S1"); S2 = cellmap(s2r, "S2")
        # -- the reaction phase: products, and nothing moves --
        placed = {}
        for r in R[9]:
            v, at, before, maker = r[1], r[3], r[4], r[5]
            tot["products"] += 1
            if maker < 0 or maker // cap != v:
                err(t, f"product of vesicle {v}: maker's cell {maker} is not in it")
            elif prev is not None and (prev.get(maker) or (0, 0, 0, 0))[2] != 2:
                err(t, f"product of vesicle {v}: its maker (cell {maker}) was not an active molecule at the start of the step")
            if at < 0:
                tot["lost"] += 1; win[t]["lost"] += 1
                if before != cap: err(t, f"product lost from vesicle {v} holding {before} < V_CAP")
            else:
                if before >= cap: err(t, f"product placed in vesicle {v} holding {before}")
                if at // cap != v: err(t, f"product of vesicle {v} placed in vesicle {at // cap}")
                if at in placed: err(t, f"two products on cell {at}")
                placed[at] = r
                m = S1.get(at)
                if m is None or m[2] != 1: err(t, f"product on cell {at} is not a free molecule after the reactions")
        if prev is not None:
            for cell, m in S1.items():
                p = prev.get(cell)
                # (a product may take the slot label of the molecule that left its cell this step)
                if (p is None or p[0] != m[0]) and cell not in placed:
                    err(t, f"cell {cell}: molecule {m[0]} appeared in the reaction phase without being placed there")
        # -- vesicle operations, replayed on S1 --
        state = {cell: (m[0], m[2], m[3]) for cell, m in S1.items()}   # cell -> (slot, state, partner)
        def members(v):
            return {k: state[v * cap + k] for k in range(cap) if v * cap + k in state}
        nonempty = [v for v in range(nv) if members(v)]
        # deaths
        hdr = R[1]
        died = defaultdict(dict)
        for r in R[3]:
            died[r[1]][r[2]] = (r[3], r[4])
        if nonempty:
            if len(hdr) != 1: err(t, f"{len(hdr)} death-roll headers")
            else:
                if hdr[0][3] != len(nonempty): err(t, f"death roll over {hdr[0][3]} vesicles, {len(nonempty)} occupied")
                if hdr[0][4] != len(died): err(t, f"death header says {hdr[0][4]} died, records for {len(died)}")
            stats["occ_steps"] += len(nonempty); stats["deaths"] += len(died)
        elif hdr or died:
            err(t, "death records in an empty world")
        for v, ms in died.items():
            want = {k: (m[0], v * cap + k) for k, m in members(v).items()}
            if ms != want: err(t, f"death of vesicle {v} removed {sorted(ms.items())}, it held {sorted(want.items())}")
            for k in list(members(v)):
                del state[v * cap + k]
        tot["deaths"] += len(died); win[t]["deaths"] += len(died)
        # colour order
        order = [x for r in sorted(R[2], key=lambda r: r[2]) for x in r[3:] if x >= 0]
        if nonempty and sorted(order) != list(range(ncol)):
            err(t, f"colour order {order} is not a permutation of {ncol} colours")
        # divisions, phase by phase
        divs = defaultdict(dict)
        for r in R[4]:
            divs[r[3]][r[1]] = r
        dm = defaultdict(dict)
        for r in R[5]:
            dm[r[1]][r[2]] = r
        over = defaultdict(dict)
        for r in R[6]:
            over[r[1]][r[2]] = (r[3], r[4])
        marked = set()
        ndiv = 0
        for p, colour in enumerate(order):
            here = of_colour[colour]
            done_v = []
            for v in here:
                full = v not in marked and len(members(v)) == cap
                d = divs[p].pop(v, None)
                if full != (d is not None):
                    err(t, f"vesicle {v} ({len(members(v))} molecules, marked {v in marked}) {'did not divide' if full else 'divided'} in phase {p}")
                if d is None:
                    continue
                ndiv += 1; done_v.append(v)
                u, ov, nB, m = d[4], d[5], d[6], d[7]
                emp_log = sorted(x for x in d[8:8 + max(m, 0)])
                mem = members(v)
                recs_m = dm.pop(v, {})
                if sorted(recs_m) != list(range(cap)):
                    err(t, f"division of {v}: member records {sorted(recs_m)}"); continue
                toB = []
                for k in range(cap):
                    r = recs_m[k]; slot, b, dst, st0, ps = r[3], r[4], r[5], r[6], r[7]
                    s = mem[k]
                    if s[0] != slot or s[1] != st0: err(t, f"division of {v}: member {k} is {s}, logged ({slot}, {st0})")
                    if s[1] != 1 and state[s[2]][0] != ps: err(t, f"division of {v}: member {k}'s partner slot")
                    if b: toB.append((k, slot, dst))
                    elif dst != v * cap + k: err(t, f"division of {v}: daughter A's molecule {k} moved to {dst}")
                stats["nB"][len(toB)] += 1
                if nB != len(toB): err(t, f"division of {v}: nB {nB}, {len(toB)} flagged")
                # every bond of the vesicle is broken (both partners are in it)
                for k in range(cap):
                    cell = v * cap + k
                    state[cell] = (state[cell][0], 1, None)
                if not toB:
                    if u != -1: err(t, f"division of {v}: empty daughter B placed at {u}")
                    continue
                nb = moore(v, vgx, vgy)
                empties = sorted(n for n in nb if not members(n))
                if m != len(empties) or emp_log != empties:
                    err(t, f"division of {v}: logged empty neighbours {emp_log}, replay {empties}")
                if u not in nb: err(t, f"division of {v}: daughter B at {u}, not a Moore neighbour")
                if empties:
                    if ov != 0 or u not in empties: err(t, f"division of {v}: B to {u} (overwrite {ov}) though {empties} are empty")
                    else: stats["place"][len(empties)][empties.index(u)] += 1
                else:
                    if ov != 1: err(t, f"division of {v}: no empty neighbour but no overwrite")
                    want = {k: (s[0], u * cap + k) for k, s in members(u).items()}
                    if over.pop(v, {}) != want: err(t, f"division of {v}: replaced {u}'s molecules not removed exactly")
                    for k in list(members(u)):
                        # a removed molecule's partner is in the same vesicle (removed too)
                        del state[u * cap + k]
                    tot["overwrites"] += 1; win[t]["overwrites"] += 1
                dsts = [dst for _, _, dst in toB]
                if len(set(dsts)) != len(dsts) or any(x // cap != u or x in state for x in dsts):
                    err(t, f"division of {v}: daughter B's cells {dsts} are not distinct empty cells of {u}")
                for k, slot, dst in toB:
                    del state[v * cap + k]
                    state[dst] = (slot, 1, None)
                marked.add(u)
            for i, a in enumerate(done_v):
                for b in done_v[i + 1:]:
                    if tdist(a, b, vgx, vgy) < 3: err(t, f"phase {p}: vesicles {a} and {b} divided together {tdist(a, b, vgx, vgy)} apart")
        if any(divs[p] for p in divs): err(t, f"division records outside the colour phases: {[(p, list(x)) for p, x in divs.items() if x]}")
        if dm or any(over.values()): err(t, "member or overwrite records without a division")
        for v in range(nv):
            if len(members(v)) > cap: err(t, f"vesicle {v} holds {len(members(v))} > V_CAP")
            if len(members(v)) == cap and v not in marked: err(t, f"vesicle {v} is full after the divisions")
        tot["divisions"] += ndiv; win[t]["divisions"] += ndiv
        # shuffle
        sh = R[7]; shm = sorted(R[8], key=lambda r: r[2])
        # (a world that was empty after the reactions has stopped: no shuffle)
        if c["shuffle"] and t % c["shuffle"] == 0 and S1:
            occ = sorted(state)
            if len(sh) != 1 or sh[0][3] != len(occ): err(t, f"shuffle header {sh} for {len(occ)} molecules")
            src = [r[4] for r in shm]; dst = [r[5] for r in shm]
            if src != occ: err(t, "shuffle: the molecules listed are not the occupied cells in order")
            elif sorted(dst) != occ: err(t, "shuffle: destinations are not a permutation of the occupied cells")
            elif any(state[s][0] != r[3] for s, r in zip(src, shm)): err(t, "shuffle: slot labels do not match")
            else:
                before = defaultdict(int)
                for x in occ: before[x // cap] += 1
                new = {d: (r[3], 1, None) for d, r in zip(dst, shm)}
                after = defaultdict(int)
                for x in new: after[x // cap] += 1
                if before != after or sorted(s[0] for s in state.values()) != sorted(s[0] for s in new.values()):
                    err(t, "shuffle changed vesicle counts or the molecules")
                state = new
            tot["shuffles"] += 1; win[t]["shuffles"] += 1
            stats["shuffled"] += len(occ)
        elif sh or shm:
            err(t, "shuffle records on a step without a shuffle")
        # break (V_BREAK): every bond released, nothing moves
        if c["brk"] and t % c["brk"] == 0 and S1:
            nb = sum(1 for x in state.values() if x[1] != 1)
            if len(R[10]) != 1 or R[10][0][3] != nb: err(t, f"break header {R[10]} for {nb} bound molecules")
            state = {cell: (x[0], 1, None) for cell, x in state.items()}
            tot["breaks"] += 1; win[t]["breaks"] += 1
        elif R[10]:
            err(t, "break records on a step without a break")
        # migration (V_MIGRATE): swaps of same-size units between occupied vesicles
        if c["mig"] and t % c["mig"] == 0 and S1:
            units = sorted(cell for cell, x in state.items() if x[1] in (1, 2))
            pos = {i: (a, state[a][2] if state[a][1] == 2 else None) for i, a in enumerate(units)}
            at = {a: i for i, (a, b) in pos.items()}   # first cell -> unit
            occv = sorted({x // cap for x in state})
            hdr = R[11]; mu = sorted(R[12], key=lambda r: r[2])
            nsw = nsk = 0; last = -1; ok_m = True
            for j, r in enumerate(mu):
                v, seq, size, a0, a1, tv, b0, b1, tries, rank = r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9], r[10]
                if seq != j or rank <= last or rank not in pos:
                    err(t, f"migration: unit records out of order (seq {seq}, rank {rank} after {last})"); ok_m = False; break
                last = rank
                pa, pb = pos[rank]
                if (a0, None if a1 < 0 else a1) != (pa, pb) or size != (1 if pb is None else 2) or v != pa // cap:
                    err(t, f"migration: unit {rank} logged at {a0},{a1} size {size} in {v}, replay {pa},{pb}"); ok_m = False; break
                if b0 < 0:
                    nsk += 1
                    if not (tries == 10 or (len(occv) < 2 and tries == 0)): err(t, f"migration: unit {rank} skipped after {tries} tries")
                    continue
                if not 1 <= tries <= 10: err(t, f"migration: unit {rank} swapped after {tries} tries")
                ub = at.get(b0)
                if ub is None or pos[ub] != (b0, None if b1 < 0 else b1):
                    err(t, f"migration: target {b0},{b1} is not a unit"); ok_m = False; break
                if (pos[ub][1] is None) != (pb is None): err(t, f"migration: unit {rank} (size {size}) swapped with a unit of another size")
                if tv != b0 // cap or tv == pa // cap or tv not in occv: err(t, f"migration: unit {rank} of {pa // cap} swapped into vesicle {tv} (target cell {b0})")
                pos[rank], pos[ub] = pos[ub], pos[rank]
                at[pos[rank][0]] = rank; at[pos[ub][0]] = ub
                nsw += 1
            if ok_m:
                if len(hdr) != 1 or hdr[0][3:8] != [len(units), len(mu), nsw, nsk, len(occv)]:
                    err(t, f"migration header {hdr[0][3:8] if hdr else None}, replay {[len(units), len(mu), nsw, nsk, len(occv)]}")
                new = {}
                for i, a in enumerate(units):
                    na, nb = pos[i]; ob = state[a][2] if state[a][1] == 2 else None
                    new[na] = (state[a][0], state[a][1], nb)
                    if ob is not None:
                        new[nb] = (state[ob][0], 3, na)
                if len(new) != len(state): err(t, "migration: molecules lost or duplicated")
                before = defaultdict(int); after = defaultdict(int)
                for x in state: before[x // cap] += 1
                for x in new: after[x // cap] += 1
                if before != after: err(t, "migration changed vesicle counts")
                state = new
                stats["mig"].append((len(units), len(mu)))
            tot["migrations"] += 1; tot["swaps"] += nsw; tot["skips"] += nsk
            win[t]["migrations"] += 1; win[t]["swaps"] += nsw; win[t]["skips"] += nsk
        elif R[11] or R[12]:
            err(t, "migration records on a step without a migration")
        # a molecule bound at the end of the step was bound after the reactions, same reaction state
        h1 = {m[0]: m[5] for m in s1r.values() if m[2] != 1}
        for m in s2r.values():
            if m[2] != 1:
                if m[0] not in h1: err(t, f"molecule {m[0]} bound at the end of the step, free after the reactions")
                elif m[5] is not None and h1[m[0]] != m[5]: err(t, f"molecule {m[0]}: reaction state changed after the reactions")
        # the end of the step
        end = {cell: (m[0], m[2], m[3]) for cell, m in S2.items()}
        if end != state:
            diff = sorted(set(end.items()) ^ set(state.items()))[:4]
            err(t, f"replayed membership differs from the logged end of step, e.g. {diff}")
        prev = S2
    # counters: vesicles.tsv windows
    rows = [l.split("\t") for l in open(os.path.join(run, "vesicles.tsv")).read().split("\n")[1:] if l]
    lo = 0
    cols = [(3, "divisions"), (4, "deaths"), (5, "overwrites"), (6, "lost"), (7, "shuffles")]
    if c["brk"] or c["mig"]:
        cols += [(11, "breaks"), (12, "migrations"), (13, "swaps"), (14, "skips")]
    for row in rows:
        hi = int(row[0])
        if len(row) != (15 if c["brk"] or c["mig"] else 11): err(hi, f"vesicles.tsv row has {len(row)} columns")
        for i, k in cols:
            n = sum(win[s][k] for s in win if lo < s <= hi)
            if int(row[i]) != n: err(hi, f"vesicles.tsv {k} {row[i]}, records {n}")
        lo = hi
    # partner choices
    pf = os.path.join(run, "vdebug_partner.tsv")
    for l in open(pf).read().split("\n")[1:]:
        if l:
            n, r, k = map(int, l.split("\t"))
            if not 0 <= r < n: err(-1, f"partner rank {r} of {n}")
            stats["partner"][n][r] += k
    return errs, tot, nsteps

def main():
    runs = sys.argv[1:]
    stats = {"nB": defaultdict(int), "place": defaultdict(lambda: defaultdict(int)), "partner": defaultdict(lambda: defaultdict(int)),
             "occ_steps": 0, "deaths": 0, "shuffled": 0, "mig": []}
    ok = True; cap = vdecay = mfrac = None
    for run in runs:
        c = conf(run)
        if cap is not None and (c["cap"], c["vdecay"], c["mfrac"]) != (cap, vdecay, mfrac):
            sys.exit("runs need the same V_CAP, V_DECAY and V_MIGRATE_FRAC for the pooled statistics")
        cap, vdecay, mfrac = c["cap"], c["vdecay"], c["mfrac"]
        o, d = stats["occ_steps"], stats["deaths"]
        errs, tot, n = check_run(run, stats)
        ok &= not errs
        print(f"V3 {run}: {n} steps, {'PASS' if not errs else 'FAIL'}: " + ", ".join(f"{k} {v}" for k, v in sorted(tot.items()))
              + f"; deaths {stats['deaths'] - d} in {stats['occ_steps'] - o} occupied vesicle-steps")
        for e in errs: print("    " + e)
    print(f"V3 invariants, {len(runs)} runs: {'PASS' if ok else 'FAIL'}")
    # ---- statistics ----
    sok = True
    # (a) daughter B's share: Binomial(cap, 1/2)
    N = sum(stats["nB"].values())
    if N:
        exp = [N * math.comb(cap, k) / 2 ** cap for k in range(cap + 1)]
        x, df = chisq([stats["nB"][k] for k in range(cap + 1)], exp)
        p = chi2_sf(x, df); sok &= p > 0.01
        mean = sum(k * n for k, n in stats["nB"].items()) / N
        print(f"V3s (a) daughter B's molecules, {N} divisions: mean {mean:.3f} (expected {cap / 2}), chi-square {x:.1f} df {df} p {p:.3f}")
    else:
        print("V3s (a) no divisions"); sok = False
    # (b) placement: uniform over the empty neighbours (per m, pooled)
    X = DF = 0; n_b = 0
    for m, h in sorted(stats["place"].items()):
        n = sum(h.values()); n_b += n
        if m > 1:
            x, df = chisq([h[i] for i in range(m)], [n / m] * m); X += x; DF += df
    p = chi2_sf(X, DF); sok &= p > 0.01
    print(f"V3s (b) daughter B's place, {n_b} divisions with an empty neighbour: chi-square {X:.1f} df {DF} p {p:.3f}"
          + "  (by m: " + ", ".join(f"{m}:{sum(h.values())}" for m, h in sorted(stats["place"].items())) + ")")
    # (c) vesicle deaths: 99% binomial interval around V_DECAY
    n, k = stats["occ_steps"], stats["deaths"]
    mu, sd = n * vdecay, math.sqrt(n * vdecay * (1 - vdecay))
    lo, hi = mu - 2.5758 * sd, mu + 2.5758 * sd
    inside = lo <= k <= hi; sok &= inside
    print(f"V3s (c) vesicle deaths: {k} in {n} occupied vesicle-steps = {k / max(n, 1):.6f} (V_DECAY {vdecay}); 99% interval {lo:.0f}..{hi:.0f}: {'inside' if inside else 'OUTSIDE'}")
    # (d) partner choice: uniform over the eligible (per n, pooled)
    X = DF = 0; tot = 0; bad = 0; tested = 0
    for nn, h in sorted(stats["partner"].items()):
        cnt = sum(h.values()); tot += cnt
        if nn > 1:
            x, df = chisq([h[i] for i in range(nn)], [cnt / nn] * nn); X += x; DF += df
            if df > 0:
                tested += 1; bad += chi2_sf(x, df) <= 0.01
    p = chi2_sf(X, DF); sok &= p > 0.01
    print(f"V3s (d) partner choice, {tot} choices: pooled chi-square {X:.1f} df {DF} p {p:.3f}; {bad} of {tested} eligible-counts with p <= 0.01")
    # (e) migration: chosen units per event Binomial(units, m)
    ev = stats["mig"]
    if ev:
        m = mfrac
        if m in (0.0, 1.0):
            good = all(k == (n if m == 1.0 else 0) for n, k in ev); sok &= good
            print(f"V3s (e) migration, {len(ev)} events, m {m}: every event chose {'all' if m == 1.0 else 'none'} of its units: {'yes' if good else 'NO'}")
        else:
            X = sum((k - n * m) ** 2 / (n * m * (1 - m)) for n, k in ev if n > 0); DF = sum(1 for n, k in ev if n > 0)
            N = sum(n for n, k in ev); K = sum(k for n, k in ev)
            z = (K - N * m) / math.sqrt(N * m * (1 - m))
            p = chi2_sf(X, DF); pz = math.erfc(abs(z) / math.sqrt(2)); sok &= p > 0.01 and pz > 0.01
            print(f"V3s (e) migration, {len(ev)} events, m {m}: chosen {K} of {N} units ({K / N:.4f}); per-event chi-square {X:.1f} df {DF} p {p:.3f}; pooled z {z:.2f} p {pz:.3f}")
    print(f"V3s statistics: {'PASS' if sok else 'FAIL'}")
    sys.exit(0 if ok and sok else 1)

main()
