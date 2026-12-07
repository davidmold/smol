// VESICLES (spec: docs/b2_vesicles.md), Part B candidate B2a. Included at the end of phased.cu,
// whose chemistry (Act<E, V>, the alignments, merge_kernel) it reuses.
//
// Layout: world w's ncells = nves * vcap cells form its vesicles: vesicle v holds the cells
// w * ncells + v * vcap + k, k < vcap (its sub-slots), each empty or holding one molecule as in
// phased.cu. A vesicle is occupied while it holds a molecule (an emptied one is gone). The
// vesicles form a vgx x vgy torus, v = y * vgx + x. The host sees the cells as a (vgx * vcap) x
// vgy grid (checkpoints, popdy) and the vesicles as a vgx x vgy one (grid.snap).
//
// A step: vact_kernel (each vesicle's molecules act once each in a random order, one thread per
// vesicle; partners and products stay in the vesicle), merge_kernel (slot labels and species
// lookups of the reactions, as on the grid), vops_kernel (vesicle deaths, then divisions in
// colour phases), vmix_kernel on V_SHUFFLE, V_BREAK or V_MIGRATE steps, then vmerge_kernel (the slot labels of the
// molecules vops removed, in a fixed order). The species lookups of the molecules a division or
// the shuffle releases are logged in the phase that releases them (a later phase may move or
// remove the molecule), in a fixed order. Every draw comes from a stream of its own
// vesicle, seeded from the step's key (vsub), so nothing depends on the order in which vesicles
// are processed; the colour order and the shuffle's and migration's seeds are world-RNG draws
// made on the host.

// sub-streams of a vesicle in a step
#define VS_ORDER 1
#define VS_ACT 2
#define VS_DEATH 3
#define VS_DIV 4

__device__ __forceinline__ u64 vsub(u64 key, u32 v, u32 kind, u32 k = 0) {
    return mix64(key ^ mix64(((u64)kind << 56) ^ ((u64)k << 32) ^ (u64)v));
}

// What vops and vmix record, per vesicle: region 0 (2 * vcap records: the vesicle's death, or
// its division: releases, then the removals of the neighbour its daughter replaced) and region 1
// (vcap records: the shuffle's releases). vcnt: per vesicle, region 0's count | VC_DEATH or
// VC_DIV, then region 1's count. The releases' lookups are logged by vlookups in their phase,
// the removals by vmerge.
#define VE_REMOVED 1
#define VE_SPECIES 2
#define VC_DEATH (1u << 16)
#define VC_DIV (1u << 17)
struct VEv {
    u64 klo, khi;   // SPECIES: the sequence's key
    u32 kind, a;    // REMOVED: the slot label; SPECIES: the molecule's (global) cell
    u32 off, len;   // SPECIES: the sequence in the arena
    u32 spa, spp;   // SPECIES: the bond's species handles (a new species' parents)
};

// V_DEBUG records (dbg_rec). Cells are the world's own (0 .. ncells). R_PROD (phased.cu): a
// product of an action of vesicle v: seq the action's number, x0 the cell it was placed on
// (NO_CELL: lost, the vesicle was full), x1 the vesicle's molecules before, x2 the maker's cell.
#define R_DEATHHDR 1  // x0: occupied vesicles at the death roll, x1: vesicles that died
#define R_ORDER 2     // seq: chunk; the step's colour order, 13 per record
#define R_DEATH 3     // a molecule of vesicle v, which died: seq sub-slot, x0 slot, x1 cell
#define R_DIV 4       // v divided: x0 phase, x1 neighbour u that took daughter B (NO_CELL: B
                      // empty), x2 u was occupied (overwritten), x3 molecules to B, x4 empty
                      // neighbours m, x5..: those m vesicles
#define R_DIVM 5      // member of a dividing v: seq sub-slot, x0 slot, x1 to B, x2 its cell after,
                      // x3 its state before (FREE, ACTIVE, PASSIVE), x4 its partner's slot or NO_CELL
#define R_OVER 6      // a molecule of the neighbour v's daughter replaced: seq sub-slot, x0 slot, x1 cell
#define R_SHUF 7      // x0: molecules shuffled
#define R_SHUFM 8     // seq: rank (cell order), x0 slot, x1 cell before, x2 cell after
#define R_BREAK 10    // V_BREAK: x0 molecules that were bound
#define R_MIG 11      // V_MIGRATE event: x0 units, x1 chosen, x2 swaps, x3 skips, x4 occupied vesicles
#define R_WV 13       // B2b V_DECAY_CHEM, an occupied vesicle's death roll: x0 x1 its w (f64 bits, lo hi),
                      // x2 the donor (NO_CELL: coupled), x3 x4 the death probability (f64 bits), x5 died
#define R_MIGU 12     // a chosen unit, in v (then), seq: its rank among the chosen (processing
                      // order): x0 size, x1 x2 its cells (x2 NO_CELL: free), x3 the target vesicle
                      // and x4 x5 the target unit's cells (NO_CELL: skipped), x6 tries, x7 its rank in unit order

// V_DIVLOG: one record per vesicle death (kind 0) or division (kind 1 + its colour phase):
// step, kind, v, then daughter B's vesicle (NO_CELL: B empty) | bit 31 if it replaced an occupied one
__device__ void vdlog(const DevWorld& P, u32 w, u32 now, u32 kind, u32 v, u32 u) {
    u32 i = atomicAdd(P.ndiv + w, 1u);
    if (i >= P.divcap) {
        atomicOr(P.err + w, ERR_DIVLOG);
        return;
    }
    u32* r = P.divlog + ((u64)w * P.divcap + i) * 4;
    r[0] = now;
    r[1] = kind;
    r[2] = v;
    r[3] = u;
}

// B2b: a molecule's weight, its override or the mean table weight of its strand (1 if empty)
__device__ double vmol_weight(const DevWorld& P, u64 g) {
    const Cell& c = P.cell[g];
    if (c.orig) return (double)__uint_as_float(c.orig);
    u32 n = c.len;
    if (!n) return 1.0;
    const u8* s = P.strand + g * MAXB;
    double sw = 0.0;
    for (u32 i = 0; i < n; i++) sw += P.wtab[s[i]];
    return sw / n;
}

__device__ __forceinline__ u32 vocc(const DevWorld& P, u64 vb) {
    u32 n = 0;
    for (u32 k = 0; k < P.vcap; k++) n += P.st[vb + k] != EMPTY;
    return n;
}

// the Moore neighbours of vesicle v on the vgx x vgy torus (dy outer, dx inner, -1, 0, 1)
__device__ void vneighbours(const DevWorld& P, u32 v, u32* out) {
    u32 gx = P.vgx, gy = P.vgy, x = v % gx, y = v / gx, k = 0;
    u32 dys[3] = {gy - 1, 0, 1}, dxs[3] = {gx - 1, 0, 1};
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++) {
            if (a == 1 && b == 1) continue;
            out[k++] = (y + dys[a]) % gy * gx + (x + dxs[b]) % gx;
        }
}

__device__ VEv* vev_slot(const DevWorld& P, u32 w, u32 v, u32 region) {
    u32* c = P.vcnt + ((u64)w * P.nves + v) * 2 + region;
    u32 i = *c & 0xffffu, cap = region ? P.vcap : 2 * P.vcap;
    if (i >= cap) {
        atomicOr(P.err + w, ERR_STREAM);  // cannot happen (see VEv)
        i = cap - 1;
    } else {
        *c += 1;
    }
    return P.vev + ((u64)w * P.nves + v) * 3 * P.vcap + (region ? 2 * P.vcap : 0) + i;
}

// as Act::remove (no CELL_ENERGY under VESICLES): the slot label goes to vmerge
__device__ void vremove(const DevWorld& P, u32 w, u64 g, u32 now, VEv* e) {
    P.st[g] = EMPTY;
    const Cell& c = P.cell[g];
    if (P.offlog) {
        u32 i = atomicAdd(P.ndeath + w, 1u);
        if (i < P.dcap) {
            u64* d = P.deaths + ((u64)w * P.dcap + i) * 2;
            u32 b = P.born[g];
            d[0] = (u64)c.sp | (u64)(now - 1 > b ? now - 1 - b : 0) << 32;
            d[1] = (u64)c.made | (u64)c.mcop << 32;
        } else {
            atomicOr(P.err + w, ERR_DEATH);
        }
    }
    *e = VEv{0, 0, VE_REMOVED, c.slot, 0, 0, 0, 0};
}

// as Act::release: the molecule is free, and a changed sequence is looked up (in vesicle v's
// region `region`; the record's cell is fixed by the caller if the molecule then moves)
__device__ void vrelease(const DevWorld& P, u32 w, u32 v, u32 region, u64 g, u32 spa, u32 spp) {
    P.st[g] = FREE;
    Cell& c = P.cell[g];
    if (!c.dirty) return;
    const u8* p = P.strand + g * MAXB;
    u64 lo, hi;
    seq_key(p, c.len, lo, hi);
    P.skey[2 * g] = lo;
    P.skey[2 * g + 1] = hi;
    u32 id;
    if (spc_get(P, w, lo, hi, id)) {
        c.sp = id;
        return;
    }
    u32 o = atomicAdd(P.alen + w, (u32)c.len);
    if ((u64)o + c.len > P.acap) {
        atomicOr(P.err + w, ERR_ARENA);
        o = 0;
    } else {
        u8* d = P.arena + (u64)w * P.acap + o;
        for (u32 i = 0; i < c.len; i++) d[i] = p[i];
    }
    *vev_slot(P, w, v, region) = VEv{lo, hi, VE_SPECIES, (u32)g, o, c.len, spa, spp};
}

// release a bound molecule (either member of a pair), with its bond's species
__device__ void vunbind(const DevWorld& P, u32 w, u32 v, u32 region, u64 g) {
    u8 s = P.st[g];
    if (s != ACTIVE && s != PASSIVE) return;
    u32 a = s == ACTIVE ? (u32)g : P.cell[g].partner;
    vrelease(P, w, v, region, g, P.cell[a].sp_act, P.cell[a].sp_pas);
}

// a molecule moves from cell src to the empty cell dst (bytes past its end stay zero)
__device__ void vmove(const DevWorld& P, u64 src, u64 dst) {
    Cell& s = P.cell[src];
    Cell& d = P.cell[dst];
    const u8* sb = P.strand + src * MAXB;
    u8* db = P.strand + dst * MAXB;
    u32 sh = s.hi, dh = d.hi;
    for (u32 i = 0; i < sh; i++) db[i] = sb[i];
    for (u32 i = sh; i < dh; i++) db[i] = 0;
    d = s;
    P.skey[2 * dst] = P.skey[2 * src];
    P.skey[2 * dst + 1] = P.skey[2 * src + 1];
    P.turn[dst] = P.turn[src];
    if (P.offlog) P.born[dst] = P.born[src];
    P.st[dst] = P.st[src];
    P.st[src] = EMPTY;
}

// The species lookups of v's release records [i0, i1) in region `region`, at stream indices from
// idx on: logged, and each molecule's handle set (in the phase that released it, while the
// record's cell is still the molecule's)
__device__ void vlookups(const DevWorld& P, u32 w, u32 v, u32 region, u32 i0, u32 i1, u32 idx, u32 now) {
    const VEv* e = P.vev + ((u64)w * P.nves + v) * 3 * P.vcap + (region ? 2 * P.vcap : 0);
    Rec* stream = P.stream + (u64)w * P.scap;
    for (u32 i = i0; i < i1; i++, idx++) {
        const VEv& d = e[i];
        if (idx < P.scap) {
            Rec r;
            r.klo = d.klo;
            r.khi = d.khi;
            r.spa = d.spa;
            r.spp = d.spp;
            r.now = now;
            r.len = (u16)d.len;
            r.kind = SK_RELEASE;
            r.pad = 0;
            r.off = d.off;
            stream[idx] = r;
        } else {
            atomicOr(P.err + w, ERR_STREAM);
        }
        P.cell[d.a].sp = HANDLE | idx;
    }
}

// ---- the reactions: one thread per vesicle ----

template <bool E>
__device__ void vact_body(const DevWorld& P, u32 sidx, u32 done) {
    __shared__ Shared S;
    if (halted(P, sidx)) return;
    u32 T = blockIdx.x * blockDim.x + threadIdx.x;
    bool live = T < P.nworlds * P.nves;
    u32 w = live ? T / P.nves : 0, v = live ? T % P.nves : 0;
    load_shared(P, S);
    Act<E, true> A(P, S);
    A.w = w;
    A.base = w * P.ncells;
    A.t = T;  // scratch rows: one per vesicle thread
    A.now = (u32)(P.step0[w] + done + 1);
    A.vb = A.base + v * P.vcap;
    A.vi = v;
    A.need = false;
    A.stats = nullptr;
    u64 key = live ? P.keys[(u64)sidx * P.nworlds + w] : 0;
    // the vesicle's molecules at the start of the step, in a random order (Fisher-Yates, as
    // World::sweep, on the vesicle's order stream)
    u8 mem[64];
    u32 nm = 0;
    if (live) {
        for (u32 k = 0; k < P.vcap; k++)
            if (P.st[A.vb + k] != EMPTY) mem[nm++] = (u8)k;
        Rng r;
        r.seed(vsub(key, v, VS_ORDER));
        for (u32 i = nm; i > 1; i--) {
            u32 j = r.below(i);
            u8 x = mem[i - 1];
            mem[i - 1] = mem[j];
            mem[j] = x;
        }
    }
    u32 acc[NCTR];
    for (int i = 0; i < NCTR; i++) acc[i] = 0;
    // every lane runs vcap rounds (the warp computes large alignments together)
    for (u32 it = 0; it < P.vcap; it++) {
        bool act = false;
        u32 g = 0;
        u8 s = EMPTY;
        if (live && it < nm) {
            g = A.vb + mem[it];
            s = P.st[g];
            // not yet acted: a molecule placed, bound or released this step has its turn marked
            if (s != EMPTY && P.turn[g] < A.now) {
                act = true;
                // a pair acts when either of its molecules comes up (as smol's default sweep)
                if (s == PASSIVE) {
                    g = P.cell[g].partner;
                    s = ACTIVE;
                }
            }
        }
        A.vk = it;
        u64 akey = vsub(key, v, VS_ACT, it);
        A.need = false;
        if (act) run_action(A, g, s, akey, 0, PROBE);
        u32 pend = __ballot_sync(0xffffffffu, A.need);
        if (pend) {
            while (pend) {
                int src = __ffs(pend) - 1;
                pend &= pend - 1;
                const u8* a = (const u8*)__shfl_sync(0xffffffffu, (u64)A.ra, src);
                const u8* b = (const u8*)__shfl_sync(0xffffffffu, (u64)A.rb, src);
                u32 la = __shfl_sync(0xffffffffu, A.rla, src), lb = __shfl_sync(0xffffffffu, A.rlb, src);
                Al r = warp_route(a, la, b, lb, S, P.scr + (u64)T * P.srow);
                if ((threadIdx.x & 31) == (u32)src) A.res = r;
            }
            if (A.need) run_action(A, g, s, akey, 0, REPLAY);
        }
        // its events at (phase v, anchor it): merge_kernel takes them in vesicle, then action order
        if (act) finish_action(P, A, nullptr, nullptr, 0, v, w, it, w * P.maxcol + it, nullptr, acc);
    }
    if (live)
        for (int i = 0; i < NCTR; i++)
            if (acc[i]) atomicAdd(P.ctr + (u64)w * NCTR + i, (u64)acc[i]);
}

extern "C" __global__ void vact_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done) { vact_body<false>(P, sidx, done); }
extern "C" __global__ void vact_kernel_e(const __grid_constant__ DevWorld P, u32 sidx, u32 done) { vact_body<true>(P, sidx, done); }

// ---- deaths and divisions: one block per world ----

// Division of the full vesicle v (spec section 2, step 2), in colour phase p. Returns the number
// of its release records (region 0 from *e0 on; their cells are their molecules' cells after it).
__device__ u32 vdivide(const DevWorld& P, u32 w, u32 v, u32 p, u32 now, u64 key, u32* e0out) {
    u32 vc = P.vcap;
    u64 base = (u64)w * P.ncells, vb = base + (u64)v * vc;
    u32* cnt = P.vcnt + ((u64)w * P.nves + v) * 2;
    VEv* evs = P.vev + ((u64)w * P.nves + v) * 3 * vc;
    Rng r;
    r.seed(vsub(key, v, VS_DIV));
    // the bonds are broken first, as when a reaction ends (World::release), in sub-slot order
    u8 st0[64];
    u32 pslot[64];
    u32 e0 = *cnt & 0xffffu;
    for (u32 k = 0; k < vc; k++) {
        u64 g = vb + k;
        st0[k] = P.st[g];
        pslot[k] = st0[k] == ACTIVE || st0[k] == PASSIVE ? P.cell[P.cell[g].partner].slot : NO_CELL;
        vunbind(P, w, v, 0, g);
    }
    u32 e1 = *cnt & 0xffffu;
    *e0out = e0;
    // each molecule to daughter B with probability 1/2
    u8 toB[64];
    u32 nB = 0, dst[64];
    for (u32 k = 0; k < vc; k++) {
        toB[k] = r.f64() < 0.5;
        nB += toB[k];
        dst[k] = (u32)(vb + k);
    }
    // daughter B: to a random empty Moore neighbour, else over a random neighbour
    u32 u = NO_CELL, over = 0, m = 0, emp[8], nb[8];
    if (nB > 0) {
        vneighbours(P, v, nb);
        for (int j = 0; j < 8; j++)
            if (vocc(P, base + (u64)nb[j] * vc) == 0) emp[m++] = nb[j];
        if (m > 0) {
            u = emp[r.below(m)];
        } else {
            u = nb[r.below(8)];
            over = 1;
            u64 ub = base + (u64)u * vc;
            for (u32 k = 0; k < vc; k++) {
                u64 g = ub + k;
                if (P.st[g] == EMPTY) continue;
                if (P.vdebug) {
                    u32 x[2] = {P.cell[g].slot, (u32)(g - base)};
                    dbg_rec(P, w, R_OVER, v, k, x, 2);
                }
                vremove(P, w, g, now, vev_slot(P, w, v, 0));
            }
            atomicAdd(P.ctr + (u64)w * NCTR + C_VOVER, 1ull);
        }
        P.vmark[(u64)w * P.nves + u] = now;
        u64 ub = base + (u64)u * vc;
        u32 j = 0;
        for (u32 k = 0; k < vc; k++)
            if (toB[k]) {
                vmove(P, vb + k, ub + j);
                dst[k] = (u32)(ub + j);
                j++;
            }
    }
    // the releases' records: the cells their molecules are in now
    for (u32 i = e0; i < e1; i++) evs[i].a = dst[evs[i].a - vb];
    *cnt |= VC_DIV;
    atomicAdd(P.ctr + (u64)w * NCTR + C_VDIV, 1ull);
    if (P.vdivlog) vdlog(P, w, now, 1 + p, v, u == NO_CELL ? NO_CELL : u | (over << 31));
    if (P.vdebug) {
        u32 x[13] = {p, u, over, nB, m};
        for (u32 j = 0; j < 8; j++) x[5 + j] = j < m ? emp[j] : NO_CELL;
        dbg_rec(P, w, R_DIV, v, 0, x, 13);
        for (u32 k = 0; k < vc; k++) {
            u32 y[5] = {P.cell[dst[k]].slot, toB[k], (u32)(dst[k] - base), st0[k], pslot[k]};
            dbg_rec(P, w, R_DIVM, v, k, y, 5);
        }
    }
    return e1 - e0;
}

extern "C" __global__ void __launch_bounds__(MB) vops_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done) {
    __shared__ u32 s_occ, s_died;
    __shared__ u64 ws[2][MB / 32];
    if (halted(P, sidx)) return;
    u32 w = blockIdx.x, tid = threadIdx.x, nv = P.nves, vc = P.vcap;
    u64 base = (u64)w * P.ncells;
    u32 now = (u32)(P.step0[w] + done + 1);
    u64 key = P.keys[(u64)sidx * P.nworlds + w];
    u32* cnt = P.vcnt + (u64)w * nv * 2;
    for (u32 i = tid; i < 2 * nv; i += blockDim.x) cnt[i] = 0;
    if (tid == 0) {
        s_occ = 0;
        s_died = 0;
    }
    __syncthreads();
    if (P.extinct[w]) return;
    // 1. vesicle deaths: each occupied vesicle is cleared with probability V_DECAY; B2b
    // V_DECAY_CHEM: V_DECAY x w / w_seed (capped at 1), w the vesicle's own weight or, decoupled,
    // a uniformly random other occupied vesicle's (every w computed first, then read). The death
    // stream's first draw is the roll (as B2a), the second the donor.
    u32 nocc = 0;
    double* vw = P.vw + (u64)w * nv;
    u32 *vl = P.vlist + (u64)w * nv * 2, *vi = vl + nv;
    if (P.vdchem) {
        u32 nscan0 = 0;
        for (u32 c0 = 0; c0 < nv; c0 += blockDim.x) {
            u32 v = c0 + tid;
            u64 x = 0;
            if (v < nv) {
                u64 vb = base + (u64)v * vc;
                double sw = 0.0;
                u32 n = 0;
                for (u32 k = 0; k < vc; k++)
                    if (P.st[vb + k] != EMPTY) {
                        sw += vmol_weight(P, vb + k);
                        n++;
                    }
                vw[v] = n ? sw / n : -1.0;
                x = n > 0;
            }
            u64 tot, pos = block_scan(x, ws[nscan0++ & 1], tot) - x;
            if (x) {
                vl[nocc + pos] = v;
                vi[v] = nocc + (u32)pos;
            }
            nocc += (u32)tot;
        }
        __syncthreads();
    }
    for (u32 v = tid; v < nv; v += blockDim.x) {
        u64 vb = base + (u64)v * vc;
        if (vocc(P, vb) == 0) continue;
        atomicAdd(&s_occ, 1u);
        Rng r;
        r.seed(vsub(key, v, VS_DEATH));
        double u = r.f64();
        if (!P.vdchem) {
            if (u >= P.v_decay) continue;
        } else {
            u32 donor = v;
            if (P.vdecouple && nocc > 1) {
                u32 j = r.below(nocc - 1), me = vi[v];
                donor = vl[j >= me ? j + 1 : j];
            }
            double p = P.v_decay * vw[donor] / P.w_seed;
            if (p > 1.0) p = 1.0;
            bool die = u < p;
            if (P.vdebug) {
                u64 wb = __double_as_longlong(vw[v]), pb = __double_as_longlong(p);
                u32 x[6] = {(u32)wb, (u32)(wb >> 32), P.vdecouple ? donor : NO_CELL, (u32)pb, (u32)(pb >> 32), die};
                dbg_rec(P, w, R_WV, v, 0, x, 6);
            }
            if (!die) continue;
        }
        atomicAdd(&s_died, 1u);
        if (P.vdivlog) vdlog(P, w, now, 0, v, NO_CELL);
        for (u32 k = 0; k < vc; k++) {
            u64 g = vb + k;
            if (P.st[g] == EMPTY) continue;
            if (P.vdebug) {
                u32 x[2] = {P.cell[g].slot, (u32)(g - base)};
                dbg_rec(P, w, R_DEATH, v, k, x, 2);
            }
            vremove(P, w, g, now, vev_slot(P, w, v, 0));
        }
        cnt[2 * v] |= VC_DEATH;
    }
    __syncthreads();
    const u32* order = P.order + ((u64)sidx * P.nworlds + w) * P.vncol;
    if (tid == 0) {
        if (s_died) atomicAdd(P.ctr + (u64)w * NCTR + C_VDEATH, (u64)s_died);
        if (P.vdebug) {
            u32 x[2] = {s_occ, s_died};
            dbg_rec(P, w, R_DEATHHDR, 0, 0, x, 2);
            for (u32 c = 0; c < P.vncol; c += 13) {
                u32 y[13], n = P.vncol - c < 13 ? P.vncol - c : 13;
                for (u32 j = 0; j < n; j++) y[j] = order[c + j];
                dbg_rec(P, w, R_ORDER, 0, c / 13, y, n);
            }
        }
    }
    // 2. divisions of the full vesicles, one colour at a time in the step's colour order
    // (same-coloured vesicles are at least 3 apart: one colour's divisions touch disjoint
    // vesicles); a vesicle a division overwrote or made this step does not divide. Each phase's
    // lookups are logged in the colour's vesicle order before the next phase.
    u32 ns = P.nstream[w], nscan = 0;
    for (u32 p = 0; p < P.vncol; p++) {
        u32 col = order[p], n = P.collen[col];
        for (u32 c0 = 0; c0 < n; c0 += MB) {
            u32 k = c0 + tid, v = 0, nl = 0, e0 = 0;
            if (k < n) {
                v = P.colcells[P.colstart[col] + k];
                if (P.vmark[(u64)w * nv + v] != now && vocc(P, base + (u64)v * vc) == vc) nl = vdivide(P, w, v, p, now, key, &e0);
            }
            u64 x = nl, tot, off = block_scan(x, ws[nscan++ & 1], tot) - x;
            if (nl) vlookups(P, w, v, 0, e0, e0 + nl, ns + (u32)off, now);
            ns += (u32)tot;
        }
        __syncthreads();
    }
    if (tid == 0) P.nstream[w] = ns;
}

// ---- the mixing controls: V_SHUFFLE, V_BREAK, V_MIGRATE (docs/b2_vesicles.md sections 2, 7);
// one block of MB threads per world, on the steps the host flags ----

// V_MIGRATE: migration by swaps (section 7), serial on thread 0 of the world's block. A unit is a
// free molecule or a bound pair (its active molecule's cell first), in unit order (cell order of
// the free and active molecules: vesicle, then sub-slot). Each unit is chosen with probability
// m (a draw per unit, none when m is 0 or 1) on a stream seeded from the step's world-RNG draw;
// the chosen units, in unit order, each pick a uniformly random other occupied vesicle and swap
// with a uniformly random unit of the same size there (up to 10 tries, then skipped). Swaps
// exchange cells (active with active, passive with passive, free with free), so every cell keeps
// its state and every vesicle its count. Leaves in vperm each occupied cell's destination
// (world-local; itself if it stays). Returns swaps; *units, *chosen, *skips, *nocc.
__device__ u32 vmigrate(const DevWorld& P, u32 w, u32 sidx, u32* units, u32* chosen, u32* skips, u32* nocc_out) {
    u32 nc = P.ncells, nv = P.nves, vc = P.vcap;
    u64 base = (u64)w * nc;
    u32* M = P.vmig + (u64)w * (8 * (u64)nc + 4 * nv);
    u32 *ua = M, *ub = M + nc, *pa = M + 2 * nc, *pb = M + 3 * nc, *uv = M + 4 * nc, *ui = M + 5 * nc, *L = M + 6 * nc, *ch = M + 7 * nc;
    u32 *n1 = M + 8 * nc, *n2 = n1 + nv, *occ = n2 + nv, *occi = occ + nv;
    u32* perm = P.vperm + base;
    for (u32 v = 0; v < nv; v++) n1[v] = n2[v] = 0;
    u32 nu = 0;
    for (u32 c = 0; c < nc; c++) {
        u8 s = P.st[base + c];
        if (s != EMPTY) perm[c] = c;
        if (s != FREE && s != ACTIVE) continue;
        u32 v = c / vc, b = s == ACTIVE ? (u32)(P.cell[base + c].partner - base) : NO_CELL;
        ua[nu] = pa[nu] = c;
        ub[nu] = pb[nu] = b;
        uv[nu] = v;
        ui[nu] = b == NO_CELL ? n1[v]++ : vc - 1 - n2[v]++;
        L[v * vc + ui[nu]] = nu;
        nu++;
    }
    u32 nocc = 0;
    for (u32 v = 0; v < nv; v++)
        if (n1[v] + n2[v] > 0) {
            occi[v] = nocc;
            occ[nocc++] = v;
        }
    Rng r;
    r.seed(P.skeys[(u64)sidx * P.nworlds + w]);
    double m = P.v_mfrac;
    u32 nch = 0;
    for (u32 u = 0; u < nu; u++)
        if (m >= 1.0 || (m > 0.0 && r.f64() < m)) ch[nch++] = u;
    u32 swaps = 0, skip = 0;
    for (u32 i = 0; i < nch; i++) {
        u32 a = ch[i], two = ub[a] != NO_CELL, cv = uv[a], a0 = pa[a], a1 = pb[a];
        u32 tv = NO_CELL, b = NO_CELL, tries = 0;
        while (nocc > 1 && tries < 10) {
            tries++;
            u32 j = r.below(nocc - 1);
            u32 t = occ[j >= occi[cv] ? j + 1 : j];
            u32 n = two ? n2[t] : n1[t];
            if (n == 0) continue;
            u32 k = r.below(n);
            tv = t;
            b = L[t * vc + (two ? vc - 1 - k : k)];
            break;
        }
        if (P.vdebug) {
            u32 x[8] = {1 + two, a0, a1, tv, b == NO_CELL ? NO_CELL : pa[b], b == NO_CELL ? NO_CELL : pb[b], tries, a};
            dbg_rec(P, w, R_MIGU, cv, i, x, 8);
        }
        if (b == NO_CELL) {
            skip++;
            continue;
        }
        u32 ia = ui[a], ib = ui[b];
        L[cv * vc + ia] = b;
        L[tv * vc + ib] = a;
        ui[a] = ib;
        ui[b] = ia;
        uv[a] = tv;
        uv[b] = cv;
        pa[a] = pa[b];
        pb[a] = pb[b];
        pa[b] = a0;
        pb[b] = a1;
        swaps++;
    }
    for (u32 u = 0; u < nu; u++) {
        perm[ua[u]] = pa[u];
        if (ub[u] != NO_CELL) perm[ub[u]] = pb[u];
    }
    *units = nu;
    *chosen = nch;
    *skips = skip;
    *nocc_out = nocc;
    return swaps;
}

extern "C" __global__ void __launch_bounds__(MB) vmix_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done) {
    __shared__ u64 ws[2][MB / 32];
    __shared__ u32 s_nb;
    if (halted(P, sidx)) return;
    u32 w = blockIdx.x, tid = threadIdx.x, nv = P.nves, vc = P.vcap, nc = P.ncells;
    u32 now = (u32)(P.step0[w] + done + 1);
    u32 every = P.vshuffle ? P.vshuffle : P.vbreak ? P.vbreak : P.vmigrate;
    if (every == 0 || now % every != 0 || P.extinct[w]) return;
    u64 base = (u64)w * nc;
    if (P.vmigrate) {
        // V_MIGRATE: the swaps (thread 0), then the molecules move to their cells, bonds and
        // reaction state intact (gathered by destination, then back in place)
        u32* perm = P.vperm + base;
        if (tid == 0) {
            u32 nu, nch, nsk, nocc;
            u32 sw = vmigrate(P, w, sidx, &nu, &nch, &nsk, &nocc);
            u64* ctr = P.ctr + (u64)w * NCTR;
            atomicAdd(ctr + C_VMIG, 1ull);
            atomicAdd(ctr + C_VSWAP, (u64)sw);
            atomicAdd(ctr + C_VSKIP, (u64)nsk);
            if (P.vdebug) {
                u32 x[5] = {nu, nch, sw, nsk, nocc};
                dbg_rec(P, w, R_MIG, 0, 0, x, 5);
            }
        }
        __syncthreads();
        for (u32 c = tid; c < nc; c += MB) {
            u64 gs = base + c;
            if (P.st[gs] == EMPTY || perm[c] == c) continue;
            u64 gd = base + perm[c];
            Cell n = P.cell[gs];
            if (P.st[gs] != FREE) n.partner = (u32)(base + perm[n.partner - base]);
            P.vcell2[gd] = n;
            const u8* sb = P.strand + gs * MAXB;
            u8* db = P.vstrand2 + gd * MAXB;
            for (u32 b = 0; b < n.hi; b++) db[b] = sb[b];
            P.vskey2[2 * gd] = P.skey[2 * gs];
            P.vskey2[2 * gd + 1] = P.skey[2 * gs + 1];
            P.vturn2[gd] = P.turn[gs];
            if (P.offlog) P.vborn2[gd] = P.born[gs];
        }
        __syncthreads();
        for (u32 c = tid; c < nc; c += MB) {
            if (P.st[base + c] == EMPTY || perm[c] == c) continue;
            u64 g = base + perm[c];
            u32 old = P.cell[g].hi;
            const Cell& n = P.vcell2[g];
            const u8* sb = P.vstrand2 + g * MAXB;
            u8* db = P.strand + g * MAXB;
            for (u32 b = 0; b < n.hi; b++) db[b] = sb[b];
            for (u32 b = n.hi; b < old; b++) db[b] = 0;
            P.cell[g] = n;
            P.skey[2 * g] = P.vskey2[2 * g];
            P.skey[2 * g + 1] = P.vskey2[2 * g + 1];
            P.turn[g] = P.vturn2[g];
            if (P.offlog) P.born[g] = P.vborn2[g];
        }
        return;
    }
    // 1. every bond is broken (World::release), each vesicle in sub-slot order; the lookups are
    // logged in vesicle order (the handles then move with their molecules)
    if (tid == 0) s_nb = 0;
    __syncthreads();
    u32 ns = P.nstream[w], nscan = 0;
    for (u32 c0 = 0; c0 < nv; c0 += MB) {
        u32 v = c0 + tid, nl = 0;
        if (v < nv) {
            u32 nb = 0;
            for (u32 k = 0; k < vc; k++) {
                u64 g = base + (u64)v * vc + k;
                nb += P.st[g] == ACTIVE || P.st[g] == PASSIVE;
                vunbind(P, w, v, 1, g);
            }
            if (nb) atomicAdd(&s_nb, nb);
            nl = P.vcnt[((u64)w * nv + v) * 2 + 1];
        }
        u64 x = nl, tot, off = block_scan(x, ws[nscan++ & 1], tot) - x;
        if (nl) vlookups(P, w, v, 1, 0, nl, ns + (u32)off, now);
        ns += (u32)tot;
    }
    if (tid == 0) P.nstream[w] = ns;
    __syncthreads();
    if (P.vbreak) {
        // V_BREAK: nothing moves
        if (tid == 0) {
            atomicAdd(P.ctr + (u64)w * NCTR + C_VBREAK, 1ull);
            if (P.vdebug) {
                u32 x[1] = {s_nb};
                dbg_rec(P, w, R_BREAK, 0, 0, x, 1);
            }
        }
        return;
    }
    // 2. the occupied cells in cell order: rank -> cell
    u32 *rank = P.vrank + base, *perm = P.vperm + base;
    u32 M = 0;
    for (u32 c0 = 0; c0 < nc; c0 += MB) {
        u32 c = c0 + tid;
        u64 x = c < nc && P.st[base + c] != EMPTY, tot;
        u64 pos = block_scan(x, ws[nscan++ & 1], tot) - x;
        if (x) rank[M + pos] = c;
        M += (u32)tot;
    }
    // 3. a uniform random permutation of the M molecules (Fisher-Yates on the step's shuffle seed)
    for (u32 i = tid; i < M; i += MB) perm[i] = i;
    __syncthreads();
    if (tid == 0 && M > 1) {
        Rng r;
        r.seed(P.skeys[(u64)sidx * P.nworlds + w]);
        for (u32 i = M - 1; i > 0; i--) {
            u32 j = r.below(i + 1);
            u32 x = perm[i];
            perm[i] = perm[j];
            perm[j] = x;
        }
    }
    __syncthreads();
    // 4. the molecule of rank i goes to the cell of rank perm[i]: gathered by destination
    for (u32 i = tid; i < M; i += MB) {
        u32 src = rank[i], dst = rank[perm[i]];
        u64 gs = base + src, gd = base + dst;
        const Cell& c = P.cell[gs];
        P.vcell2[gd] = c;
        const u8* sb = P.strand + gs * MAXB;
        u8* db = P.vstrand2 + gd * MAXB;
        for (u32 b = 0; b < c.hi; b++) db[b] = sb[b];
        P.vskey2[2 * gd] = P.skey[2 * gs];
        P.vskey2[2 * gd + 1] = P.skey[2 * gs + 1];
        P.vturn2[gd] = P.turn[gs];
        if (P.offlog) P.vborn2[gd] = P.born[gs];
    }
    __syncthreads();
    // 5. back in place (the occupied cells stay the same, so do their states: all free)
    for (u32 i = tid; i < M; i += MB) {
        u64 g = base + rank[i];
        u32 old = P.cell[g].hi;
        const Cell& n = P.vcell2[g];
        const u8* sb = P.vstrand2 + g * MAXB;
        u8* db = P.strand + g * MAXB;
        for (u32 b = 0; b < n.hi; b++) db[b] = sb[b];
        for (u32 b = n.hi; b < old; b++) db[b] = 0;
        P.cell[g] = n;
        P.skey[2 * g] = P.vskey2[2 * g];
        P.skey[2 * g + 1] = P.vskey2[2 * g + 1];
        P.turn[g] = P.vturn2[g];
        if (P.offlog) P.born[g] = P.vborn2[g];
    }
    __syncthreads();
    if (tid == 0) atomicAdd(P.ctr + (u64)w * NCTR + C_VSHUF, 1ull);
    if (P.vdebug) {
        if (tid == 0) {
            u32 x[1] = {M};
            dbg_rec(P, w, R_SHUF, 0, 0, x, 1);
        }
        for (u32 i = tid; i < M; i += MB) {
            u32 src = rank[i], dst = rank[perm[i]];
            u32 x[3] = {P.cell[base + dst].slot, src, dst};
            dbg_rec(P, w, R_SHUFM, src / vc, i, x, 3);
        }
    }
}

// ---- after vops and vmix: the slot labels of the removed molecules, one block of MB threads per world ----
//
// In merge order: the deaths (vesicle order), then the divisions' overwrites (the step's colour
// order, a colour's vesicles in index order), each onto the free list. Nothing is popped here (no
// product is placed), so the pushes go in at their offsets.

extern "C" __global__ void __launch_bounds__(MB) vmerge_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done) {
    __shared__ u64 ws[2][MB / 32];
    __shared__ u32 cum[65];
    if (halted(P, sidx)) return;
    u32 w = blockIdx.x, tid = threadIdx.x, nv = P.nves, vc = P.vcap;
    u32 now = (u32)(P.step0[w] + done + 1);
    const u32* order = P.order + ((u64)sidx * P.nworlds + w) * P.vncol;
    const u32* cnt = P.vcnt + (u64)w * nv * 2;
    if (tid == 0) {
        u32 a = 0;
        for (u32 p = 0; p < P.vncol; p++) {
            cum[p] = a;
            a += P.collen[order[p]];
        }
        cum[P.vncol] = a;
    }
    __syncthreads();
    u32 nfree = P.nfree[w], nscan = 0;
    u32* fl = P.freel + (u64)w * P.fcap;
    u64 carry = 0;
    for (u32 c0 = 0; c0 < 2 * nv; c0 += MB) {
        u32 e = c0 + tid, v = 0, n = 0;
        const VEv* ev = nullptr;
        if (e < nv) {
            v = e;
            if (cnt[2 * v] & VC_DEATH) n = cnt[2 * v] & 0xffffu;
        } else if (e < 2 * nv) {
            u32 q = e - nv, p = 0;
            while (cum[p + 1] <= q) p++;
            v = P.colcells[P.colstart[order[p]] + q - cum[p]];
            if (cnt[2 * v] & VC_DIV) n = cnt[2 * v] & 0xffffu;
        }
        if (n) ev = P.vev + ((u64)w * nv + v) * 3 * vc;
        // the removals (the releases' lookups are logged already)
        u64 x = 0;
        for (u32 i = 0; i < n; i++) x += ev[i].kind == VE_REMOVED;
        u64 tot, off = carry + block_scan(x, ws[nscan++ & 1], tot) - x;
        u32 ro = (u32)off;
        for (u32 i = 0; i < n; i++) {
            const VEv& d = ev[i];
            if (d.kind != VE_REMOVED) continue;
            u32 at = nfree + ro++;
            if (at < P.fcap) fl[at] = d.a;
            else atomicOr(P.err + w, ERR_STREAM);
        }
        carry += tot;
    }
    __syncthreads();
    if (tid == 0) {
        u32 R = (u32)carry, ns = P.nstream[w];
        P.nfree[w] = nfree + R;
        if (P.nslots[w] == nfree + R && P.extinct[w] == 0) P.extinct[w] = now;
        // an early drain when a log might not take one more step: a step looks up at most 3 per
        // cell (reactions) and 1 per molecule (division and shuffle releases), logs at most a kin
        // pair per cell and 3 deaths per cell (reactions, vesicle deaths and overwrites)
        u64 c = P.ncells;
        auto near = [](u32 used, u32 cap, u64 worst) { return (u64)used + worst > cap; };
        bool full = near(ns, P.scap, 4 * c) || near(P.alen[w], P.acap, P.acap / 4) || near(P.nkin[w], P.kcap, c)
                 || (P.offlog && near(P.ndeath[w], P.dcap, 3 * c)) || (P.vdivlog && near(P.ndiv[w], P.divcap, 2 * nv));
        if (full || (P.halt_test && (sidx + 1) % P.halt_test == 0)) *P.halt = sidx + 1;
    }
}
