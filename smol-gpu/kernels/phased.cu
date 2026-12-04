// PHASED on CUDA (spec: docs/gpu_phased_spike.md). A port of src/world/phased.rs for the
// classic chemistry; it must give the CPU's PHASED results bit for bit, so every line below
// mirrors a line there (or in reaction.rs / align.rs / rng.rs). Keep them in step.
//
// Layout: everything is indexed by cell (molecules never move under PHASED). A cell holds at most
// one molecule: its state (st), turn marker, a Cell record (slot label, species handle, length,
// bond) and a strand buffer of MAXB bytes (the CPU's zero-filled maxl + 1 byte buffer, padded).
// Slot indices are labels for the checkpoint only: the merge kernel keeps them, and the free
// list, exactly as World::commit does. Species ids are assigned on the host (see main.rs); the
// device stores a handle: an id, or (bit 31 set) the index of the lookup in the species stream
// since the last drain (resolve_kernel replaces every handle by its id at each drain).
//
// Species stream: one record (struct Rec) per species lookup, in World::commit's order: the
// sequence's key, what it is (a placed or lost product, a released molecule), the step, the
// bond's species handles (the parents of a new species) and the sequence itself, copied to a
// per-world byte arena when the action runs (a product's bytes are zeroed by the cut).
//
// Worlds of a batch share dimensions and parameters; world w's cells are w * ncells + c.
// Compile with --fmad=false: the alignment and probabilities must round exactly as on the CPU.

typedef unsigned long long u64;
typedef unsigned int u32;
typedef unsigned short u16;
typedef unsigned char u8;

#define MAXB 2048
#define NSYM 33

#define EMPTY 0
#define FREE 1
#define ACTIVE 2
#define PASSIVE 3

#define EV_PRODUCT 1
#define EV_SPECIES 2
#define EV_REMOVED 3
#define NO_CELL 0xffffffffu
#define HANDLE 0x80000000u

#define PI 0
#define PR 1
#define PW 2
#define PF 3

#define CONTINUE 0
#define ENDED 1
#define ACTIVE_DESTROYED 2
#define PASSIVE_DESTROYED 3
#define ABORT 4  // probe mode: the action needs a large alignment (it is replayed after it)

#define PROBE 0
#define REPLAY 1

// error flags (P.err[w])
#define ERR_STREAM 1
#define ERR_REPLAY 2
#define ERR_ARENA 4
#define ERR_KIN 8

// stream record kinds
#define SK_PLACED 1
#define SK_LOST 2
#define SK_RELEASE 3

// per-world counters (P.ctr): the progress line's (World::stats); kin binds of different handles
// are logged to P.kin and counted on the host
#define C_ENC 0
#define C_BIND 1
#define C_KIN 2
#define C_ENDED 3
#define C_PROD 4
#define C_DECAY 5
#define C_INSTR 6
#define NCTR 7

struct Cell {
    u32 slot;     // molecule slot label (checkpoint index)
    u32 sp;       // species handle
    u16 len;      // C strlen
    u16 hi;       // bytes at or past hi are zero
    u8 dirty;
    u8 side;      // pointer sides, bit k = side of pointer k (active only)
    u16 pad;
    u32 partner;  // global cell of the partner (bound only)
    u32 pos[8];   // pos[2k + s]: pointer k on side s (active only)
    u32 sp_act, sp_pas;
    u32 p0;       // f32 bits
    u32 copied;
};

struct Ev {
    u32 n;
    u32 kind[3];
    u32 a[3];    // PRODUCT: cell placed on (or NO_CELL); SPECIES: cell; REMOVED: slot
    u32 off[3];  // lookups: the sequence's offset in the arena
    u32 len[3];  // and its length
    u32 spa, spp;  // the bond's species handles (pair actions)
    u64 klo[3], khi[3];
};

// One species lookup in the stream (5 u64; main.rs reads them).
struct Rec {
    u64 klo, khi;
    u32 spa, spp;
    u32 now;
    u16 len;
    u8 kind, pad;
    u64 off;
};

// Mirrors DevWorld in main.rs (repr(C)).
struct DevWorld {
    u8* st;
    u32* turn;
    Cell* cell;
    u8* strand;
    Ev* ev;         // per phase of the step, per thread: the action's events
    u32* evlist;    // per phase, per world: maxcol anchors with events (unordered)
    u32* evsorted;  // per world: ncells, the step's anchors with events in merge order
    u32* evcount;   // per phase, per world
    u64* evoff;     // per world: ncells, (event offset << 32 | lookup offset) of each anchor
    u32* ops;       // per world: 3 * ncells free-list operations
    u32* freel;     // per world: fcap entries
    u32* nfree;
    u32* nslots;
    Rec* stream;    // per world: scap records
    u32* nstream;
    u8* arena;      // per world: acap bytes, the sequences of the stream's records
    u32* alen;      // per world: arena bytes used
    struct DP* scr; // alignment rows: MAXB + 1 per thread
    u64* ctr;       // per world: NCTR counters
    u64* kin;       // per world: kcap (handle, handle) pairs of binds
    u32* nkin;
    u64* keys;      // per step of the batch, per world
    u32* order;     // per step of the batch, per world: ncol colours
    u32* colcells;
    u32* colstart;
    u32* collen;
    u64* step0;     // per world: step at the start of the run
    u32* extinct;   // per world: first step that ended with no molecules
    float* score;   // 34 x 33 (row 33: gap scores)
    signed char* index;  // byte -> symbol index or -1
    u32* err;
    u64* stats;     // per world: NSTATS counters, or null
    u64* skey;      // per cell: key of the strand (2 u64), valid while the molecule is free
    struct BC* bcache;  // binding cache (shared by the batch: it depends only on the sequences)
    u32* bcount;    // entries in the binding cache
    u32 bmask;      // binding cache size - 1 (0: no cache)
    u32 queue;      // 1: large alignments go to a queue (align_kernel, replay_kernel); 0: the warp does them
    u32 gx, gy, ncells, nworlds, maxcol, ncol, maxl, fcap, scap, nthreads, acap, kcap;
    float mutate;
    u32 coop;       // alignments of more DP cells than this are done cooperatively
    double decay;
    struct Req* req;  // the phase's queued large alignments
    struct Al* res;   // their results
    u32* nreq;        // per phase: queued requests
};

#define NSTATS 17
// stats: 0 actions, 1 encounters (alignments for binding), 2 binds, 3 instructions,
// 4 products, 5 ended, 6 pair decays, 7 align cells (DP cells computed),
// 8 cycles in actions, 9 cycles in alignments, 10 max cycles of one action, 11 max cells of one alignment,
// 12 `$` alignments, 13 `$` cells, 14 `?` alignments, 15 `?` cells, 16 binding cache hits

__constant__ u8 KEY[NSYM + 1] = "ABC$DEF%GH^IJK?LMN}OPQ>RST=UVWXYZ";

// ---- random numbers (rng.rs, phased.rs mix64) ----

__device__ __forceinline__ u64 rotl(u64 x, int k) { return (x << k) | (x >> (64 - k)); }

__device__ __forceinline__ u64 mix64(u64 z) {
    z += 0x9e3779b97f4a7c15ull;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
}

struct Rng {
    u64 s0, s1, s2, s3;
    __device__ void seed(u64 seed) {
        // Xoshiro::new: splitmix64 outputs for seed + k * golden
        s0 = mix64(seed);
        s1 = mix64(seed + 0x9e3779b97f4a7c15ull);
        s2 = mix64(seed + 2 * 0x9e3779b97f4a7c15ull);
        s3 = mix64(seed + 3 * 0x9e3779b97f4a7c15ull);
    }
    __device__ u64 next_u64() {
        u64 r = rotl(s0 + s3, 23) + s0;
        u64 t = s1 << 17;
        s2 ^= s0;
        s3 ^= s1;
        s1 ^= s2;
        s0 ^= s3;
        s2 ^= t;
        s3 = rotl(s3, 45);
        return r;
    }
    __device__ double f64() { return (double)(next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    __device__ u32 below(u32 n) {
        u64 k = (u64)(f64() * (double)n);
        return k < (u64)(n - 1) ? (u32)k : n - 1;
    }
};

// ---- symbols ----

__device__ __forceinline__ bool is_letter(u8 c) { return c >= 'A' && c <= 'Z'; }
__device__ __forceinline__ u8 complement(u8 c) { return is_letter(c) ? (u8)((c - 'A' + 13) % 26 + 'A') : c; }

// ---- sequence keys (the host has the same function: main.rs gpu_key) ----

__device__ void seq_key(const u8* p, u32 n, u64& lo, u64& hi) {
    u64 h1 = 0x243f6a8885a308d3ull ^ (u64)n;
    u64 h2 = 0x13198a2e03707344ull + (u64)n;
    for (u32 i = 0; i < n; i += 8) {
        u64 w = 0;
        for (u32 b = 0; b < 8 && i + b < n; b++) w |= (u64)p[i + b] << (8 * b);
        h1 = mix64(h1 ^ w);
        h2 = mix64(rotl(h2, 29) ^ (w * 0xd6e8feb86659fd93ull));
    }
    lo = mix64(h1 ^ (h2 >> 7));
    hi = mix64(h2 ^ (h1 << 3));
}

// ---- alignment (align.rs) ----

struct Al {
    float score;
    u32 s1, e1, s2, e2, matches;
};

struct Shared {
    float sc[34 * 33];
    signed char ix[256];
};

// Smith-Waterman of complement(a[0..la]) against b[0..lb], as Aligner::align. Instead of the
// traceback matrix each cell carries its path's start and match count along the predecessor it
// chose (the same s1, s2, matches as the traceback). One row of state per thread, in its own
// contiguous scratch.
struct DP {
    float h;
    u32 st;  // path start: i << 16 | j
    u32 m;   // matches along the path
};

__device__ Al align(const u8* a, u32 la, const u8* b, u32 lb, const Shared& S, DP* row, u64* cells) {
    Al r = {0.0f, 0, 0, 0, 0, 0};
    if (la == 0 || lb == 0) return r;
#ifdef NOALIGN
    // timing experiments only (wrong dynamics): what the step costs without alignments
    r.score = 3.0f; r.e1 = la < 4 ? la : 4; r.e2 = lb < 4 ? lb : 4;
    return r;
#endif
    for (u32 j = 0; j <= lb; j++) row[j] = DP{0.0f, j, 0};  // start (0, j)
    float emax = 0.0f;
    u32 endi = 0, endj = 0, best_st = 0, best_m = 0;
    const float* gap = S.sc + 33 * 33;
    for (u32 i = 1; i <= la; i++) {
        int ai = S.ix[complement(a[i - 1])];
        float ga = gap[ai];
        const float* srow = S.sc + ai * 33;
        float dh = 0.0f;
        u32 dst = (i - 1) << 16;  // cell (i-1, 0): start (i-1, 0)
        u32 dm = 0;
        float lh = 0.0f;
        u32 lst = i << 16;  // cell (i, 0)
        u32 lm = 0;
        for (u32 j = 1; j <= lb; j++) {
            DP up = row[j];
            float uh = up.h;
            u32 ust = up.st, um = up.m;
            int bi = S.ix[b[j - 1]];
            float hv = 0.0f;
            int tv = 0;
            float m = dh + srow[bi];
            if (m > hv) { hv = m; tv = 1; }
            m = uh + ga;
            if (m > hv) { hv = m; tv = 2; }
            m = lh + gap[bi];
            if (m > hv) { hv = m; tv = 3; }
            u32 nst, nm;
            if (tv == 0) { nst = (i << 16) | j; nm = 0; }
            else if (tv == 1) { nst = dst; nm = dm + 1; }
            else if (tv == 2) { nst = ust; nm = um; }
            else { nst = lst; nm = lm; }
            row[j] = DP{hv, nst, nm};
            dh = uh; dst = ust; dm = um;
            lh = hv; lst = nst; lm = nm;
            if (hv > emax) { emax = hv; endi = i; endj = j; best_st = nst; best_m = nm; }
        }
    }
    if (cells) *cells += (u64)la * lb;
    r.score = emax;
    r.s1 = best_st >> 16;
    r.e1 = endi;
    r.s2 = best_st & 0xffff;
    r.e2 = endj;
    r.matches = best_m;
    return r;
}

// The same alignment computed by a whole warp (every lane calls it with the same arguments).
// Lane L owns a contiguous chunk of columns; rows run as a wavefront (lane L does row i at step
// i + L), each lane passing its last column's cell to the next lane. Every cell is computed
// exactly as in `align`; the best cell is the first maximum in row-major order, as there: each
// lane keeps its own first maximum (it visits its cells in row-major order), and the warp takes
// the largest score, ties to the smallest (i, j).
__device__ Al coop_align(const u8* a, u32 la, const u8* b, u32 lb, const Shared& S, DP* row) {
    Al r = {0.0f, 0, 0, 0, 0, 0};
    if (la == 0 || lb == 0) return r;
#ifdef NOALIGN
    r.score = 3.0f; r.e1 = la < 4 ? la : 4; r.e2 = lb < 4 ? lb : 4;
    return r;
#endif
    const u32 FULL = 0xffffffffu;
    u32 lane = threadIdx.x & 31;
    u32 cw = (lb + 31) / 32;
    u32 j0 = lane * cw + 1, j1 = (lane + 1) * cw < lb ? (lane + 1) * cw : lb;  // inclusive; empty if j0 > j1
    for (u32 j = j0; j <= j1; j++) row[j - j0] = DP{0.0f, j, 0};  // row 0: start (0, j)
    const float* gap = S.sc + 33 * 33;
    // the cell left of this lane's first column in the previous row (the diagonal of its first cell)
    float ph = 0.0f;
    u32 pst = j0 - 1, pm = 0;
    // this lane's last column in the row it just did (passed on to the next lane)
    float oh = 0.0f;
    u32 ost = 0, om = 0;
    float emax = 0.0f;
    u32 endi = 0, endj = 0, best_st = 0, best_m = 0;
    for (u32 tau = 1; tau <= la + 31; tau++) {
        float lh = __shfl_up_sync(FULL, oh, 1);
        u32 lst = __shfl_up_sync(FULL, ost, 1);
        u32 lm = __shfl_up_sync(FULL, om, 1);
        u32 i = tau - lane;  // wraps (large) when tau < lane
        if (i >= 1 && i <= la && j0 <= j1) {
            if (lane == 0) {  // column 0: start (i, 0)
                lh = 0.0f;
                lst = i << 16;
                lm = 0;
            }
            int ai = S.ix[complement(a[i - 1])];
            float ga = gap[ai];
            const float* srow = S.sc + ai * 33;
            float dh = ph;
            u32 dst = pst, dm = pm;
            ph = lh;  // the diagonal of the next row's first cell
            pst = lst;
            pm = lm;
            for (u32 j = j0; j <= j1; j++) {
                DP up = row[j - j0];
                float uh = up.h;
                u32 ust = up.st, um = up.m;
                int bi = S.ix[b[j - 1]];
                float hv = 0.0f;
                int tv = 0;
                float m = dh + srow[bi];
                if (m > hv) { hv = m; tv = 1; }
                m = uh + ga;
                if (m > hv) { hv = m; tv = 2; }
                m = lh + gap[bi];
                if (m > hv) { hv = m; tv = 3; }
                u32 nst, nm;
                if (tv == 0) { nst = (i << 16) | j; nm = 0; }
                else if (tv == 1) { nst = dst; nm = dm + 1; }
                else if (tv == 2) { nst = ust; nm = um; }
                else { nst = lst; nm = lm; }
                row[j - j0] = DP{hv, nst, nm};
                dh = uh; dst = ust; dm = um;
                lh = hv; lst = nst; lm = nm;
                if (hv > emax) { emax = hv; endi = i; endj = j; best_st = nst; best_m = nm; }
            }
            oh = lh;
            ost = lst;
            om = lm;
        }
    }
    for (int off = 16; off > 0; off >>= 1) {
        float e2 = __shfl_xor_sync(FULL, emax, off);
        u32 i2 = __shfl_xor_sync(FULL, endi, off), j2 = __shfl_xor_sync(FULL, endj, off);
        u32 s2 = __shfl_xor_sync(FULL, best_st, off), m2 = __shfl_xor_sync(FULL, best_m, off);
        bool take = e2 > emax || (e2 == emax && (i2 < endi || (i2 == endi && j2 < endj)));
        if (take) { emax = e2; endi = i2; endj = j2; best_st = s2; best_m = m2; }
    }
    r.score = emax;
    r.s1 = best_st >> 16;
    r.e1 = endi;
    r.s2 = best_st & 0xffff;
    r.e2 = endj;
    r.matches = best_m;
    return r;
}

__device__ __forceinline__ u32 al_len(const Al& a) {
    u32 x = a.e1 - a.s1, y = a.e2 - a.s2;
    return x < y ? x : y;
}

// bind_prob_rule with BINDLEN 0, BIND_T 0
__device__ float bind_prob(const Al& a) {
    u32 l = al_len(a);
    if (l <= 2) return 0.0f;
    double lb = (double)l - 1.124;
    float s = ((double)a.score < lb) ? a.score : (float)lb;
    return (float)((double)s / lb);
}

__device__ float search_prob(const Al& a) {
    double lb = (double)al_len(a) - 1.124;
    float s = ((double)a.score < lb) ? a.score : (float)lb;
    return (float)((double)s / lb);
}

__device__ float label_prob(const Al& a, u32 len) {
    float x = a.score / (float)len;
    return (float)pow((double)x, (double)len);
}

// ---- queued large alignments (P.queue) ----
//
// The act kernel runs every action in probe mode; one that needs a large alignment queues it and
// stops (nothing has changed but turn markers, set again on replay). align_kernel computes each
// queued alignment with a whole block; replay_kernel runs those actions again with the results.

struct Req {
    u32 t, la, lb, pad;
    const u8* a;
    const u8* b;
};

#define CW 4     // columns per thread
// queued alignments go to one of three queues by width: up to 128, 512 and 2048 columns,
// computed by blocks of 32, 128 and 512 threads
#define NQ 3
__device__ __forceinline__ u32 qclass(u32 lb) { return lb <= 32 * CW ? 0 : lb <= 128 * CW ? 1 : 2; }

// `align` computed by a block of BT threads: as coop_align (a row wavefront over column
// chunks), with each thread's CW columns in registers, the boundary cells passed through shared
// memory and a barrier per wavefront step. Lanes past ceil(lb / CW) idle.
// Group-wide barrier: a warp, or BT threads on named barrier `bar` (1-15; 0 is __syncthreads).
template <int BT>
__device__ __forceinline__ void gsync(u32 bar) {
    if (BT == 32) __syncwarp();
    else asm volatile("bar.sync %0, %1;" ::"r"(bar), "r"(BT) : "memory");
}

// Shared memory of the alignment kernel: per thread of the block, the boundary cells (double
// buffered) and the reduction slots; a group uses the slots of its own threads.
struct AlShared {
    float bh[2][512];
    u32 bs[2][512], bm[2][512];
    float re[512];
    u32 ri[512], rj[512], rs[512], rm[512];
};

template <int BT>
__device__ Al block_align(const u8* a, u32 la, const u8* b, u32 lb, const Shared& S, AlShared& H, u32 gbase, u32 bar) {
    float (*bh)[512] = H.bh;
    u32 (*bs)[512] = H.bs;
    u32 (*bm)[512] = H.bm;
    float* re = H.re + gbase;
    u32 *ri = H.ri + gbase, *rj = H.rj + gbase, *rs = H.rs + gbase, *rm = H.rm + gbase;
    Al r = {0.0f, 0, 0, 0, 0, 0};
    if (la == 0 || lb == 0) return r;
    u32 tid = threadIdx.x - gbase;
    u32 nl = (lb + CW - 1) / CW;
    u32 j0 = tid * CW + 1;
    u32 nj = j0 <= lb ? (lb - j0 + 1 < CW ? lb - j0 + 1 : CW) : 0;  // this lane's columns
    bool mine = tid < nl;
    float rh[CW];
    u32 rst[CW], rmt[CW];
    int bi[CW];
    float gb[CW];
#pragma unroll
    for (int x = 0; x < CW; x++) {
        rh[x] = 0.0f;
        rst[x] = j0 + x;  // row 0: start (0, j)
        rmt[x] = 0;
        bi[x] = (u32)x < nj ? S.ix[b[j0 - 1 + x]] : 0;
        gb[x] = S.sc[33 * 33 + bi[x]];
    }
    float ph = 0.0f;
    u32 pst = j0 - 1, pm = 0;
    float emax = 0.0f;
    u32 endi = 0, endj = 0, best_st = 0, best_m = 0;
    for (u32 tau = 1; tau + 1 <= la + nl; tau++) {
        u32 i = tau - tid;  // wraps (large) when tau < tid
        if (mine && i >= 1 && i <= la) {
            float lh;
            u32 lst, lm;
            if (tid == 0) {  // column 0: start (i, 0)
                lh = 0.0f;
                lst = i << 16;
                lm = 0;
            } else {
                u32 q = (tau - 1) & 1;
                lh = bh[q][gbase + tid - 1];
                lst = bs[q][gbase + tid - 1];
                lm = bm[q][gbase + tid - 1];
            }
            int ai = S.ix[complement(a[i - 1])];
            float ga = S.sc[33 * 33 + ai];
            const float* srow = S.sc + ai * 33;
            float dh = ph;
            u32 dst = pst, dm = pm;
            ph = lh;
            pst = lst;
            pm = lm;
#pragma unroll
            for (int x = 0; x < CW; x++) {
                if ((u32)x < nj) {
                    u32 j = j0 + x;
                    float uh = rh[x];
                    u32 ust = rst[x], um = rmt[x];
                    float hv = 0.0f;
                    int tv = 0;
                    float m = dh + srow[bi[x]];
                    if (m > hv) { hv = m; tv = 1; }
                    m = uh + ga;
                    if (m > hv) { hv = m; tv = 2; }
                    m = lh + gb[x];
                    if (m > hv) { hv = m; tv = 3; }
                    u32 nst, nm;
                    if (tv == 0) { nst = (i << 16) | j; nm = 0; }
                    else if (tv == 1) { nst = dst; nm = dm + 1; }
                    else if (tv == 2) { nst = ust; nm = um; }
                    else { nst = lst; nm = lm; }
                    rh[x] = hv; rst[x] = nst; rmt[x] = nm;
                    dh = uh; dst = ust; dm = um;
                    lh = hv; lst = nst; lm = nm;
                    if (hv > emax) { emax = hv; endi = i; endj = j; best_st = nst; best_m = nm; }
                }
            }
            u32 q = tau & 1;
            bh[q][gbase + tid] = lh;
            bs[q][gbase + tid] = lst;
            bm[q][gbase + tid] = lm;
        }
        gsync<BT>(bar);
    }
    re[tid] = emax; ri[tid] = endi; rj[tid] = endj; rs[tid] = best_st; rm[tid] = best_m;
    gsync<BT>(bar);
    if (tid == 0) {
        for (u32 k = 1; k < nl; k++) {
            bool take = re[k] > emax || (re[k] == emax && (ri[k] < endi || (ri[k] == endi && rj[k] < endj)));
            if (take) { emax = re[k]; endi = ri[k]; endj = rj[k]; best_st = rs[k]; best_m = rm[k]; }
        }
        r.score = emax;
        r.s1 = best_st >> 16;
        r.e1 = endi;
        r.s2 = best_st & 0xffff;
        r.e2 = endj;
        r.matches = best_m;
    }
    gsync<BT>(bar);
    return r;  // meaningful in the group's thread 0
}

// ---- the binding cache ----
//
// (initiator's sequence key, partner's sequence key) -> (p, s1, s2), as World::bind_cache (which is
// keyed by species ids; a free molecule's species matches its sequence). Results do not depend
// on it: an entry holds what the alignment gives. Entries are claimed with a CAS on `state`
// (0 empty, 1 being written, 2 ready) and published after their contents, so a reader sees a
// complete entry or none. The host empties the table when it is half full.

struct BC {
    u64 a0, a1, b0, b1;
    u32 p, s12, state, pad;
};

#define BC_PROBES 8

__device__ __forceinline__ u32 bc_slot(u64 a0, u64 b0, u64 b1) { return (u32)mix64(a0 ^ rotl(b0, 17) ^ (b1 * 0x9e3779b97f4a7c15ull)); }

__device__ bool bc_get(const DevWorld& P, u64 a0, u64 a1, u64 b0, u64 b1, float& p, u32& s1, u32& s2) {
    if (P.bmask == 0) return false;
    u32 h = bc_slot(a0, b0, b1);
    for (int q = 0; q < BC_PROBES; q++) {
        BC* e = P.bcache + ((h + q) & P.bmask);
        u32 st = *(volatile u32*)&e->state;
        if (st == 0) return false;
        if (st != 2) continue;
        __threadfence();
        volatile BC* v = e;
        if (v->a0 == a0 && v->a1 == a1 && v->b0 == b0 && v->b1 == b1) {
            p = __uint_as_float(v->p);
            s1 = v->s12 >> 16;
            s2 = v->s12 & 0xffff;
            return true;
        }
    }
    return false;
}

__device__ void bc_put(const DevWorld& P, u64 a0, u64 a1, u64 b0, u64 b1, float p, u32 s1, u32 s2) {
    if (P.bmask == 0) return;
    u32 h = bc_slot(a0, b0, b1);
    for (int q = 0; q < BC_PROBES; q++) {
        BC* e = P.bcache + ((h + q) & P.bmask);
        if (atomicCAS(&e->state, 0u, 1u) == 0u) {
            e->a0 = a0; e->a1 = a1; e->b0 = b0; e->b1 = b1;
            e->p = __float_as_uint(p);
            e->s12 = s1 << 16 | s2;
            __threadfence();
            atomicExch(&e->state, 2u);
            atomicAdd(P.bcount, 1u);
            return;
        }
    }
}

// ---- one action ----

struct Ptr {
    u32 pos[8];
    u32 side;
    __device__ u32 sd(int k) const { return (side >> k) & 1; }
    __device__ u32 get(int k) const { return pos[2 * k + sd(k)]; }
    __device__ void set(int k, u32 v) { pos[2 * k + sd(k)] = v; }
    __device__ void bump(int k, u32 by) { pos[2 * k + sd(k)] += by; }
    __device__ void set_side(int k, u32 s) { side = (side & ~(1u << k)) | (s << k); }
};

struct Act {
    const DevWorld& P;
    const Shared& S;
    u32 w, base, t;  // world, its first cell, thread
    u32 now;
    Rng rng;
    Ev ev;
    u32 cnt[NCTR];
    u64* stats;
    // a product cut by `%` this instruction (its bytes are zeroed when it is placed)
    bool prod;
    u32 prod_site, prod_at, prod_len;
    // a large alignment: PROBE records it (need) and the action stops; the warp computes it;
    // REPLAY runs the action again from its start and gets the result
    int mode;
    bool need;
    const u8* ra;
    const u8* rb;
    u32 rla, rlb;
    Al res;

    __device__ Act(const DevWorld& P_, const Shared& S_) : P(P_), S(S_) {}

    __device__ __forceinline__ u8* buf(u32 g) { return P.strand + (u64)g * MAXB; }
    __device__ __forceinline__ Cell& C(u32 g) { return P.cell[g]; }
    __device__ __forceinline__ void stat(int k, u64 v) { if (stats) stats[k] += v; }
    __device__ __forceinline__ void count(int k) { cnt[k]++; }
    __device__ __forceinline__ u64 stats_max() { return stats ? stats[11] : 0; }
    __device__ __forceinline__ void set_stats_max(u64 v) { if (stats) stats[11] = v; }

    __device__ void push_ev(u32 kind, u32 a, u64 lo, u64 hi, u32 off = 0, u32 len = 0) {
        u32 i = ev.n++;
        ev.kind[i] = kind;
        ev.a[i] = a;
        ev.off[i] = off;
        ev.len[i] = len;
        ev.klo[i] = lo;
        ev.khi[i] = hi;
    }

    // copy a looked-up sequence to the world's arena; returns its offset
    __device__ u32 save_seq(const u8* p, u32 n) {
        u32 o = atomicAdd(P.alen + w, n);
        if ((u64)o + n > P.acap) {
            atomicOr(P.err + w, ERR_ARENA);
            return 0;
        }
        u8* d = P.arena + (u64)w * P.acap + o;
        for (u32 i = 0; i < n; i++) d[i] = p[i];
        return o;
    }

    // the 8 neighbours in World::neighbours_into order (dy outer, dx inner, each -1, 0, 1)
    __device__ void neighbours(u32 c, u32* out) {
        u32 gx = P.gx, gy = P.gy, x = c % gx, y = c / gx;
        u32 k = 0;
        u32 dys[3] = {gy - 1, 0, 1}, dxs[3] = {gx - 1, 0, 1};
        for (int a = 0; a < 3; a++) {
            u32 ny = y + dys[a];
            if (ny >= gy) ny -= gy;
            for (int b = 0; b < 3; b++) {
                if (a == 1 && b == 1) continue;
                u32 nx = x + dxs[b];
                if (nx >= gx) nx -= gx;
                out[k++] = base + ny * gx + nx;
            }
        }
    }

    __device__ Al al(const u8* a, u32 la, const u8* b, u32 lb) {
        if ((u64)la * lb > P.coop) {
            if (mode == PROBE) {
                need = true;
                ra = a; rb = b; rla = la; rlb = lb;
                return Al{0.0f, 0, 0, 0, 0, 0};
            }
            if (a != ra || b != rb || la != rla || lb != rlb) P.err[w] |= ERR_REPLAY;
            stat(7, (u64)la * lb);
            if ((u64)la * lb > stats_max()) set_stats_max((u64)la * lb);
            return res;
        }
        u64 cells = 0;
        long long c0 = clock64();
        Al r = align(a, la, b, lb, S, P.scr + (u64)t * (MAXB + 1), stats ? &cells : nullptr);
        if (stats) {
            stats[9] += clock64() - c0;
            stat(7, cells);
            if (cells > stats[11]) stats[11] = cells;
        }
        return r;
    }

    __device__ void remove(u32 g) {
        P.st[g] = EMPTY;
        push_ev(EV_REMOVED, C(g).slot, 0, 0);
    }

    __device__ void release(u32 g) {
        P.st[g] = FREE;
        Cell& c = C(g);
        if (!c.dirty) return;
        u64 lo, hi;
        seq_key(buf(g), c.len, lo, hi);
        P.skey[2 * g] = lo;
        P.skey[2 * g + 1] = hi;
        push_ev(EV_SPECIES, g, lo, hi, save_seq(buf(g), c.len), c.len);
    }

    // place_product: the piece cut from prod_site at prod_at, prod_len bytes
    __device__ void place_product(u32 near) {
        u32 nb[8], empty[8], n = 0;
        neighbours(near - base, nb);
        for (int k = 0; k < 8; k++)
            if (P.st[nb[k]] == EMPTY) empty[n++] = nb[k];
        u8* src = buf(prod_site) + prod_at;
        u64 lo, hi;
        seq_key(src, prod_len, lo, hi);
        // the whole piece (species.tsv has it even when the strand is truncated)
        u32 off = save_seq(src, prod_len);
        if (n == 0) {
            push_ev(EV_PRODUCT, NO_CELL, lo, hi, off, prod_len);
        } else {
            u32 at = empty[rng.below(n)];
            // Strand::new truncates to maxl (the key is of the whole piece)
            u32 L = prod_len < P.maxl ? prod_len : P.maxl;
            u8* dst = buf(at);
            Cell& d = C(at);
            for (u32 i = 0; i < L; i++) dst[i] = src[i];
            for (u32 i = L; i < d.hi; i++) dst[i] = 0;
            d.len = (u16)L;
            d.hi = (u16)L;
            d.dirty = 1;
            if (L == prod_len) {
                P.skey[2 * at] = lo;
                P.skey[2 * at + 1] = hi;
            } else {
                seq_key(dst, L, P.skey[2 * at], P.skey[2 * at + 1]);
            }
            P.st[at] = FREE;
            P.turn[at] = now;  // products don't act in the step they're made
            push_ev(EV_PRODUCT, at, lo, hi, off, prod_len);
        }
        for (u32 i = 0; i < prod_len; i++) src[i] = 0;  // the cut, deferred (see cleave)
    }

    __device__ u8 at(const u8* b, u32 i) { return i < MAXB ? b[i] : 0; }

    __device__ u32 label_len(const u8* b, u32 at_) {
        u32 n = 0;
        while (is_letter(at(b, at_ + 1 + n))) n++;
        return n;
    }

    // Strand::put
    __device__ void put(u32 g, u32 i, u8 ch) {
        if (i >= P.maxl + 1) return;
        u8* b = buf(g);
        Cell& c = C(g);
        b[i] = ch;
        if (i + 1 > c.hi) c.hi = (u16)(i + 1);
        c.dirty = 1;
        if (ch == 0) {
            if (i < c.len) c.len = (u16)i;
        } else if (i == c.len) {
            u32 L = c.len + 1;
            while (L < MAXB && b[L] != 0) L++;
            c.len = (u16)L;
        }
    }

    // exec_step for the active `own` bound to `par`
    __device__ int exec_step(Ptr& p, u32 own, u32 par) {
        u32 G[2] = {par, own};  // side 1 = own
        u32 sI = p.sd(PI), ip = p.get(PI);
        u8 c = at(buf(G[sI]), ip);
        switch (c) {
        case '$': {
            u32 len = label_len(buf(G[sI]), ip);
            if (len == 0) {
                p.set_side(PF, sI);
                p.set(PF, ip);
            } else {
                u32 sF = p.sd(PF);
                Al a = al(buf(G[sI]) + ip + 1, len, buf(G[sF]), C(G[sF]).len);
                if (need) return ABORT;
                stat(12, 1);
                stat(13, (u64)len * C(G[sF]).len);
                float prob = search_prob(a);
                float rno = (float)rng.f64();
                if (rno < prob) {
                    p.set(PF, a.e2);
                } else {
                    p.set_side(PF, sI);
                    p.set(PF, ip + len);
                }
            }
            p.bump(PI, 1);
            break;
        }
        case '>': {
            u8 m = at(buf(G[sI]), ip + 1);
            int tg = m == 'B' ? PR : m == 'C' ? PW : PI;
            u32 fs = p.sd(PF), fp = p.get(PF);
            p.set_side(tg, fs);
            p.set(tg, fp);
            p.bump(PI, 1);
            break;
        }
        case '^': {
            u8 m = at(buf(G[sI]), ip + 1);
            int tg = m == 'A' ? PI : m == 'B' ? PR : m == 'C' ? PW : PF;
            p.side ^= 1u << tg;
            p.bump(PI, 1);
            break;
        }
        case '?': {
            u32 len = label_len(buf(G[sI]), ip);
            u32 sR = p.sd(PR), rp = p.get(PR);
            bool at_end = at(buf(G[sR]), rp) == 0;
            u32 next = ip + 1, newip;
            if (len <= 1) {
                newip = at_end ? next + len + 1 : next + len;
            } else {
                u32 m = 0;
                while (m < len && at(buf(G[sR]), rp + m) != 0) m++;
                Al a = al(buf(G[sI]) + next, len, buf(G[sR]) + (m ? rp : 0), m);
                if (need) return ABORT;
                stat(14, 1);
                stat(15, (u64)len * m);
                float prob = label_prob(a, len);
                float rno = (float)rng.f64();
                newip = rno < prob ? next + len + 1 : next + len;
            }
            p.set(PI, newip);
            break;
        }
        case '=':
            return copy(p, G);
        case '%':
            return cleave(p, G);
        case 0:
        case '}':
            return ENDED;
        default:
            p.bump(PI, 1);
        }
        return CONTINUE;
    }

    __device__ void write(Ptr& p, u32* G, u8 ch) { put(G[p.sd(PW)], p.get(PW), ch); }

    __device__ int copy(Ptr& p, u32* G) {
        u32 maxl = P.maxl;
        if (p.get(PW) >= maxl || p.get(PR) >= maxl) {
            p.bump(PI, 1);
            return ENDED;
        }
        u8 ch = at(buf(G[p.sd(PR)]), p.get(PR));
        if (ch != 0) {
            float m = P.mutate;
            float rno = (float)rng.f64();
            if (rno < m) {
                float r2 = (float)rng.f64();
                if (r2 < 0.5f) {
                    write(p, G, ch);
                    p.bump(PW, 1);
                    u32 k = (u32)((float)rng.f64() * (float)NSYM);
                    write(p, G, KEY[k < NSYM - 1 ? k : NSYM - 1]);
                    p.bump(PW, 1);
                }
                p.bump(PR, 1);
            } else {
                u8 out = ch;
                if (rno < m + m) {
                    int i = S.ix[ch];
                    u8 a = KEY[(i + NSYM - 1) % NSYM], b = KEY[(i + 1) % NSYM];
                    u8 n0 = S.ix[a] < S.ix[b] ? a : b, n1 = S.ix[a] < S.ix[b] ? b : a;
                    float r3 = (float)rng.f64();
                    out = ceilf(2.0f * r3) <= 1.0f ? n0 : n1;
                }
                write(p, G, out);
                p.bump(PW, 1);
                p.bump(PR, 1);
            }
        }
        p.bump(PI, 1);
        return CONTINUE;
    }

    __device__ int cleave(Ptr& p, u32* G) {
        u32 fs = p.sd(PF), fpos = p.get(PF);
        Cell& site = C(G[fs]);
        u32 len = site.len;
        if (fpos < len) {
            // the cut piece's bytes are copied and zeroed by place_product (nothing reads them
            // in between: the CPU zeroes them here)
            prod = true;
            prod_site = G[fs];
            prod_at = fpos;
            prod_len = len - fpos;
            site.len = (u16)fpos;
            site.dirty = 1;
            u32 plen = C(G[0]).len, alen = C(G[1]).len;
            if (plen > 0) {
                for (int k = 0; k < 4; k++)
                    if (p.pos[2 * k] > plen) p.pos[2 * k] = plen;
            } else {
                for (int k = 0; k < 4; k++) p.pos[2 * k] = 0;
                p.side = 0xf;
            }
            if (alen > 0) {
                for (int k = 0; k < 4; k++)
                    if (p.pos[2 * k + 1] > alen) p.pos[2 * k + 1] = alen;
            } else {
                for (int k = 0; k < 4; k++) p.pos[2 * k + 1] = 0;
                if (plen > 0) p.side = 0;
            }
            if (alen == 0) return ACTIVE_DESTROYED;
            if (plen == 0) return PASSIVE_DESTROYED;
        }
        p.bump(PI, 1);
        return CONTINUE;
    }

    __device__ void act_free(u32 g) {
        if (rng.f64() < P.decay) {
            remove(g);
            return;
        }
        // RATE 1: always a turn, no draw
        u32 nb[8], cand[8], n = 0;
        neighbours(g - base, nb);
        for (int k = 0; k < 8; k++) {
            u32 j = nb[k];
            if (P.st[j] == FREE && P.turn[j] < now) cand[n++] = j;
        }
        if (n == 0) return;
        u32 b = cand[rng.below(n)];
        stat(1, 1);
        count(C_ENC);
        u64 a0 = P.skey[2 * g], a1 = P.skey[2 * g + 1], b0 = P.skey[2 * b], b1 = P.skey[2 * b + 1];
        float p;
        u32 s1, s2;
        if (bc_get(P, a0, a1, b0, b1, p, s1, s2)) {
            stat(16, 1);
        } else {
            Al a = al(buf(g), C(g).len, buf(b), C(b).len);
            if (need) return;
            p = bind_prob(a);
            s1 = a.s1;
            s2 = a.s2;
            bc_put(P, a0, a1, b0, b1, p, s1, s2);
        }
        float rno = (float)rng.f64();
        if (rno >= p) return;
        u32 act, pas, ai, pi;
        if (s1 >= s2) { act = g; pas = b; ai = s1; pi = s2; }
        else { act = b; pas = g; ai = s2; pi = s1; }
        stat(2, 1);
        count(C_BIND);
        P.turn[b] = now;
        Cell& ca = C(act);
        Cell& cp = C(pas);
        // kin: the same species id; equal handles are, different ones may be (resolved on the host)
        if (ca.sp == cp.sp) {
            count(C_KIN);
        } else if ((ca.sp | cp.sp) & HANDLE) {
            u32 i = atomicAdd(P.nkin + w, 1u);
            if (i < P.kcap) P.kin[(u64)w * P.kcap + i] = (u64)ca.sp | (u64)cp.sp << 32;
            else atomicOr(P.err + w, ERR_KIN);
        }
        ca.partner = pas;
        for (int k = 0; k < 4; k++) {
            ca.pos[2 * k] = pi;
            ca.pos[2 * k + 1] = ai;
        }
        ca.side = 0xf;
        ca.sp_act = ca.sp;
        ca.sp_pas = cp.sp;
        ca.p0 = __float_as_uint(p);
        ca.copied = 0;
        ca.dirty = 0;
        cp.partner = act;
        cp.dirty = 0;
        P.st[act] = ACTIVE;
        P.st[pas] = PASSIVE;
    }

    __device__ void act_pair(u32 act) {
        Cell& ca = C(act);
        u32 pas = ca.partner;
        P.turn[pas] = now;
        if (rng.f64() < P.decay) {
            stat(6, 1);
            count(C_DECAY);
            remove(act);
            remove(pas);
            return;
        }
        Ptr p;
        for (int k = 0; k < 8; k++) p.pos[k] = ca.pos[k];
        p.side = ca.side;
        ev.spa = ca.sp_act;
        ev.spp = ca.sp_pas;
        prod = false;
        int out = exec_step(p, act, pas);
        if (out == ABORT) return;  // nothing has changed but turn markers (set again on replay)
        for (int k = 0; k < 8; k++) ca.pos[k] = p.pos[k];
        ca.side = (u8)p.side;
        stat(3, 1);
        count(C_INSTR);
        if (prod) {
            stat(4, 1);
            count(C_PROD);
            place_product(act);
        }
        switch (out) {
        case ENDED:
            stat(5, 1);
            count(C_ENDED);
            release(act);
            release(pas);
            break;
        case ACTIVE_DESTROYED:
            remove(act);
            release(pas);
            break;
        case PASSIVE_DESTROYED:
            remove(pas);
            release(act);
            break;
        }
    }
};

__device__ void load_shared(const DevWorld& P, Shared& S) {
    for (u32 i = threadIdx.x; i < 34 * 33; i += blockDim.x) S.sc[i] = P.score[i];
    for (u32 i = threadIdx.x; i < 256; i += blockDim.x) S.ix[i] = P.index[i];
    __syncthreads();
}

// One phase: every action anchored on the cells of each world's colour for this phase.
// sidx: the step's index in the uploaded batch (keys, order); done: steps run so far.
// The anchor of act-kernel thread t in this phase: false if nothing acts there.
__device__ bool anchor(const DevWorld& P, u32 t, u32 sidx, u32 done, u32 phase, u32& w, u32& k, u32& c, u32& base, u32& g, u32& now, u8& s) {
    w = 0; k = 0; c = 0; base = 0; g = 0; now = 0; s = EMPTY;
    if (t >= P.nworlds * P.maxcol) return false;
    w = t / P.maxcol;
    k = t % P.maxcol;
    u32 colour = P.order[((u64)sidx * P.nworlds + w) * P.ncol + phase];
    if (k >= P.collen[colour]) return false;
    c = P.colcells[P.colstart[colour] + k];
    base = w * P.ncells;
    g = base + c;
    now = (u32)(P.step0[w] + done + 1);
    s = P.st[g];
    // a pair acts from its active's cell
    return !(s == EMPTY || s == PASSIVE || P.turn[g] >= now);
}

__device__ void run_action(Act& A, u32 g, u8 s, u64 key, u32 c, int mode) {
    A.mode = mode;
    A.need = false;
    A.ev.n = 0;
    A.ev.spa = A.ev.spp = 0;
    for (int i = 0; i < NCTR; i++) A.cnt[i] = 0;
    A.rng.seed(mix64(key ^ mix64((u64)c)));
    A.P.turn[g] = A.now;
    A.stat(0, 1);
    if (s == FREE) A.act_free(g);
    else A.act_pair(g);
}

// act_kernel sums the counters per block in shared memory (one global atomic per counter, world
// and block): rows for the block's first CB worlds; any later world goes straight to P.ctr
#define CB 4
struct BlockCtr {
    u32 w0;
    u32 c[CB][NCTR];
};

__device__ void finish_action(const DevWorld& P, Act& A, u64* local, u64* gstats, long long c0, u32 phase, u32 w, u32 k, u32 t, BlockCtr* bc = nullptr) {
    for (int i = 0; i < NCTR; i++) {
        if (!A.cnt[i]) continue;
        if (bc && w - bc->w0 < CB) atomicAdd(&bc->c[w - bc->w0][i], A.cnt[i]);
        else atomicAdd(P.ctr + (u64)w * NCTR + i, (u64)A.cnt[i]);
    }
    if (gstats) {
        local[8] = clock64() - c0;
        local[10] = local[8];
        for (int i = 0; i < NSTATS; i++)
            if (local[i] && i != 10 && i != 11) atomicAdd(gstats + i, local[i]);
        atomicMax(gstats + 10, local[10]);
        atomicMax(gstats + 11, local[11]);
    }
    if (A.ev.n) {
        P.ev[(u64)phase * P.nthreads + t] = A.ev;
        u32 i = atomicAdd(P.evcount + phase * P.nworlds + w, 1);
        P.evlist[((u64)phase * P.nworlds + w) * P.maxcol + i] = k;
    }
}

extern "C" __global__ void act_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase) {
    __shared__ Shared S;
    __shared__ BlockCtr bc;
    if (threadIdx.x < CB * NCTR) bc.c[threadIdx.x / NCTR][threadIdx.x % NCTR] = 0;
    if (threadIdx.x == 0) bc.w0 = blockIdx.x * blockDim.x / P.maxcol;
    load_shared(P, S);  // (syncs the block)
    // every lane stays to the end: in warp mode the warp computes large alignments together
    u32 t = blockIdx.x * blockDim.x + threadIdx.x;
    u32 w, k, c, base, g, now;
    u8 s;
    bool active = anchor(P, t, sidx, done, phase, w, k, c, base, g, now, s);
    Act A(P, S);
    A.w = w;
    A.base = base;
    A.t = t;
    A.now = now;
    A.need = false;
    u64 local[NSTATS] = {0};
    u64* gstats = P.stats && active ? P.stats + (u64)w * NSTATS : nullptr;
    A.stats = gstats ? local : nullptr;
    u64 key = active ? P.keys[(u64)sidx * P.nworlds + w] : 0;
    long long c0 = clock64();
    if (active) run_action(A, g, s, key, c, PROBE);
    if (P.queue) {
        if (A.need) {
            // queued: align_kernel and replay_kernel finish it
            u32 cls = qclass(A.rlb);
            u32 r = atomicAdd(P.nreq + phase * NQ + cls, 1);
            P.req[(u64)cls * P.nthreads + r] = Req{t, A.rla, A.rlb, 0, A.ra, A.rb};
            active = false;  // replay_kernel finishes it
        }
    } else {
        // the warp's large alignments, one at a time, then their actions again
        u32 pend = __ballot_sync(0xffffffffu, A.need);
        if (pend) {
            while (pend) {
                int src = __ffs(pend) - 1;
                pend &= pend - 1;
                const u8* a = (const u8*)__shfl_sync(0xffffffffu, (u64)A.ra, src);
                const u8* b = (const u8*)__shfl_sync(0xffffffffu, (u64)A.rb, src);
                u32 la = __shfl_sync(0xffffffffu, A.rla, src), lb = __shfl_sync(0xffffffffu, A.rlb, src);
                Al r = coop_align(a, la, b, lb, S, P.scr + (u64)t * (MAXB + 1));
                if ((threadIdx.x & 31) == (u32)src) A.res = r;
            }
            if (A.need) {
                for (int i = 0; i < NSTATS; i++) local[i] = 0;
                run_action(A, g, s, key, c, REPLAY);
            }
        }
    }
    if (active) finish_action(P, A, local, gstats, c0, phase, w, k, t, &bc);
    __syncthreads();
    if (threadIdx.x < CB * NCTR) {
        u32 i = threadIdx.x / NCTR, v = bc.c[i][threadIdx.x % NCTR];
        if (v) atomicAdd(P.ctr + (u64)(bc.w0 + i) * NCTR + threadIdx.x % NCTR, (u64)v);
    }
}

// Queue mode: every queued alignment of the phase. Blocks of 512 threads take work items: one
// wide alignment (queue 2), four medium ones (queue 1, a group of 128 threads each) or sixteen
// narrow ones (queue 0, a warp each).
static_assert(MAXB <= 512 * CW, "block_align covers MAXB columns");
template <int BT>
__device__ void align_one(const DevWorld& P, const Shared& S, AlShared& H, u32 cls, u32 r, u32 n, u32 gbase, u32 bar) {
    if (r >= n) return;  // the whole group leaves together
    Req q = P.req[(u64)cls * P.nthreads + r];
    Al a = block_align<BT>(q.a, q.la, q.b, q.lb, S, H, gbase, bar);
    if (threadIdx.x == gbase) P.res[(u64)cls * P.nthreads + r] = a;
}

extern "C" __global__ void __launch_bounds__(512, 2) align_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase) {
    __shared__ Shared S;
    __shared__ AlShared H;
    load_shared(P, S);
    u32 n0 = P.nreq[phase * NQ], n1 = P.nreq[phase * NQ + 1], n2 = P.nreq[phase * NQ + 2];
    u32 m1 = (n1 + 3) / 4, m0 = (n0 + 15) / 16;
    for (u32 it = blockIdx.x; it < n2 + m1 + m0; it += gridDim.x) {
        if (it < n2) {
            align_one<512>(P, S, H, 2, it, n2, 0, 0);
        } else if (it < n2 + m1) {
            u32 grp = threadIdx.x / 128;
            align_one<128>(P, S, H, 1, (it - n2) * 4 + grp, n1, grp * 128, 1 + grp);
        } else {
            u32 grp = threadIdx.x / 32;
            align_one<32>(P, S, H, 0, (it - n2 - m1) * 16 + grp, n0, grp * 32, 0);
        }
        __syncthreads();
    }
}

// Queue mode: the queued actions again, with their alignments.
extern "C" __global__ void replay_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase) {
    __shared__ Shared S;
    load_shared(P, S);
    u32 n0 = P.nreq[phase * NQ], n1 = P.nreq[phase * NQ + 1], n = n0 + n1 + P.nreq[phase * NQ + 2];
    for (u32 rr = blockIdx.x * blockDim.x + threadIdx.x; rr < n; rr += gridDim.x * blockDim.x) {
        u32 cls = rr < n0 ? 0 : rr < n0 + n1 ? 1 : 2;
        u64 r = (u64)cls * P.nthreads + (rr - (cls == 0 ? 0 : cls == 1 ? n0 : n0 + n1));
        Req q = P.req[r];
        u32 t = q.t, w, k, c, base, g, now;
        u8 s;
        anchor(P, t, sidx, done, phase, w, k, c, base, g, now, s);
        Act A(P, S);
        A.w = w;
        A.base = base;
        A.t = t;
        A.now = now;
        u64 local[NSTATS] = {0};
        u64* gstats = P.stats ? P.stats + (u64)w * NSTATS : nullptr;
        A.stats = gstats ? local : nullptr;
        A.ra = q.a; A.rb = q.b; A.rla = q.la; A.rlb = q.lb;
        A.res = P.res[r];
        long long c0 = clock64();
        run_action(A, g, s, P.keys[(u64)sidx * P.nworlds + w], c, REPLAY);
        finish_action(P, A, local, gstats, c0, phase, w, k, t);
    }
}

// After a step: each world's events in phase order, then anchor-cell order (World::commit after
// each phase). Nothing a merge writes (slot labels, species handles, the free list) is read again
// in the same step (released molecules and products have had their turn), so one merge per step
// gives what a merge after every phase would. One block (1024 threads) per world:
// 1. sort each phase's anchors; 2. scan their event and lookup counts; 3. in parallel, write the
// species lookups to the stream and the handles to the cells, and list the free-list operations;
// 4. one thread runs the free list (a stack: Removed pushes, a placed product pops) in shared memory.

#define MB 1024
#define STK 8192
#define OP_PUSH 0u
#define OP_POP 1u
#define OP_NONE 2u

__device__ __forceinline__ const Ev& ev_at(const DevWorld& P, u32 w, u32 code) {
    u32 p = code / P.maxcol, k = code % P.maxcol;
    return P.ev[(u64)p * P.nthreads + (u64)w * P.maxcol + k];
}

extern "C" __global__ void merge_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase_unused) {
    __shared__ u32 pbase[64];
    __shared__ u64 sc[MB];
    __shared__ u32 stk[STK];
    __shared__ u32 n_anchor, n_pop;
    __shared__ u64 carry;
    u32 w = blockIdx.x, tid = threadIdx.x;
    u32 nc = P.ncells;
    if (tid == 0) {
        u32 acc = 0;
        for (u32 p = 0; p < P.ncol; p++) {
            pbase[p] = acc;
            acc += P.evcount[p * P.nworlds + w];
        }
        n_anchor = acc;
        n_pop = 0;
        carry = 0;
    }
    __syncthreads();
    u32 A = n_anchor;
    u32* sorted = P.evsorted + (u64)w * nc;
    // 1. rank sort within each phase (anchor indices are distinct)
    for (u32 p = 0; p < P.ncol; p++) {
        u32 n = P.evcount[p * P.nworlds + w];
        const u32* list = P.evlist + ((u64)p * P.nworlds + w) * P.maxcol;
        for (u32 i = tid; i < n; i += MB) {
            u32 v = list[i], r = 0;
            for (u32 j = 0; j < n; j++) r += list[j] < v;
            sorted[pbase[p] + r] = p * P.maxcol + v;
        }
    }
    __syncthreads();
    // 2. exclusive scan of (events, lookups) per anchor
    u64* off = P.evoff + (u64)w * nc;
    for (u32 c0 = 0; c0 < A; c0 += MB) {
        u32 q = c0 + tid;
        u64 v = 0;
        if (q < A) {
            const Ev& e = ev_at(P, w, sorted[q]);
            u32 lk = 0;
            for (u32 j = 0; j < e.n; j++) lk += e.kind[j] != EV_REMOVED;
            v = ((u64)e.n << 32) | lk;
        }
        sc[tid] = v;
        __syncthreads();
        for (u32 d = 1; d < MB; d <<= 1) {
            u64 x = tid >= d ? sc[tid - d] : 0;
            __syncthreads();
            sc[tid] += x;
            __syncthreads();
        }
        if (q < A) off[q] = carry + sc[tid] - v;
        __syncthreads();
        if (tid == 0) carry += sc[MB - 1];
        __syncthreads();
    }
    u32 E = (u32)(carry >> 32), L = (u32)carry;
    // 3. lookups and free-list operations
    u32 ns = P.nstream[w];
    Rec* stream = P.stream + (u64)w * P.scap;
    u32 now = (u32)(P.step0[w] + done + 1);
    u32* ops = P.ops + (u64)w * 3 * nc;
    for (u32 q = tid; q < A; q += MB) {
        const Ev& e = ev_at(P, w, sorted[q]);
        u32 eo = (u32)(off[q] >> 32), lo = (u32)off[q];
        for (u32 j = 0; j < e.n; j++) {
            u32 a = e.a[j], op = OP_NONE << 30;
            if (e.kind[j] == EV_REMOVED) {
                op = OP_PUSH << 30 | a;
            } else {
                // a species lookup: logged in order, resolved on the host
                u32 idx = ns + lo++;
                if (idx < P.scap) {
                    Rec r;
                    r.klo = e.klo[j];
                    r.khi = e.khi[j];
                    r.spa = e.spa;
                    r.spp = e.spp;
                    r.now = now;
                    r.len = (u16)e.len[j];
                    r.kind = e.kind[j] == EV_SPECIES ? SK_RELEASE : a == NO_CELL ? SK_LOST : SK_PLACED;
                    r.pad = 0;
                    r.off = e.off[j];
                    stream[idx] = r;
                } else {
                    atomicOr(P.err + w, ERR_STREAM);
                }
                u32 h = HANDLE | idx;
                if (e.kind[j] == EV_SPECIES) {
                    P.cell[a].sp = h;
                } else if (a != NO_CELL) {
                    P.cell[a].sp = h;
                    op = OP_POP << 30 | (a - w * nc);
                    atomicAdd(&n_pop, 1u);
                }
            }
            ops[eo + j] = op;
        }
    }
    __syncthreads();
    // 4. the free list: its top (as much as the pops can reach) in shared memory
    u32 nfree = P.nfree[w], nslots = P.nslots[w];
    u32* fl = P.freel + (u64)w * P.fcap;
    u32 K = nfree < n_pop ? nfree : n_pop;
    bool fits = K + E <= STK;
    u32 lo = nfree - K;  // fl[lo..] is the window
    if (fits)
        for (u32 i = tid; i < K; i += MB) stk[i] = fl[lo + i];
    __syncthreads();
    if (tid == 0) {
        u32* T = fits ? stk : fl + lo;
        u32 top = K;
        // a pop below the window can only happen when the window is the whole list (K == nfree)
        for (u32 i = 0; i < E; i++) {
            u32 op = ops[i], kind = op >> 30, x = op & 0x3fffffffu;
            if (kind == OP_PUSH) {
                T[top++] = x;
            } else if (kind == OP_POP) {
                u32 slot = top > 0 ? T[--top] : nslots++;
                P.cell[(u64)w * nc + x].slot = slot;
            }
        }
        n_anchor = top;  // reused: the window's new size
        P.nslots[w] = nslots;
        P.nfree[w] = lo + top;
        P.nstream[w] = ns + L;
        for (u32 p = 0; p < P.ncol; p++) P.evcount[p * P.nworlds + w] = 0;
        if (w == 0)
            for (u32 p = 0; p < P.ncol * NQ; p++) P.nreq[p] = 0;
        if (nslots == lo + top && P.extinct[w] == 0) P.extinct[w] = now;
    }
    __syncthreads();
    if (fits)
        for (u32 i = tid; i < n_anchor; i += MB) fl[lo + i] = stk[i];
}

// After a drain: every handle in the cells (species, and a bond's species) becomes its id
// (ids: this drain's lookups, world w's from idsoff[w]); then each cell's species (0 if empty),
// slot label and length go to gat (3 u32 per cell) for the outputs.
extern "C" __global__ void resolve_kernel(const __grid_constant__ DevWorld P, const u32* ids, const u32* idsoff, u32* gat) {
    u64 n = (u64)P.nworlds * P.ncells;
    for (u64 g = (u64)blockIdx.x * blockDim.x + threadIdx.x; g < n; g += (u64)gridDim.x * blockDim.x) {
        const u32* id = ids + idsoff[g / P.ncells];
        u8 s = P.st[g];
        Cell& c = P.cell[g];
        if (s != EMPTY) {
            if (c.sp & HANDLE) c.sp = id[c.sp & ~HANDLE];
            if (s == ACTIVE) {
                if (c.sp_act & HANDLE) c.sp_act = id[c.sp_act & ~HANDLE];
                if (c.sp_pas & HANDLE) c.sp_pas = id[c.sp_pas & ~HANDLE];
            }
        }
        gat[3 * g] = s != EMPTY ? c.sp : 0;
        gat[3 * g + 1] = c.slot;
        gat[3 * g + 2] = c.len;
    }
}
