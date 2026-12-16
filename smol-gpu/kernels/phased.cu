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
// CELL_ENERGY (stage 2): per cell, the cell's energy (ce) and its molecule's tank; influx_kernel
// and field_kernel do World::energy_influx before each step's phases. The f64 sums that only
// feed energy.tsv are left to the host, which adds them in the CPU's order: field_kernel logs
// each step's influx and cap excess per block of cells (in cell order), and the merge writes each
// action's energy flows (struct ED, World's EDelta) to a record stream in commit order. Integer flows are
// counters. OFFSPRINGLOG: each removal logs its molecule's species, lifetime and offspring
// counts (integer totals, so in any order).
//
// Worlds of a batch share dimensions and parameters; world w's cells are w * ncells + c.
// Compile with --fmad=false: the alignment, probabilities and energy must round exactly as on
// the CPU.

typedef unsigned long long u64;
typedef unsigned int u32;
typedef unsigned short u16;
typedef unsigned char u8;

#define MAXB 2048

#define EMPTY 0
#define FREE 1
#define ACTIVE 2
#define PASSIVE 3

#define EV_PRODUCT 1
#define EV_SPECIES 2
#define EV_REMOVED 3
#define EV_PRODUCT_ID 4  // a product of a species the device knows (off: its id; no sequence)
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

// energy_pre's verdict (phased.rs EPre)
#define EP_SKIP 0
#define EP_STALL 1
#define EP_STEP 2
#define EP_COPY 3

// error flags (P.err[w])
#define ERR_STREAM 1
#define ERR_REPLAY 2
#define ERR_ARENA 4
#define ERR_KIN 8
#define ERR_POS 16
#define ERR_EREC 32
#define ERR_FIELD 64
#define ERR_DEATH 128
#define ERR_DBG 256
#define ERR_DIVLOG 512

// stream record kinds (| SK_ID: the species id is known, in `off`, and there is no sequence)
#define SK_PLACED 1
#define SK_LOST 2
#define SK_RELEASE 3
#define SK_ID 4

// per-world counters (P.ctr): the progress line's (World::stats); kin binds of different handles
// are logged to P.kin and counted on the host
#define C_ENC 0
#define C_BIND 1
#define C_KIN 2
#define C_ENDED 3
#define C_PROD 4
#define C_DECAY 5
#define C_INSTR 6
// CELL_ENERGY's integer flows (EnergyStats)
#define C_CPAID 7
#define C_STALL 8
#define C_LYSIS 9
#define C_LREL 10
#define C_LSYMS 11
// VESICLES: divisions, random vesicle deaths, overwrites (a daughter replacing a neighbour),
// products lost to a full vesicle, shuffles; V_BREAK's breaks, V_MIGRATE's events, swaps and skips
#define C_VDIV 12
#define C_VDEATH 13
#define C_VOVER 14
#define C_VLOST 15
#define C_VSHUF 16
#define C_VBREAK 17
#define C_VMIG 18
#define C_VSWAP 19
#define C_VSKIP 20
#define NCTR 21

// 64 bytes, one cache line (main.rs: CW words; image and texts follow this layout)
struct __align__(64) Cell {
    u32 slot;     // molecule slot label (checkpoint index)
    u32 sp;       // species handle
    u16 len;      // C strlen
    u16 hi;       // bytes at or past hi are zero
    u8 dirty;
    u8 side;      // pointer sides, bit k = side of pointer k (active only)
    u8 xm;        // EXECLOG, active only: side bits of the `=` since binding or the last product
    u8 pad;
    u32 partner;  // global cell of the partner (bound only)
    u16 pos[8];   // pos[2k + s]: pointer k on side s (active only; below MAXB + a few)
    u32 sp_act, sp_pas;
    u32 p0;       // f32 bits
    u32 copied;
    u32 orig;     // CELL_ENERGY, active only: the bond's orig (active's | passive's << 16)
    u32 made, mcop;  // OFFSPRINGLOG: the molecule's placed products and placed exact copies
};

struct Ev {
    u32 n;
    u32 kind[3];
    u32 a[3];    // PRODUCT: cell placed on (or NO_CELL); SPECIES: cell; REMOVED: slot
    u32 off[3];  // lookups: the sequence's offset in the arena
    u32 len[3];  // and its length
    u32 spa, spp;  // the bond's species handles (pair actions)
    u32 hased;   // the action has energy flows (P.ed, same index)
    u64 klo[3], khi[3];
};

// One action's f64 energy flows (EDelta), each summed in the action's own order, and its species
// entry (the executing species: spent from tank and cell are spent_mol and spent_cell)
#define F_DECAY 0
#define F_LOST 1
#define F_LYSIS 2
#define F_COPY 3
#define F_CAP 4
#define F_STEP 5
#define F_SMOL 6
#define F_SCELL 7
struct ED {
    double f[8];
    u32 sp, lysed, has_sp, pad;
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
    u32* evmask;    // per phase, per world: ceil(maxcol / 32) words, bit k: anchor k has events
    u32* evsorted;  // per world: ncells, the step's anchors with events in merge order
    u64* evoff;     // per world: ncells, (event offset << 32 | lookup offset) of each anchor
    u32* ops;       // per world: 3 * ncells free-list operations
    u32* freel;     // per world: fcap entries
    u32* nfree;
    u32* nslots;
    Rec* stream;    // per world: scap records
    u32* nstream;
    u8* arena;      // per world: acap bytes, the sequences of the stream's records
    u32* alen;      // per world: arena bytes used
    struct DP* scr; // alignment rows: srow per thread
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
    float* score;   // 35 x 34 (row 34: gap scores; 33-symbol languages leave column and row 33 unused)
    signed char* index;  // byte -> symbol index or -1
    u32* err;
    u64* stats;     // per world: NSTATS counters, or null
    u64* skey;      // per cell: key of the strand (2 u64), valid while the molecule is free
    struct BC* bcache;  // binding cache (shared by the batch: it depends only on the sequences)
    u32* bcount;    // entries in the binding cache
    u32 bmask;      // binding cache size - 1 (0: no cache)
    u32 queue;      // 1: large alignments go to a queue (align_kernel, replay_kernel); 0: the warp does them
    u32 gx, gy, ncells, nworlds, maxcol, ncol, maxl, fcap, scap, nthreads, acap, kcap;
    u32 srow, pad0;   // srow: DP entries of scratch per thread (serial and coop_align rows)
    struct SpC* spc;  // per world: spmask + 1 entries, species the host knows (key -> id)
    u32 spmask, pad1; // table size - 1 (0: no table)
    float mutate;
    u32 coop;       // alignments of more DP cells than this are done cooperatively
    double decay;
    struct Req* req;  // the phase's queued large alignments
    struct Al* res;   // their results
    u32* nreq;        // per phase: queued requests
    // stage 2 (CELL_ENERGY, LYSIS, E_STEP, OFFSPRINGLOG)
    double* ce;       // per cell: the cell's energy
    double* ce2;      // per cell: its energy after the influx (influx_kernel, for field_kernel)
    double* tank;     // per cell: its molecule's tank
    u32* born;        // per cell: its molecule's birth step (OFFSPRINGLOG)
    ED* ed;           // per phase, per thread (as ev): the action's energy flows
    u64* erec;        // per world: ecap words, the energy records of this drain
    u32* nerec;       // per world: words used
    u32* erec_end;    // per world, per step of the batch: end of the step's records
    u64* fhdr;        // per world, per step of the batch, per block of FB cells: field header
    u64* fval;        // per world: fvcap words, the field's logged values
    u32* nfv;
    u64* deaths;      // per world: dcap records of 2 words (OFFSPRINGLOG)
    u32* ndeath;
    double e_max, e_influx, e_diffuse, e_return, e_mol_max, e_lysis, e_step;
    u32 energy, lysis, offlog, nblk, drain, ecap, fvcap, dcap;
    // early drains: the step count at which this batch stops (0: none), set by merge_kernel when a
    // per-drain log could not take another step; halt_test N (--test-early-drain): also after
    // every N steps of a batch, to exercise the path
    u32* halt;
    u32 halt_test;
    u32 execlog;  // EXECLOG: products carry their execution code (Rec.pad)
    // VESICLES (docs/b2_vesicles.md; vesicles.cu): vesicle v of world w holds the cells
    // w * ncells + v * vcap + k, k < vcap (sub-slots); vcap 0: off
    u32 vcap, nves;
    u32 vgx, vgy;
    u32 vncol, vdebug;  // division colours (order: vncol per step and world); V_DEBUG
    u32 vshuffle, dbgcap;
    double v_decay;
    u32* vmark;         // per world, per vesicle: the step in which a division overwrote or made it
    u32* vcnt;          // per world, per vesicle: 2 words, its VEv records (see vesicles.cu)
    struct VEv* vev;    // per world, per vesicle: 3 * vcap records
    u64* skeys;         // per step of the batch, per world: the shuffle's seed (a world-RNG draw)
    u32* vrank;         // shuffle scratch, per cell of each world: cell of rank i, permutation
    u32* vperm;
    Cell* vcell2;       // shuffle scratch, per cell: the permuted molecules
    u8* vstrand2;
    u64* vskey2;
    u32* vborn2;
    u32* vturn2;
    u32* dbg;           // V_DEBUG: per world, dbgcap records of 16 u32
    u32* ndbg;
    u64* phist;         // V_DEBUG: per world, 64 x 64 counts of partner choices (eligible, rank)
    u32 vbreak, vmigrate;  // V_BREAK, V_MIGRATE (0: off)
    double v_mfrac;        // V_MIGRATE_FRAC
    u32* vmig;          // V_MIGRATE scratch, per world: 8 * ncells + 2 * nves words (vesicles.cu vmigrate)
    u32 vdivlog, divcap;  // V_DIVLOG; records per world per drain
    u32* divlog;        // V_DIVLOG: per world, divcap records of 4 u32 (vesicles.cu vdlog)
    u32* ndiv;          // V_DIVLOG: per world, records this drain
    // B2b V_DECAY_CHEM (docs/b2b_durability.md; vesicles.cu vops_kernel): death probability
    // V_DECAY x w / w_seed; w a vesicle's mean molecule weight (wtab, per byte), or (decoupled)
    // a random other occupied vesicle's. A molecule's weight override (knockout filler): its
    // cell's `orig` word as f32 bits, 0 = none (orig is CELL_ENERGY's, which VESICLES rejects)
    u32 vdchem, vdecouple;
    double w_seed;
    double* wtab;       // 256 symbol weights
    double* vw;         // per world, per vesicle: w at this step's death roll (-1: empty)
    u32* vlist;         // per world: 2 x nves, the occupied vesicles in index order, and each one's place
    // the 2021 paper's rules (docs/gpu_paper.md), per world: OLD_* bits; null when no world uses them
    u32* oldr;
    // POINTERS / POINTERS_WEND (docs/two_to_tango.md section 2), per world: PC_* bits; null when
    // every world of the batch has the default (2222, WEND 0, FEND 0)
    u32* ptrc;
    // docs/language_search.md: the language (classic: lcopy 1, largs 0, llabel 1, the 33-symbol
    // alphabet and classic neighbours); the score table above is the language's (35 x 34)
    u8* lkey;           // the nsym symbols in table order (insertions)
    u8* lnbr;           // per byte: its two mutation neighbours in the language's order
    u32 nsym, lcopy, largs, llabel;
};

// OLD_*: per-world bits of P.oldr
#define OLD_PARTNER 1u   // COMPAT_PARTNER: the first free neighbour in scan order (World::scan_order)
#define OLD_TURN 2u      // ENCOUNTER_TURN: a failed encounter also uses up the partner's turn
#define OLD_DELETION 4u  // COMPAT_DELETION: a copy-deletion also skips the next instruction

// PC_*: per-world bits of P.ptrc. Bit k (k = PI, PR, PW, PF): pointer k is fixed; bit 4 + k: the
// side it is fixed on (1 = own strand, 0 = partner's, as Ptr::side); PC_WEND: POINTERS_WEND;
// PC_FEND: POINTERS_FEND
#define PC_WEND 0x100u
#define PC_FEND 0x200u
__device__ __forceinline__ bool pc_held(u32 pc, int k, u32 s) { return ((pc >> k) & 1u) && ((pc >> (4 + k)) & 1u) != s; }

// the batch stopped before this step (an early drain): every kernel of the step does nothing
__device__ __forceinline__ bool halted(const DevWorld& P, u32 sidx) {
    u32 h = *(volatile const u32*)P.halt;
    return h != 0 && sidx >= h;
}

#define NSTATS 17
// stats: 0 actions, 1 encounters (alignments for binding), 2 binds, 3 instructions,
// 4 products, 5 ended, 6 pair decays, 7 align cells (DP cells computed),
// 8 cycles in actions, 9 cycles in alignments, 10 max cycles of one action, 11 max cells of one alignment,
// 12 `$` alignments, 13 `$` cells, 14 `?` alignments, 15 `?` cells, 16 binding cache hits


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
    u32 s1, e1, s2, e2;
};

#define SST 34  // row stride of the score table (MAXSYM)
struct Shared {
    float sc[35 * SST];   // substitution scores; row 34: gap scores (all equal: `gap`)
    signed char ix[256];  // byte -> symbol index or -1
    signed char cix[256]; // byte -> index of its complement (the rows of an alignment)
    float gap;            // the gap score (main.rs checks that the gap row is constant)
    u8 nb[256][2];        // mutation neighbours (DevWorld::lnbr)
    u8 key[SST];          // the alphabet (DevWorld::lkey)
};

// Smith-Waterman of complement(a[0..la]) against b[0..lb], as Aligner::align. Instead of the
// traceback matrix each cell carries its path's start along the predecessor it chose (the same
// s1, s2 as the traceback). Every version below computes every cell with the same arithmetic in
// the same order, and picks the first maximum in row-major order.
struct __align__(8) DP {
    float h;
    u32 st;  // path start: i << 16 | j
};

#ifdef NOALIGN
// timing experiments only (wrong dynamics): what the step costs without alignments
#define NOALIGN_RETURN { r.score = 3.0f; r.e1 = la < 4 ? la : 4; r.e2 = lb < 4 ? lb : 4; return r; }
#else
#define NOALIGN_RETURN
#endif

// One cell: the best of diagonal, up and left (each + its score) and 0, with the path start: as
// the CPU's traceback, the last candidate strictly greater than the best so far wins, in the
// order 0, diagonal, up, left. Selects, not branches (lanes differ in which one wins).
#define SW_CELL(dh, dst, uh, ust, lh, lst, s, i, j, hv, nst) {        \
    hv = 0.0f; nst = (i) << 16 | (j);                                  \
    float m_ = dh + s; bool p_ = m_ > hv;                              \
    hv = p_ ? m_ : hv; nst = p_ ? dst : nst;                           \
    m_ = uh + g; p_ = m_ > hv;                                         \
    hv = p_ ? m_ : hv; nst = p_ ? ust : nst;                           \
    m_ = lh + g; p_ = m_ > hv;                                         \
    hv = p_ ? m_ : hv; nst = p_ ? lst : nst; }

// the larger score; ties to the smaller (i, j) (the first maximum in row-major order)
__device__ __forceinline__ bool al_better(float e2, u32 i2, u32 j2, float e, u32 i, u32 j) {
    return e2 > e || (e2 == e && (i2 < i || (i2 == i && j2 < j)));
}

// reduce (emax, endi, endj, best_st) over a warp (every lane ends with the result)
__device__ __forceinline__ void warp_best(float& emax, u32& endi, u32& endj, u32& best_st) {
    for (int off = 16; off > 0; off >>= 1) {
        float e2 = __shfl_xor_sync(0xffffffffu, emax, off);
        u32 i2 = __shfl_xor_sync(0xffffffffu, endi, off), j2 = __shfl_xor_sync(0xffffffffu, endj, off);
        u32 s2 = __shfl_xor_sync(0xffffffffu, best_st, off);
        if (al_better(e2, i2, j2, emax, endi, endj)) { emax = e2; endi = i2; endj = j2; best_st = s2; }
    }
}

__device__ __forceinline__ Al al_result(float emax, u32 endi, u32 endj, u32 best_st) {
    Al r;
    r.score = emax;
    r.s1 = best_st >> 16;
    r.e1 = endi;
    r.s2 = best_st & 0xffff;
    r.e2 = endj;
    return r;
}

// Serial, one row of state in the thread's own scratch (row: lb + 1 entries).
__device__ Al align(const u8* a, u32 la, const u8* b, u32 lb, const Shared& S, DP* row, u64* cells) {
    Al r = {0.0f, 0, 0, 0, 0};
    if (la == 0 || lb == 0) return r;
    NOALIGN_RETURN
    for (u32 j = 0; j <= lb; j++) row[j] = DP{0.0f, j};  // start (0, j)
    float emax = 0.0f;
    u32 endi = 0, endj = 0, best_st = 0;
    const float g = S.gap;
    for (u32 i = 1; i <= la; i++) {
        const float* srow = S.sc + S.cix[a[i - 1]] * SST;
        float dh = 0.0f, lh = 0.0f;
        u32 dst = (i - 1) << 16, lst = i << 16;  // cells (i-1, 0) and (i, 0)
        for (u32 j = 1; j <= lb; j++) {
            DP up = row[j];
            float hv;
            u32 nst;
            SW_CELL(dh, dst, up.h, up.st, lh, lst, srow[S.ix[b[j - 1]]], i, j, hv, nst);
            row[j] = DP{hv, nst};
            dh = up.h; dst = up.st;
            lh = hv; lst = nst;
            if (hv > emax) { emax = hv; endi = i; endj = j; best_st = nst; }
        }
    }
    if (cells) *cells += (u64)la * lb;
    return al_result(emax, endi, endj, best_st);
}

// A whole warp (every lane calls it with the same arguments), lb <= 32 * CWW: lane L owns columns
// L*CWW+1 .. (L+1)*CWW, kept in registers; rows run as a wavefront (lane L does
// row i at step i + L), each lane passing its last column's cell to the next by shuffle.
template <int CWW>
__device__ Al warp_align(const u8* a, u32 la, const u8* b, u32 lb, const Shared& S) {
    Al r = {0.0f, 0, 0, 0, 0};
    if (la == 0 || lb == 0) return r;
    NOALIGN_RETURN
    const u32 FULL = 0xffffffffu;
    const float g = S.gap;
    // CWW columns per lane (the last lane with columns may have fewer; the lanes after it none):
    // every lane computes CWW cells, the ones past lb only for show (they never win, and their
    // boundary goes to a lane without columns)
    u32 lane = threadIdx.x & 31;
    u32 j0 = lane * CWW + 1;
    u32 nj = j0 <= lb ? (lb - j0 + 1 < CWW ? lb - j0 + 1 : CWW) : 0;
    float rh[CWW];
    u32 rst[CWW];
    int bi[CWW];
#pragma unroll
    for (int x = 0; x < CWW; x++) {
        rh[x] = 0.0f;
        rst[x] = j0 + x;  // row 0: start (0, j)
        bi[x] = (u32)x < nj ? S.ix[b[j0 - 1 + x]] : 0;
    }
    float ph = 0.0f, oh = 0.0f;
    u32 pst = j0 - 1, ost = 0;
    float emax = 0.0f;
    u32 endi = 0, endj = 0, best_st = 0;
    for (u32 tau = 1; tau <= la + 31; tau++) {
        float lh = __shfl_up_sync(FULL, oh, 1);
        u32 lst = __shfl_up_sync(FULL, ost, 1);
        u32 i = tau - lane;  // wraps (large) when tau < lane
        if (i >= 1 && i <= la && nj > 0) {
            if (lane == 0) {  // column 0: start (i, 0)
                lh = 0.0f;
                lst = i << 16;
            }
            const float* srow = S.sc + S.cix[a[i - 1]] * SST;
            float dh = ph;
            u32 dst = pst;
            ph = lh;
            pst = lst;
#pragma unroll
            for (int x = 0; x < CWW; x++) {
                u32 j = j0 + x;
                float uh = rh[x], hv;
                u32 ust = rst[x], nst;
                SW_CELL(dh, dst, uh, ust, lh, lst, srow[bi[x]], i, j, hv, nst);
                rh[x] = hv; rst[x] = nst;
                dh = uh; dst = ust;
                lh = hv; lst = nst;
                if (hv > emax && (u32)x < nj) { emax = hv; endi = i; endj = j; best_st = nst; }
            }
            oh = lh;
            ost = lst;
        }
    }
    warp_best(emax, endi, endj, best_st);
    return al_result(emax, endi, endj, best_st);
}

// As warp_align for any lb: each lane's columns in its own scratch row (row: cw entries).
__device__ Al coop_align(const u8* a, u32 la, const u8* b, u32 lb, const Shared& S, DP* row) {
    Al r = {0.0f, 0, 0, 0, 0};
    if (la == 0 || lb == 0) return r;
    NOALIGN_RETURN
    const u32 FULL = 0xffffffffu;
    const float g = S.gap;
    u32 lane = threadIdx.x & 31;
    u32 cw = (lb + 31) / 32;
    u32 j0 = lane * cw + 1, j1 = (lane + 1) * cw < lb ? (lane + 1) * cw : lb;  // inclusive; empty if j0 > j1
    for (u32 j = j0; j <= j1; j++) row[j - j0] = DP{0.0f, j};  // row 0: start (0, j)
    float ph = 0.0f, oh = 0.0f;
    u32 pst = j0 - 1, ost = 0;
    float emax = 0.0f;
    u32 endi = 0, endj = 0, best_st = 0;
    for (u32 tau = 1; tau <= la + 31; tau++) {
        float lh = __shfl_up_sync(FULL, oh, 1);
        u32 lst = __shfl_up_sync(FULL, ost, 1);
        u32 i = tau - lane;
        if (i >= 1 && i <= la && j0 <= j1) {
            if (lane == 0) {
                lh = 0.0f;
                lst = i << 16;
            }
            const float* srow = S.sc + S.cix[a[i - 1]] * SST;
            float dh = ph;
            u32 dst = pst;
            ph = lh;
            pst = lst;
            for (u32 j = j0; j <= j1; j++) {
                DP up = row[j - j0];
                float hv;
                u32 nst;
                SW_CELL(dh, dst, up.h, up.st, lh, lst, srow[S.ix[b[j - 1]]], i, j, hv, nst);
                row[j - j0] = DP{hv, nst};
                dh = up.h; dst = up.st;
                lh = hv; lst = nst;
                if (hv > emax) { emax = hv; endi = i; endj = j; best_st = nst; }
            }
            oh = lh;
            ost = lst;
        }
    }
    warp_best(emax, endi, endj, best_st);
    return al_result(emax, endi, endj, best_st);
}

// A whole warp for la <= 32 (short labels against long strands, `$` searches): lane r owns row
// r + 1 and sweeps the columns, one per step (lane r does column j at step j + r); the cell above
// comes from lane r - 1 by shuffle, the diagonal is the cell above of the previous column.
__device__ Al row_align(const u8* a, u32 la, const u8* b, u32 lb, const Shared& S) {
    Al r = {0.0f, 0, 0, 0, 0};
    if (la == 0 || lb == 0) return r;
    NOALIGN_RETURN
    const u32 FULL = 0xffffffffu;
    const float g = S.gap;
    u32 lane = threadIdx.x & 31, i = lane + 1;
    bool mine = i <= la;
    const float* srow = S.sc + (mine ? S.cix[a[i - 1]] : 0) * SST;
    float lh = 0.0f, dh = 0.0f, oh = 0.0f;
    u32 lst = i << 16, dst = (i - 1) << 16, ost = 0;  // cells (i, 0) and (i-1, 0)
    float emax = 0.0f;
    u32 endi = 0, endj = 0, best_st = 0;
    // the symbol of the column this lane does next, loaded a step ahead
    u8 nxt = lane == 0 ? b[0] : 0;
    for (u32 tau = 1; tau + 1 <= lb + la; tau++) {
        float uh = __shfl_up_sync(FULL, oh, 1);
        u32 ust = __shfl_up_sync(FULL, ost, 1);
        u32 j = tau - lane;  // wraps (large) when tau < lane
        u8 bc = nxt;
        nxt = j + 1 >= 1 && j + 1 <= lb ? b[j] : 0;
        if (lane == 0) {  // row 0: start (0, j)
            uh = 0.0f;
            ust = j;
        }
        if (mine && j >= 1 && j <= lb) {
            float hv;
            u32 nst;
            SW_CELL(dh, dst, uh, ust, lh, lst, srow[S.ix[bc]], i, j, hv, nst);
            dh = uh; dst = ust;
            lh = hv; lst = nst;
            oh = hv; ost = nst;
            if (hv > emax) { emax = hv; endi = i; endj = j; best_st = nst; }
        }
    }
    warp_best(emax, endi, endj, best_st);
    return al_result(emax, endi, endj, best_st);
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

// docs/language_search.md 1.3 (reaction.rs label_x, ipow, lang_search_prob, lang_label_prob):
// x = clamp(score / len, 0, 1); powers by repeated multiplication in double, as the CPU
__device__ __forceinline__ double label_x(float score, u32 len) {
    float x = score / (float)len;
    return (double)(x > 1.0f ? 1.0f : x > 0.0f ? x : 0.0f);
}
__device__ __forceinline__ double ipow(double x, u32 k) {
    double r = 1.0;
    for (u32 i = 0; i < k; i++) r *= x;
    return r;
}
__device__ float lang_search_prob(const Al& a, u32 len, u32 label) {
    double x = label_x(a.score, len);
    return (float)(label == 0 ? x * x * x : x);
}
__device__ float lang_label_prob(const Al& a, u32 len, u32 label) {
    double x = label_x(a.score, len);
    return (float)(label == 0 ? ipow(x, 2 * len) : len % 2 == 0 ? ipow(x, len / 2) : ipow(x, len / 2) * sqrt(x));
}
// L_ARGS 1: the block of an argument letter (A-F I, G-M R, N-S W, T-Z F), -1 for a non-letter
__device__ __forceinline__ int lblock(u8 m) {
    return m >= 'A' && m <= 'F' ? PI : m >= 'G' && m <= 'M' ? PR : m >= 'N' && m <= 'S' ? PW : m >= 'T' && m <= 'Z' ? PF : -1;
}
// the target of a `^X` or `+X` argument
__device__ __forceinline__ int arg_target(u8 m, u32 largs) {
    if (largs) {
        int b = lblock(m);
        return b < 0 ? PF : b;
    }
    return m == 'A' ? PI : m == 'B' ? PR : m == 'C' ? PW : PF;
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

// A whole warp, any size: in registers up to 256 columns; past that, a short label (la <= 32)
// by rows (row_align), otherwise in the lanes' scratch rows (bench-align: the faster choices).
__device__ Al warp_route(const u8* a, u32 la, const u8* b, u32 lb, const Shared& S, DP* row) {
    return lb <= 64 ? warp_align<2>(a, la, b, lb, S)
         : lb <= 128 ? warp_align<4>(a, la, b, lb, S)
         : lb <= 256 ? warp_align<8>(a, la, b, lb, S)
         : la <= 32 ? row_align(a, la, b, lb, S)
         : coop_align(a, la, b, lb, S, row);
}

#define CW 4     // columns per thread
// queued alignments go to one of four queues: la <= 32 and lb <= 256 (warp_align, a warp each),
// then by width: up to 128, 512 and 2048 columns (block_align with 32, 128 and 512 threads). A
// short label against a longer strand goes by width too: row_align takes ~2.7 times as long as
// block_align there (bench-align 30 x 600), and the longest alignment sets the kernel's time.
#define NQ 4
__device__ __forceinline__ u32 qclass(u32 la, u32 lb) { return la <= 32 && lb <= 256 ? 0 : lb <= 32 * CW ? 1 : lb <= 128 * CW ? 2 : 3; }

// `align` computed by a block of BT threads: as warp_align (a row wavefront over column chunks,
// CW columns per thread in registers), the boundary cells passed through shared memory with a
// barrier per wavefront step. Lanes past ceil(lb / CW) idle.
// Group-wide barrier: a warp, or BT threads on named barrier `bar` (1-15; 0 is __syncthreads).
template <int BT>
__device__ __forceinline__ void gsync(u32 bar) {
    if (BT == 32) __syncwarp();
    else asm volatile("bar.sync %0, %1;" ::"r"(bar), "r"(BT) : "memory");
}

// Shared memory of the alignment kernel: per thread of the block, the boundary cells (double
// buffered); per warp, its best cell (the reduction); a group uses the slots of its own threads.
struct AlShared {
    float bh[2][512];
    u32 bs[2][512];
    float re[16];
    u32 ri[16], rj[16], rs[16];
    signed char rows[4][MAXB];  // groups of 128 or 512 threads: the rows' symbol indices
};

template <int BT>
__device__ Al block_align(const u8* a, u32 la, const u8* b, u32 lb, const Shared& S, AlShared& H, u32 gbase, u32 bar) {
    float (*bh)[512] = H.bh;
    u32 (*bs)[512] = H.bs;
    Al r = {0.0f, 0, 0, 0, 0};
    if (la == 0 || lb == 0) return r;
    NOALIGN_RETURN
    const float g = S.gap;
    u32 tid = threadIdx.x - gbase;
    // groups of 128 or 512: the rows' symbol indices staged in shared memory (off the critical
    // path of each wavefront step); groups of 32 read them from the strand
    signed char* rows = BT > 32 ? H.rows[gbase / 128] : nullptr;
    if (BT > 32) {
        for (u32 k = tid; k < la; k += BT) rows[k] = S.cix[a[k]];
        gsync<BT>(bar);
    }
    u32 nl = (lb + CW - 1) / CW;
    u32 j0 = tid * CW + 1;
    u32 nj = j0 <= lb ? (lb - j0 + 1 < CW ? lb - j0 + 1 : CW) : 0;  // this lane's columns
    bool mine = tid < nl;
    float rh[CW];
    u32 rst[CW];
    int bi[CW];
#pragma unroll
    for (int x = 0; x < CW; x++) {
        rh[x] = 0.0f;
        rst[x] = j0 + x;  // row 0: start (0, j)
        bi[x] = (u32)x < nj ? S.ix[b[j0 - 1 + x]] : 0;
    }
    float ph = 0.0f;
    u32 pst = j0 - 1;
    float emax = 0.0f;
    u32 endi = 0, endj = 0, best_st = 0;
    for (u32 tau = 1; tau + 1 <= la + nl; tau++) {
        u32 i = tau - tid;  // wraps (large) when tau < tid
        if (mine && i >= 1 && i <= la) {
            float lh;
            u32 lst;
            if (tid == 0) {  // column 0: start (i, 0)
                lh = 0.0f;
                lst = i << 16;
            } else {
                u32 q = (tau - 1) & 1;
                lh = bh[q][gbase + tid - 1];
                lst = bs[q][gbase + tid - 1];
            }
            const float* srow = S.sc + (BT > 32 ? rows[i - 1] : S.cix[a[i - 1]]) * SST;
            float dh = ph;
            u32 dst = pst;
            ph = lh;
            pst = lst;
#pragma unroll
            for (int x = 0; x < CW; x++) {
                // past lb (the last lane with columns): computed, never the best, never read
                u32 j = j0 + x;
                float uh = rh[x], hv;
                u32 ust = rst[x], nst;
                SW_CELL(dh, dst, uh, ust, lh, lst, srow[bi[x]], i, j, hv, nst);
                rh[x] = hv; rst[x] = nst;
                dh = uh; dst = ust;
                lh = hv; lst = nst;
                if (hv > emax && (u32)x < nj) { emax = hv; endi = i; endj = j; best_st = nst; }
            }
            u32 q = tau & 1;
            bh[q][gbase + tid] = lh;
            bs[q][gbase + tid] = lst;
        }
        gsync<BT>(bar);
    }
    // the group's best: a shuffle reduction per warp, then (BT > 32) over the warps; lanes without
    // columns hold (0, 0, 0, 0), which wins only when every score is 0, as in `align`
    warp_best(emax, endi, endj, best_st);
    if (BT > 32) {
        u32 wg = tid / 32, wb = gbase / 32;
        if ((tid & 31) == 0) { H.re[wb + wg] = emax; H.ri[wb + wg] = endi; H.rj[wb + wg] = endj; H.rs[wb + wg] = best_st; }
        gsync<BT>(bar);
        if (tid == 0)
            for (u32 k = 1; k < BT / 32; k++)
                if (al_better(H.re[wb + k], H.ri[wb + k], H.rj[wb + k], emax, endi, endj)) { emax = H.re[wb + k]; endi = H.ri[wb + k]; endj = H.rj[wb + k]; best_st = H.rs[wb + k]; }
        gsync<BT>(bar);
    }
    return al_result(emax, endi, endj, best_st);  // meaningful in the group's thread 0
}

// ---- the binding cache ----
//
// (initiator's sequence key, partner's sequence key) -> (p, s1, s2), as World::bind_cache (which is
// keyed by species ids; a free molecule's species matches its sequence). Results do not depend
// on it: an entry holds what the alignment gives. Entries are claimed with a CAS on `state`
// (0 empty, 1 being written, 2 ready) and published after their contents, so a reader sees a
// complete entry or none. The host empties the table when it is half full.

// ---- the known-species table ----
//
// Per world, a subset of the host's species map (World::species): key -> id, filled by the host
// after each drain (new species) and cleared at every SPECIESFORGET, so an entry always agrees
// with the host's map. The device only reads it: a release of a known sequence takes its id at
// once (as World::release does), a known product needs no sequence in the stream. A miss takes
// the stream path, so the table changes nothing but speed.

struct SpC {
    u64 klo, khi;
    u32 id, used;
};

#define SPC_PROBES 8

__device__ bool spc_get(const DevWorld& P, u32 w, u64 lo, u64 hi, u32& id) {
    if (P.spmask == 0) return false;
    const SpC* t = P.spc + (u64)w * (P.spmask + 1);
    for (u32 q = 0; q < SPC_PROBES; q++) {
        const SpC& e = t[((u32)lo + q) & P.spmask];
        if (!e.used) return false;
        if (e.klo == lo && e.khi == hi) {
            id = e.id;
            return true;
        }
    }
    return false;
}

struct BC {
    u64 a0, a1, b0, b1;
    u32 p, s12, state, pad;
};

#define BC_PROBES 8

__device__ __forceinline__ u32 bc_slot(u64 a0, u64 b0, u64 b1) { return (u32)mix64(a0 ^ rotl(b0, 17) ^ (b1 * 0x9e3779b97f4a7c15ull)); }

// acquire / release on an entry's state: a reader that sees 2 sees the entry's contents
__device__ __forceinline__ u32 ld_acquire(const u32* p) {
    u32 v;
    asm volatile("ld.acquire.gpu.u32 %0, [%1];" : "=r"(v) : "l"(p) : "memory");
    return v;
}
__device__ __forceinline__ void st_release(u32* p, u32 v) { asm volatile("st.release.gpu.u32 [%0], %1;" ::"l"(p), "r"(v) : "memory"); }

__device__ bool bc_get(const DevWorld& P, u64 a0, u64 a1, u64 b0, u64 b1, float& p, u32& s1, u32& s2) {
    if (P.bmask == 0) return false;
    u32 h = bc_slot(a0, b0, b1);
    for (int q = 0; q < BC_PROBES; q++) {
        BC* e = P.bcache + ((h + q) & P.bmask);
        u32 st = ld_acquire(&e->state);
        if (st == 0) return false;
        if (st != 2) continue;
        if (e->a0 == a0 && e->a1 == a1 && e->b0 == b0 && e->b1 == b1) {
            p = __uint_as_float(e->p);
            s1 = e->s12 >> 16;
            s2 = e->s12 & 0xffff;
            return true;
        }
    }
    return false;
}

// Insert unless the pair is already there; an entry being written (perhaps this pair, by
// another thread) stops the insert rather than risk a duplicate.
__device__ void bc_put(const DevWorld& P, u64 a0, u64 a1, u64 b0, u64 b1, float p, u32 s1, u32 s2) {
    if (P.bmask == 0) return;
    u32 h = bc_slot(a0, b0, b1);
    for (int q = 0; q < BC_PROBES; q++) {
        BC* e = P.bcache + ((h + q) & P.bmask);
        u32 st = ld_acquire(&e->state);
        if (st == 2) {
            if (e->a0 == a0 && e->a1 == a1 && e->b0 == b0 && e->b1 == b1) return;
            continue;
        }
        if (st == 1 || atomicCAS(&e->state, 0u, 1u) != 0u) return;
        e->a0 = a0; e->a1 = a1; e->b0 = b0; e->b1 = b1;
        e->p = __float_as_uint(p);
        e->s12 = s1 << 16 | s2;
        st_release(&e->state, 2u);
        atomicAdd(P.bcount, 1u);
        return;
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

// V_DEBUG records (vesicles.cu): 16 u32 each, kind, vesicle, sequence number, then values
#define R_PROD 9

__device__ void dbg_rec(const DevWorld& P, u32 w, u32 kind, u32 v, u32 seq, const u32* x, u32 nx) {
    u32 i = atomicAdd(P.ndbg + w, 1u);
    if (i >= P.dbgcap) {
        atomicOr(P.err + w, ERR_DBG);
        return;
    }
    u32* r = P.dbg + ((u64)w * P.dbgcap + i) * 16;
    r[0] = kind;
    r[1] = v;
    r[2] = seq;
    for (u32 k = 0; k < 13; k++) r[3 + k] = k < nx ? x[k] : 0xffffffffu;
}

// E: the stage 2 code (CELL_ENERGY, LYSIS, OFFSPRINGLOG) is compiled in; without it the classic
// chemistry runs stage 1's code (act_kernel / act_kernel_e: the host picks one). V: VESICLES
// (vact_kernel): partners and products within the action's vesicle instead of the 8 neighbours.
template <bool E, bool V = false>
struct Act {
    const DevWorld& P;
    const Shared& S;
    __device__ __forceinline__ bool en() const { return E && P.energy; }
    __device__ __forceinline__ bool ol() const { return E && P.offlog; }
    __device__ __forceinline__ u32 ly() const { return E ? P.lysis : 0; }
    // POINTERS (PC_* bits) of this world; 0: the default
    __device__ __forceinline__ u32 pc() const { return P.ptrc ? P.ptrc[w] : 0u; }
    u32 w, base, t;  // world, its first cell, thread
    u32 now;
    u32 vb, vi, vk;  // VESICLES: the vesicle's first cell (global), its index, the action's number
    Rng rng;
    Ev ev;
    u32 cnt[NCTR];
    u64* stats;
    // a product cut by `%` this instruction (its bytes are zeroed when it is placed)
    bool prod;
    u32 prod_site, prod_at, prod_len;
    // symbols cut from the partner this instruction (Ctx::cut_partner)
    u32 cutp;
    // EXECLOG: the code of the product cut this instruction (reaction::exec_code)
    u32 xcode;
    // CELL_ENERGY: the action's f64 flows; set: any of them (World pushes Ev::Energy)
    ED ed;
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
    // COMPAT_PARTNER: World::scan_order (dx outer, dy inner, each -1, 0, 1)
    __device__ void scan_order(u32 c, u32* out) {
        u32 gx = P.gx, gy = P.gy, x = c % gx, y = c / gx;
        u32 k = 0;
        u32 dxs[3] = {gx - 1, 0, 1}, dys[3] = {gy - 1, 0, 1};
        for (int a = 0; a < 3; a++) {
            u32 nx = x + dxs[a];
            if (nx >= gx) nx -= gx;
            for (int b = 0; b < 3; b++) {
                if (a == 1 && b == 1) continue;
                u32 ny = y + dys[b];
                if (ny >= gy) ny -= gy;
                out[k++] = base + ny * gx + nx;
            }
        }
    }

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
                return Al{0.0f, 0, 0, 0, 0};
            }
            if (a != ra || b != rb || la != rla || lb != rlb) P.err[w] |= ERR_REPLAY;
            stat(7, (u64)la * lb);
            if ((u64)la * lb > stats_max()) set_stats_max((u64)la * lb);
            return res;
        }
        u64 cells = 0;
        long long c0 = clock64();
        Al r = align(a, la, b, lb, S, P.scr + (u64)t * P.srow, stats ? &cells : nullptr);
        if (stats) {
            stats[9] += clock64() - c0;
            stat(7, cells);
            if (cells > stats[11]) stats[11] = cells;
        }
        return r;
    }

    // ---- CELL_ENERGY / LYSIS: as phased.rs (a molecule's cell is g itself) ----

    __device__ double add_cell_energy(u32 g, double amount) {
        double e = P.ce[g];
        double kept = fmin(amount, fmax(P.e_max - e, 0.0));
        P.ce[g] = e + kept;
        return amount - kept;
    }

    __device__ double add_mol_energy(u32 g, double amount) {
        double m = P.tank[g];
        double to_mol = fmin(amount, fmax(P.e_mol_max - m, 0.0));
        P.tank[g] = m + to_mol;
        double spill = amount - to_mol;
        return spill > 0.0 ? add_cell_energy(g, spill) : 0.0;
    }

    __device__ void set_sp(u32 sp) {
        ed.has_sp = 1;
        ed.sp = sp;
    }

    // energy_pre: EP_SKIP, EP_STALL, EP_STEP or EP_COPY (then `before`: both lengths)
    __device__ int energy_pre(u32 act, u32 pas, const Ptr& p, u32& before) {
        u32 G[2] = {pas, act};
        u32 maxl = P.maxl;
        bool copy = at(buf(G[p.sd(PI)]), p.get(PI)) == '=' && p.get(PW) < maxl && p.get(PR) < maxl && at(buf(G[p.sd(PR)]), p.get(PR)) != 0;
        before = C(act).len + C(pas).len;
        if (!copy && P.e_step == 0.0) return EP_SKIP;
        double need = P.e_step + (copy ? 2.0 : 0.0);
        if (P.tank[act] + P.ce[act] < need) {
            count(C_STALL);
            return EP_STALL;
        }
        return copy ? EP_COPY : EP_STEP;
    }

    __device__ void pay(u32 g, u32 sp, double amount) {
        double m = P.tank[g];
        double from_mol = fmin(m, amount);
        double from_cell = amount - from_mol;
        P.tank[g] = m - from_mol;
        P.ce[g] = P.ce[g] - from_cell;
        ed.f[F_SMOL] += from_mol;
        ed.f[F_SCELL] += from_cell;
        set_sp(sp);
    }

    __device__ void energy_post(u32 act, u32 pas, u32 sp, int pre, u32 before) {
        if (P.e_step > 0.0) {
            pay(act, sp, P.e_step);
            ed.f[F_STEP] += P.e_step;
        }
        if (pre == EP_COPY) {
            u32 after = C(act).len + C(pas).len + (prod ? prod_len : 0);
            double grew = (double)after - (double)before;
            double charge = fmax(grew, 1.0);
            pay(act, sp, charge);
            ed.f[F_COPY] += charge - grew;
            count(C_CPAID);
        }
    }

    // the active (side 1) cut `cut` symbols from its partner: dissolve them (LYSIS 1, or LYSIS 2
    // when the partner was all original material), feeding the active's tank
    __device__ void lyse(u32 act, u32 pas, u32 sp, u32 cut) {
        if (ly() == 2) {
            u32 orig = C(act).orig >> 16;
            if (C(pas).len + cut != orig) {
                count(C_LREL);
                return;
            }
        }
        // the piece is the product cut this instruction: dissolved, not placed
        double raw = (double)cut;
        if (C(pas).len == 0) {
            raw += P.tank[pas];
            P.tank[pas] = 0.0;
        }
        double gain = raw * P.e_lysis;
        double over = add_mol_energy(act, gain);
        ed.f[F_LYSIS] += raw - gain;
        ed.f[F_CAP] += over;
        count(C_LYSIS);
        cnt[C_LSYMS] += cut;
        ed.lysed += cut;
        set_sp(sp);
        prod = false;
        u8* src = buf(prod_site) + prod_at;
        for (u32 i = 0; i < prod_len; i++) src[i] = 0;  // the cut, deferred (see cleave)
    }

    // a product with no room: its material goes back to the cell of `near`
    __device__ void dissolve_lost(u32 near, u32 len) {
        if (!en()) return;
        double ret = (double)len * P.e_return;
        ed.f[F_LOST] += (double)len - ret;
        double over = add_cell_energy(near, ret);
        ed.f[F_CAP] += over;
    }

    __device__ void remove(u32 g) {
        P.st[g] = EMPTY;
        Cell& c = C(g);
        if (en()) {
            double len = (double)c.len;
            double ret = len * P.e_return + P.tank[g];
            P.tank[g] = 0.0;
            ed.f[F_DECAY] += len * (1.0 - P.e_return);
            double over = add_cell_energy(g, ret);
            ed.f[F_CAP] += over;
        }
        if (ol()) {
            // World::record_death (World::step is now - 1 while the step runs)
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
        push_ev(EV_REMOVED, c.slot, 0, 0);
    }

    __device__ void release(u32 g) {
        P.st[g] = FREE;
        Cell& c = C(g);
        if (!c.dirty) return;
        u64 lo, hi;
        seq_key(buf(g), c.len, lo, hi);
        P.skey[2 * g] = lo;
        P.skey[2 * g + 1] = hi;
        u32 id;
        if (spc_get(P, w, lo, hi, id)) c.sp = id;
        else push_ev(EV_SPECIES, g, lo, hi, save_seq(buf(g), c.len), c.len);
    }

    // strand of cell g == the n bytes at p
    __device__ bool same_seq(u32 g, const u8* p, u32 n) {
        if (C(g).len != n) return false;
        const u8* b = buf(g);
        for (u32 i = 0; i < n; i++)
            if (b[i] != p[i]) return false;
        return true;
    }

    // place_product: the piece cut from prod_site at prod_at, prod_len bytes, beside `near` (the
    // active); `other`: its partner
    __device__ void place_product(u32 near, u32 other) {
        u32 nb[8], empty[8], n = 0, vat = NO_CELL, vocc = 0;
        if (V) {
            // VESICLES: into the vesicle's lowest empty sub-slot, if it is not full
            for (u32 k = 0; k < P.vcap; k++) {
                if (P.st[vb + k] != EMPTY) vocc++;
                else if (vat == NO_CELL) vat = vb + k;
            }
            n = vat != NO_CELL;
            if (!n) atomicAdd(P.ctr + (u64)w * NCTR + C_VLOST, 1ull);
            if (P.vdebug) {
                u32 x[3] = {n ? vat - base : NO_CELL, vocc, near - base};
                dbg_rec(P, w, R_PROD, vi, vk, x, 3);
            }
        } else {
            neighbours(near - base, nb);
            for (int k = 0; k < 8; k++)
                if (P.st[nb[k]] == EMPTY) empty[n++] = nb[k];
        }
        u8* src = buf(prod_site) + prod_at;
        u64 lo, hi;
        seq_key(src, prod_len, lo, hi);
        // a known species, or the whole piece (species.tsv has it even when the strand is truncated)
        u32 id;
        bool known = spc_get(P, w, lo, hi, id);
        u32 kind = known ? EV_PRODUCT_ID : EV_PRODUCT;
        u32 off = known ? id : save_seq(src, prod_len), plen = known ? 0 : prod_len;
        if (P.execlog) plen |= xcode << 16;  // EXECLOG: to Rec.pad (merge_kernel)
        if (n == 0) {
            push_ev(kind, NO_CELL, lo, hi, off, plen);
            dissolve_lost(near, prod_len);
        } else {
            if (ol()) {
                // the partner (alive until the action finishes) is checked first
                C(near).made++;
                if (other != near && same_seq(other, src, prod_len)) C(other).mcop++;
                else if (same_seq(near, src, prod_len)) C(near).mcop++;
            }
            u32 at = V ? vat : empty[rng.below(n)];
            // Strand::new truncates to maxl (the key is of the whole piece)
            u32 L = prod_len < P.maxl ? prod_len : P.maxl;
            u8* dst = buf(at);
            Cell& d = C(at);
            for (u32 i = 0; i < L; i++) dst[i] = src[i];
            for (u32 i = L; i < d.hi; i++) dst[i] = 0;
            d.len = (u16)L;
            d.hi = (u16)L;
            d.dirty = 1;
            if (V) d.orig = 0;  // B2b: a new molecule has no weight override
            if (L == prod_len) {
                P.skey[2 * at] = lo;
                P.skey[2 * at + 1] = hi;
            } else {
                seq_key(dst, L, P.skey[2 * at], P.skey[2 * at + 1]);
            }
            P.st[at] = FREE;
            P.turn[at] = now;  // products don't act in the step they're made
            if (en()) P.tank[at] = 0.0;
            if (ol()) {
                d.made = 0;
                d.mcop = 0;
                P.born[at] = now - 1;
            }
            push_ev(kind, at, lo, hi, off, plen);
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

    // EXECLOG (reaction::exec_bits): the side bits of the instruction at I if it is a `=` that
    // reads a symbol, else 0; bit 2k: pointer k (I, R, W) on side 0, bit 2k + 1: on side 1
    __device__ u32 exec_bits(const Ptr& p, u32 own, u32 par) {
        u32 G[2] = {par, own};
        u32 sI = p.sd(PI), sR = p.sd(PR), sW = p.sd(PW);
        if (at(buf(G[sI]), p.get(PI)) != '=' || at(buf(G[sR]), p.get(PR)) == 0) return 0;
        return (1u << sI) | (1u << (2 + sR)) | (1u << (4 + sW));
    }

    // exec_step for the active `own` bound to `par`
    __device__ int exec_step(Ptr& p, u32 own, u32 par) {
        u32 G[2] = {par, own};  // side 1 = own
        u32 sI = p.sd(PI), ip = p.get(PI);
        u8 c = at(buf(G[sI]), ip);
        switch (c) {
        case '$': {
            u32 len = label_len(buf(G[sI]), ip);
            // POINTERS rule 4: a fixed F is not moved to the other side
            bool held = pc_held(pc(), PF, sI);
            if (len == 0) {
                if (!held) {
                    p.set_side(PF, sI);
                    p.set(PF, ip);
                }
            } else {
                u32 sF = p.sd(PF);
                Al a = al(buf(G[sI]) + ip + 1, len, buf(G[sF]), C(G[sF]).len);
                if (need) return ABORT;
                stat(12, 1);
                stat(13, (u64)len * C(G[sF]).len);
                float prob = P.llabel == 1 ? search_prob(a) : lang_search_prob(a, len, P.llabel);
                float rno = (float)rng.f64();
                if (rno < prob) {
                    p.set(PF, a.e2);
                } else if (!held) {
                    p.set_side(PF, sI);
                    p.set(PF, ip + len);
                }
            }
            p.bump(PI, 1);
            break;
        }
        case '>': {
            u8 m = at(buf(G[sI]), ip + 1);
            int tg;
            if (P.largs) {
                int b = lblock(m);
                tg = b == PR ? PR : b == PW ? PW : PI;
            } else {
                tg = m == 'B' ? PR : m == 'C' ? PW : PI;
            }
            u32 fs = p.sd(PF), fp = p.get(PF);
            // POINTERS rule 3: a fixed pointer moves to F only if F is on its side
            if (!pc_held(pc(), tg, fs)) {
                p.set_side(tg, fs);
                p.set(tg, fp);
            }
            p.bump(PI, 1);
            break;
        }
        case '^': {
            u8 m = at(buf(G[sI]), ip + 1);
            int tg = arg_target(m, P.largs);
            // POINTERS rule 2: `^` aimed at a fixed pointer does nothing
            p.side ^= (1u << tg) & ~pc();
            p.bump(PI, 1);
            break;
        }
        case '+': {
            // L_COPY 2: advance one pointer by one (not past MAXLEN); otherwise not an instruction
            if (P.lcopy == 2) {
                int tg = arg_target(at(buf(G[sI]), ip + 1), P.largs);
                if (p.get(tg) < P.maxl) p.bump(tg, 1);
            }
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
                float prob = P.llabel == 1 ? label_prob(a, len) : lang_label_prob(a, len, P.llabel);
                float rno = (float)rng.f64();
                newip = rno < prob ? next + len + 1 : next + len;
            }
            p.set(PI, newip);
            break;
        }
        case '=':
            return P.lcopy == 1 ? copy(p, G) : P.lcopy == 0 ? copy_coarse(p, G) : copy_fine(p, G);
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

    // an insertion's random symbol: uniform over the language's alphabet (classic: KEY, 33)
    __device__ __forceinline__ u8 rand_sym() {
        u32 n = P.nsym;
        u32 k = (u32)((float)rng.f64() * (float)n);
        return S.key[k < n - 1 ? k : n - 1];
    }

    // one symbol of classic copying (ch != 0 under R): mutation draws, writes, R and W.
    // del_skip: classic `=` only (reaction.rs copy): COMPAT_DELETION's skip of the next
    // instruction after a deletion; coarse copy (copy_coarse) has none, as on the CPU
    __device__ __forceinline__ void copy_symbol(Ptr& p, u32* G, u8 ch, bool del_skip) {
        float m = P.mutate;
        float rno = (float)rng.f64();
        if (rno < m) {
            float r2 = (float)rng.f64();
            if (r2 < 0.5f) {
                write(p, G, ch);
                p.bump(PW, 1);
                write(p, G, rand_sym());
                p.bump(PW, 1);
            } else if (del_skip && P.oldr && (P.oldr[w] & OLD_DELETION)) {
                p.bump(PI, 1);
            }
            p.bump(PR, 1);
        } else {
            u8 out = ch;
            if (rno < m + m) {
                float r3 = (float)rng.f64();
                out = ceilf(2.0f * r3) <= 1.0f ? S.nb[ch][0] : S.nb[ch][1];
            }
            write(p, G, out);
            p.bump(PW, 1);
            p.bump(PR, 1);
        }
    }

    __device__ int copy(Ptr& p, u32* G) {
        u32 maxl = P.maxl;
        if (p.get(PW) >= maxl || p.get(PR) >= maxl) {
            p.bump(PI, 1);
            return ENDED;
        }
        u8 ch = at(buf(G[p.sd(PR)]), p.get(PR));
        if (ch != 0) copy_symbol(p, G, ch, true);
        p.bump(PI, 1);
        return CONTINUE;
    }

    // L_COPY 0 (reaction.rs copy_coarse): copy symbol by symbol up to the template's length when
    // the instruction started (I advances, the reaction goes on), or until W or R reaches MAXLEN
    // (the reaction ends)
    __device__ int copy_coarse(Ptr& p, u32* G) {
        u32 maxl = P.maxl;
        u32 end = C(G[p.sd(PR)]).len;
        for (;;) {
            if (p.get(PW) >= maxl || p.get(PR) >= maxl) {
                p.bump(PI, 1);
                return ENDED;
            }
            u8 ch = p.get(PR) >= end ? 0 : at(buf(G[p.sd(PR)]), p.get(PR));
            if (ch == 0) {
                p.bump(PI, 1);
                return CONTINUE;
            }
            copy_symbol(p, G, ch, false);
        }
    }

    // L_COPY 2 (reaction.rs copy_fine): write R's symbol at W, advance neither
    __device__ int copy_fine(Ptr& p, u32* G) {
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
                    write(p, G, rand_sym());
                } else {
                    if (p.get(PR) < maxl) p.bump(PR, 1);
                    u8 c2 = at(buf(G[p.sd(PR)]), p.get(PR));
                    if (c2 != 0) write(p, G, c2);
                }
            } else {
                u8 out = ch;
                if (rno < m + m) {
                    float r3 = (float)rng.f64();
                    out = ceilf(2.0f * r3) <= 1.0f ? S.nb[ch][0] : S.nb[ch][1];
                }
                write(p, G, out);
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
            if (fs == 0) cutp = prod_len;
            site.len = (u16)fpos;
            site.dirty = 1;
            u32 plen = C(G[0]).len, alen = C(G[1]).len;
            if (plen > 0) {
                for (int k = 0; k < 4; k++)
                    if (p.pos[2 * k] > plen) p.pos[2 * k] = plen;
            } else {
                for (int k = 0; k < 4; k++) p.pos[2 * k] = 0;
                u32 m = pc() & 0xfu;  // POINTERS: fixed sides are kept (the reaction ends here)
                p.side = (p.side & m) | (0xfu & ~m);
            }
            if (alen > 0) {
                for (int k = 0; k < 4; k++)
                    if (p.pos[2 * k + 1] > alen) p.pos[2 * k + 1] = alen;
            } else {
                for (int k = 0; k < 4; k++) p.pos[2 * k + 1] = 0;
                if (plen > 0) p.side &= pc() & 0xfu;
            }
            if (alen == 0) return ACTIVE_DESTROYED;
            if (plen == 0) return PASSIVE_DESTROYED;
        }
        p.bump(PI, 1);
        return CONTINUE;
    }

    __device__ void act_free(u32 g) {
        u32 old = P.oldr ? P.oldr[w] : 0u;
        if (rng.f64() < P.decay) {
            remove(g);
            return;
        }
        // RATE 1: always a turn, no draw
        u32 n = 0, b, rank = 0;
        if (V) {
            // VESICLES: the other free molecules of the vesicle that have not had their turn,
            // in sub-slot order
            u8 cand[64];
            for (u32 k = 0; k < P.vcap; k++) {
                u32 j = vb + k;
                if (j != g && P.st[j] == FREE && P.turn[j] < now) cand[n++] = (u8)k;
            }
            if (n == 0) return;
            rank = rng.below(n);
            b = vb + cand[rank];
        } else {
            u32 nb[8], cand[8];
            if (old & OLD_PARTNER) scan_order(g - base, nb);
            else neighbours(g - base, nb);
            for (int k = 0; k < 8; k++) {
                u32 j = nb[k];
                if (P.st[j] == FREE && P.turn[j] < now) cand[n++] = j;
            }
            if (n == 0) return;
            if (old & OLD_PARTNER) {
                rng.f64();  // the old code drew a number it then ignored
                b = cand[0];
            } else {
                b = cand[rng.below(n)];
            }
        }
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
        // ENCOUNTER_TURN: here, after any stop for a large alignment (replay chooses again)
        if (old & OLD_TURN) P.turn[b] = now;
        // V_DEBUG: the choice (once: an action that stops for a large alignment returned above)
        if (V && P.vdebug) atomicAdd(P.phist + ((u64)w * 64 + n) * 64 + rank, 1ull);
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
            ca.pos[2 * k] = (u16)pi;
            ca.pos[2 * k + 1] = (u16)ai;
        }
        ca.side = 0xf;
        if (u32 q = pc()) {
            // POINTERS rule 1: fixed pointers start on their side; POINTERS_WEND / _FEND: a fixed
            // W / F at the end of its strand
            u32 m = q & 0xfu;
            ca.side = (u8)((0xfu & ~m) | ((q >> 4) & m));
            if ((q & PC_WEND) && (m & (1u << PW))) {
                u32 s = (q >> (4 + PW)) & 1u;
                ca.pos[2 * PW + s] = (u16)(s ? ca.len : cp.len);
            }
            if ((q & PC_FEND) && (m & (1u << PF))) {
                u32 s = (q >> (4 + PF)) & 1u;
                ca.pos[2 * PF + s] = (u16)(s ? ca.len : cp.len);
            }
        }
        ca.sp_act = ca.sp;
        ca.sp_pas = cp.sp;
        ca.p0 = __float_as_uint(p);
        ca.copied = 0;
        ca.xm = 0;
        ca.orig = en() ? (u32)ca.len | (u32)cp.len << 16 : 0;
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
        cutp = 0;
        int pre = EP_SKIP;
        u32 before = 0;
        if (en()) {
            pre = energy_pre(act, pas, p, before);
            if (pre == EP_STALL) {
                stat(3, 1);
                count(C_INSTR);
                return;
            }
        }
        u32 xb = 0, xf = 0;
        if (P.execlog) {
            xb = exec_bits(p, act, pas);
            xf = p.sd(PF);
        }
        int out = exec_step(p, act, pas);
        if (out == ABORT) return;  // nothing has changed but turn markers (set again on replay)
        if (P.execlog) {
            ca.xm |= (u8)xb;
            if (prod) {
                xcode = 0x80u | xf << 6 | ca.xm;
                ca.xm = 0;
            }
        }
        for (int k = 0; k < 8; k++) {
            if (p.pos[k] > 0xffffu) atomicOr(P.err + w, ERR_POS);
            ca.pos[k] = (u16)p.pos[k];
        }
        ca.side = (u8)p.side;
        stat(3, 1);
        count(C_INSTR);
        if (pre != EP_SKIP) energy_post(act, pas, ca.sp_act, pre, before);
        if (ly() && cutp > 0) lyse(act, pas, ca.sp_act, cutp);
        if (en()) {
            u32 o0 = ca.orig & 0xffff, o1 = ca.orig >> 16, la = ca.len, lp = C(pas).len;
            ca.orig = (o0 < la ? o0 : la) | (o1 < lp ? o1 : lp) << 16;
        }
        if (prod) {
            stat(4, 1);
            count(C_PROD);
            place_product(act, pas);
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
    for (u32 i = threadIdx.x; i < 35 * SST; i += blockDim.x) S.sc[i] = P.score[i];
    for (u32 i = threadIdx.x; i < 256; i += blockDim.x) {
        S.ix[i] = P.index[i];
        S.cix[i] = P.index[complement((u8)i)];
        S.nb[i][0] = P.lnbr[2 * i];
        S.nb[i][1] = P.lnbr[2 * i + 1];
    }
    for (u32 i = threadIdx.x; i < SST; i += blockDim.x) S.key[i] = i < P.nsym ? P.lkey[i] : 0;
    if (threadIdx.x == 0) S.gap = P.score[34 * SST];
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

// the counters an Act<E> uses (the energy ones only with E)
#define NC(E) ((E) ? NCTR : C_INSTR + 1)

template <bool E, bool V>
__device__ void run_action(Act<E, V>& A, u32 g, u8 s, u64 key, u32 c, int mode) {
    A.mode = mode;
    A.need = false;
    A.ev.n = 0;
    A.ev.spa = A.ev.spp = 0;
    for (int i = 0; i < NC(E); i++) A.cnt[i] = 0;
    if (E) {
        for (int i = 0; i < 8; i++) A.ed.f[i] = 0.0;
        A.ed.sp = A.ed.lysed = A.ed.has_sp = A.ed.pad = 0;
    }
    // VESICLES: `key` is already the action's own seed (vsub)
    A.rng.seed(V ? key : mix64(key ^ mix64((u64)c)));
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

template <bool E, bool V>
__device__ void finish_action(const DevWorld& P, Act<E, V>& A, u64* local, u64* gstats, long long c0, u32 phase, u32 w, u32 k, u32 t, BlockCtr* bc = nullptr, u32* acc = nullptr) {
    for (int i = 0; i < NC(E); i++) {
        if (!A.cnt[i]) continue;
        if (acc) acc[i] += A.cnt[i];
        else if (bc && w - bc->w0 < CB) atomicAdd(&bc->c[w - bc->w0][i], A.cnt[i]);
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
    // energy flows: as `ed != EDelta::default()` without the integer fields (counters)
    bool hased = false;
    if (E) {
        hased = A.ed.has_sp != 0;
        for (int i = 0; i < 8; i++) hased |= A.ed.f[i] != 0.0;
    }
    A.ev.hased = hased;
    if (hased) P.ed[(u64)phase * P.nthreads + t] = A.ed;
    if (A.ev.n || hased) {
        P.ev[(u64)phase * P.nthreads + t] = A.ev;
        u32 mw = (P.maxcol + 31) / 32;
        atomicOr(P.evmask + ((u64)phase * P.nworlds + w) * mw + (k >> 5), 1u << (k & 31));
    }
}

template <bool E>
__device__ void act_body(const DevWorld& P, u32 sidx, u32 done, u32 phase) {
    __shared__ Shared S;
    __shared__ BlockCtr bc;
    if (halted(P, sidx)) return;
    if (threadIdx.x < CB * NCTR) bc.c[threadIdx.x / NCTR][threadIdx.x % NCTR] = 0;
    if (threadIdx.x == 0) bc.w0 = blockIdx.x * blockDim.x / P.maxcol;
    // every lane stays to the end: in warp mode the warp computes large alignments together
    u32 t = blockIdx.x * blockDim.x + threadIdx.x;
    u32 w, k, c, base, g, now;
    u8 s;
    bool active = anchor(P, t, sidx, done, phase, w, k, c, base, g, now, s);
    if (!__syncthreads_or(active)) return;  // nothing acts in this block (a small colour)
    load_shared(P, S);
    Act<E> A(P, S);
    A.w = w;
    A.base = base;
    A.t = t;
    A.now = now;
    A.need = false;
    // --stats only: the action's counters
    u64 local[NSTATS];
    u64* gstats = P.stats && active ? P.stats + (u64)w * NSTATS : nullptr;
    if (gstats)
        for (int i = 0; i < NSTATS; i++) local[i] = 0;
    A.stats = gstats ? local : nullptr;
    u64 key = active ? P.keys[(u64)sidx * P.nworlds + w] : 0;
    long long c0 = clock64();
    if (active) run_action(A, g, s, key, c, PROBE);
    if (P.queue) {
        if (A.need) {
            // queued: align_kernel and replay_kernel finish it
            u32 cls = qclass(A.rla, A.rlb);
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
                Al r = warp_route(a, la, b, lb, S, P.scr + (u64)t * P.srow);
                if ((threadIdx.x & 31) == (u32)src) A.res = r;
            }
            if (A.need) {
                if (gstats)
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
// wide alignment (queue 3), four medium ones (queue 2, a group of 128 threads each), or sixteen
// narrow (queue 1) or short-label (queue 0) ones, a warp each.
static_assert(MAXB <= 512 * CW, "block_align covers MAXB columns");
template <int BT>
__device__ void align_one(const DevWorld& P, const Shared& S, AlShared& H, u32 cls, u32 r, u32 n, u32 gbase, u32 bar) {
    if (r >= n) return;  // the whole group leaves together
    Req q = P.req[(u64)cls * P.nthreads + r];
    // queue 0 (la <= 32, lb <= 256): a warp, warp_align by width
    Al a = BT == 32 && cls == 0 ? warp_route(q.a, q.la, q.b, q.lb, S, nullptr) : block_align<BT>(q.a, q.la, q.b, q.lb, S, H, gbase, bar);
    if (threadIdx.x == gbase) P.res[(u64)cls * P.nthreads + r] = a;
}

extern "C" __global__ void __launch_bounds__(512, 2) align_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase) {
    __shared__ Shared S;
    __shared__ AlShared H;
    if (halted(P, sidx)) return;
    const u32* nq = P.nreq + phase * NQ;
    u32 n0 = nq[0], n1 = nq[1], n2 = nq[2], n3 = nq[3];
    if (n0 + n1 + n2 + n3 == 0) return;
    load_shared(P, S);
    u32 m2 = (n2 + 3) / 4, m1 = (n1 + 15) / 16, m0 = (n0 + 15) / 16;
    for (u32 it = blockIdx.x; it < n3 + m2 + m1 + m0; it += gridDim.x) {
        if (it < n3) {
            align_one<512>(P, S, H, 3, it, n3, 0, 0);
        } else if (it < n3 + m2) {
            u32 grp = threadIdx.x / 128;
            align_one<128>(P, S, H, 2, (it - n3) * 4 + grp, n2, grp * 128, 1 + grp);
        } else if (it < n3 + m2 + m1) {
            u32 grp = threadIdx.x / 32;
            align_one<32>(P, S, H, 1, (it - n3 - m2) * 16 + grp, n1, grp * 32, 0);
        } else {
            u32 grp = threadIdx.x / 32;
            align_one<32>(P, S, H, 0, (it - n3 - m2 - m1) * 16 + grp, n0, grp * 32, 0);
        }
        __syncthreads();
    }
}

// Queue mode: the queued actions again, with their alignments.
template <bool E>
__device__ void replay_body(const DevWorld& P, u32 sidx, u32 done, u32 phase) {
    __shared__ Shared S;
    if (halted(P, sidx)) return;
    const u32* nq = P.nreq + phase * NQ;
    u32 n = nq[0] + nq[1] + nq[2] + nq[3];
    if (n == 0) return;
    load_shared(P, S);
    for (u32 rr = blockIdx.x * blockDim.x + threadIdx.x; rr < n; rr += gridDim.x * blockDim.x) {
        u32 cls = 0, off = rr;
        while (off >= nq[cls]) off -= nq[cls++];
        u64 r = (u64)cls * P.nthreads + off;
        Req q = P.req[r];
        u32 t = q.t, w, k, c, base, g, now;
        u8 s;
        anchor(P, t, sidx, done, phase, w, k, c, base, g, now, s);
        Act<E> A(P, S);
        A.w = w;
        A.base = base;
        A.t = t;
        A.now = now;
        u64 local[NSTATS];
        u64* gstats = P.stats ? P.stats + (u64)w * NSTATS : nullptr;
        if (gstats)
            for (int i = 0; i < NSTATS; i++) local[i] = 0;
        A.stats = gstats ? local : nullptr;
        A.ra = q.a; A.rb = q.b; A.rla = q.la; A.rlb = q.lb;
        A.res = P.res[r];
        long long c0 = clock64();
        run_action(A, g, s, P.keys[(u64)sidx * P.nworlds + w], c, REPLAY);
        finish_action(P, A, local, gstats, c0, phase, w, k, t);
    }
}

// the kernels the host launches: _e with the stage 2 code
extern "C" __global__ void act_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase) { act_body<false>(P, sidx, done, phase); }
extern "C" __global__ void act_kernel_e(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase) { act_body<true>(P, sidx, done, phase); }
extern "C" __global__ void replay_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase) { replay_body<false>(P, sidx, done, phase); }
extern "C" __global__ void replay_kernel_e(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase) { replay_body<true>(P, sidx, done, phase); }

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

__device__ __forceinline__ u64 ev_index(const DevWorld& P, u32 w, u32 code) {
    u32 p = code / P.maxcol, k = code % P.maxcol;
    return (u64)p * P.nthreads + (u64)w * P.maxcol + k;
}
__device__ __forceinline__ const Ev& ev_at(const DevWorld& P, u32 w, u32 code) { return P.ev[ev_index(P, w, code)]; }

// an action's energy record: a header word (bits 0-7: which f64 fields follow, nonzero ones only;
// bit 8: a species entry; 16-31: symbols lysed; 32-63: the species handle), then the fields
__device__ __forceinline__ u32 ed_mask(const ED& d) {
    u32 m = 0;
    for (int k = 0; k < 8; k++)
        if (d.f[k] != 0.0) m |= 1u << k;
    return m;
}

// the per-anchor counts the merge scans, packed in a u64: lookups (bits 0-20), events (21-41),
// energy record words (42-63)
#define SC_EV 21
#define SC_EW 42
#define SC_M21 0x1fffffull

// Inclusive scan of v over the MB threads of the block: per warp by shuffles, then the warps'
// totals (one warp over ws, MB / 32 entries); `total` is the block's sum. Two barriers; callers
// alternate between two ws buffers, so a scan never overwrites totals still being read.
__device__ __forceinline__ u64 block_scan(u64 v, u64* ws, u64& total) {
    const u32 FULL = 0xffffffffu;
    u32 lane = threadIdx.x & 31, wp = threadIdx.x >> 5;
    for (u32 d = 1; d < 32; d <<= 1) {
        u64 y = __shfl_up_sync(FULL, v, d);
        if (lane >= d) v += y;
    }
    if (lane == 31) ws[wp] = v;
    __syncthreads();
    if (wp == 0) {
        u64 s = ws[lane];
        for (u32 d = 1; d < 32; d <<= 1) {
            u64 y = __shfl_up_sync(FULL, s, d);
            if (lane >= d) s += y;
        }
        ws[lane] = s;
    }
    __syncthreads();
    total = ws[MB / 32 - 1];
    return wp > 0 ? v + ws[wp - 1] : v;
}

// step 4's free-list operations stay in shared memory when there are at most this many
#define OPS_SH 2048

extern "C" __global__ void merge_kernel(const __grid_constant__ DevWorld P, u32 sidx, u32 done, u32 phase_unused) {
    static_assert(MB == 32 * 32, "block_scan: one warp scans the warps' totals");
    __shared__ u64 ws[2][MB / 32];
    __shared__ u32 sops[OPS_SH];
    __shared__ u32 stk[STK];
    __shared__ u32 n_anchor, n_pop;
    if (halted(P, sidx)) return;
    u32 w = blockIdx.x, tid = threadIdx.x;
    u32 nc = P.ncells;
    if (tid == 0) n_pop = 0;
    u32 nscan = 0;  // scans so far (which ws buffer)
    u32* sorted = P.evsorted + (u64)w * nc;
    // 1. the anchors with events in merge order (phase, then anchor index): the set bits of the
    // world's mask words, phase-major, placed by a scan of their counts; each word is cleared
    u32 mw = (P.maxcol + 31) / 32, nwd = P.ncol * mw;
    u32 A = 0;
    for (u32 c0 = 0; c0 < nwd; c0 += MB) {
        u32 q = c0 + tid, m = 0, p = 0, wd = 0;
        if (q < nwd) {
            p = q / mw;
            wd = q % mw;
            u32* mp = P.evmask + ((u64)p * P.nworlds + w) * mw + wd;
            m = *mp;
            if (m) *mp = 0;
        }
        u64 v = __popc(m), tot;
        u32 pos = A + (u32)(block_scan(v, ws[nscan++ & 1], tot) - v);
        while (m) {
            u32 b = __ffs(m) - 1;
            m &= m - 1;
            sorted[pos++] = p * P.maxcol + wd * 32 + b;
        }
        A += (u32)tot;
    }
    __syncthreads();  // `sorted` complete
    // 2. exclusive scan of (lookups, events, energy record words) per anchor
    u64* off = P.evoff + (u64)w * nc;
    u64 carry = 0;
    for (u32 c0 = 0; c0 < A; c0 += MB) {
        u32 q = c0 + tid;
        u64 v = 0;
        if (q < A) {
            u64 ix = ev_index(P, w, sorted[q]);
            const Ev& e = P.ev[ix];
            u32 lk = 0;
            for (u32 j = 0; j < e.n; j++) lk += e.kind[j] != EV_REMOVED;
            u32 ew = e.hased ? 1 + __popc(ed_mask(P.ed[ix])) : 0;
            v = (u64)ew << SC_EW | (u64)e.n << SC_EV | lk;
        }
        u64 tot, x = block_scan(v, ws[nscan++ & 1], tot);
        if (q < A) off[q] = carry + x - v;
        carry += tot;
    }
    u32 E = (u32)((carry >> SC_EV) & SC_M21), L = (u32)(carry & SC_M21), EWN = (u32)(carry >> SC_EW);
    // 3. lookups, energy records and free-list operations
    u32 ns = P.nstream[w];
    Rec* stream = P.stream + (u64)w * P.scap;
    u32 now = (u32)(P.step0[w] + done + 1);
    u32* ops = E <= OPS_SH ? sops : P.ops + (u64)w * 3 * nc;
    u32 ne = P.energy ? P.nerec[w] : 0;
    for (u32 q = tid; q < A; q += MB) {
        u64 ix = ev_index(P, w, sorted[q]);
        const Ev& e = P.ev[ix];
        u32 eo = (u32)((off[q] >> SC_EV) & SC_M21), lo = (u32)(off[q] & SC_M21);
        if (e.hased) {
            // the action's energy record, in commit order (EDelta::apply's sums are the host's)
            const ED& d = P.ed[ix];
            u32 m = ed_mask(d);
            u64 o = (u64)ne + (off[q] >> SC_EW);
            if (o + 1 + __popc(m) <= P.ecap) {
                u64* r = P.erec + (u64)w * P.ecap + o;
                r[0] = (u64)m | (u64)(d.has_sp ? 1 : 0) << 8 | (u64)(d.lysed & 0xffff) << 16 | (u64)d.sp << 32;
                u32 j = 1;
                for (int k = 0; k < 8; k++)
                    if (m >> k & 1) r[j++] = (u64)__double_as_longlong(d.f[k]);
            } else {
                atomicOr(P.err + w, ERR_EREC);
            }
        }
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
                    r.kind = (e.kind[j] == EV_SPECIES ? SK_RELEASE : a == NO_CELL ? SK_LOST : SK_PLACED) | (e.kind[j] == EV_PRODUCT_ID ? SK_ID : 0);
                    r.pad = (u8)(e.len[j] >> 16);  // EXECLOG: a product's code (0 when off)
                    r.off = e.off[j];
                    stream[idx] = r;
                } else {
                    atomicOr(P.err + w, ERR_STREAM);
                }
                u32 h = HANDLE | idx;
                if (e.kind[j] == EV_SPECIES) {
                    P.cell[a].sp = h;
                } else if (a != NO_CELL) {
                    P.cell[a].sp = e.kind[j] == EV_PRODUCT_ID ? e.off[j] : h;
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
        if (P.energy) {
            u32 end = ne + EWN < P.ecap ? ne + EWN : P.ecap;
            P.nerec[w] = end;
            P.erec_end[(u64)w * P.drain + sidx] = end;
        }
        if (w == 0)
            for (u32 p = 0; p < P.ncol * NQ; p++) P.nreq[p] = 0;
        if (nslots == lo + top && P.extinct[w] == 0) P.extinct[w] = now;
        // an early drain when a log might not take one more step: at most 3 lookups and 9 energy
        // record words per anchor, 3 field words per cell, a kin pair and 2 deaths per cell (the
        // host sizes each log for at least two such steps); sequence bytes have no useful bound,
        // so the arena stops at 3/4 full
        u64 c = nc;
        auto near = [](u32 used, u32 cap, u64 worst) { return (u64)used + worst > cap; };
        bool full = near(ns + L, P.scap, 3 * c) || near(P.alen[w], P.acap, P.acap / 4) || near(P.nkin[w], P.kcap, c)
                 || (P.energy && (near(P.nerec[w], P.ecap, 9 * c) || near(P.nfv[w], P.fvcap, 3 * c)))
                 || (P.offlog && near(P.ndeath[w], P.dcap, 2 * c));
        if (full || (P.halt_test && (sidx + 1) % P.halt_test == 0)) *P.halt = sidx + 1;
    }
    __syncthreads();
    if (fits)
        for (u32 i = tid; i < n_anchor; i += MB) fl[lo + i] = stk[i];
}

// CELL_ENERGY, before a step's phases: World::energy_influx. Each cell takes its influx
// a = min(max(E_MAX - e, 0), E_INFLUX); diffusion reads the neighbours after their influx (from
// ce2, influx_kernel's), with the CPU's arithmetic: c + d * (((up + dn) + l + r) - 4c); then the
// cap. Result to ce, in place (a thread reads no other cell's ce). The sums of a (influx) and of the cap
// excess (heat_cap) are the host's: each block of FB cells writes a header word (bits 0-8: cells
// whose a is exactly E_INFLUX, 9-17: other nonzero a, 18-26: cells over the cap, 32-63: offset of
// its values in fval), and its values in cell order: per other nonzero a, the number of
// E_INFLUX cells before it in the block and the value; then each cap excess. A zero adds nothing
// to a sum (which is never -0), so zeros are left out. A stopped world is left as it is.
#define FB 256
// With diffusion, first each cell's energy after its influx, e + a, to ce2 (the same arithmetic as
// field_kernel's, so the same bits): computed once, not by each of the four neighbours (FP64 is
// slow on these cards: field_kernel took twice as long).
extern "C" __global__ void __launch_bounds__(FB) influx_kernel(const __grid_constant__ DevWorld P, u32 sidx) {
    if (halted(P, sidx)) return;
    u32 w = blockIdx.y, c = blockIdx.x * FB + threadIdx.x;
    if (c >= P.ncells || P.extinct[w]) return;
    u64 g = (u64)w * P.ncells + c;
    double e = P.ce[g];
    P.ce2[g] = e + fmin(fmax(P.e_max - e, 0.0), P.e_influx);
}

extern "C" __global__ void __launch_bounds__(FB) field_kernel(const __grid_constant__ DevWorld P, u32 sidx) {
    __shared__ u32 cnt[3][FB / 32];
    __shared__ u32 sbase;
    __shared__ bool sok;
    if (halted(P, sidx)) return;
    u32 w = blockIdx.y, b = blockIdx.x, tid = threadIdx.x, lane = tid & 31, wp = tid >> 5;
    u32 c = b * FB + tid;
    u64 base = (u64)w * P.ncells;
    u64* hdr = P.fhdr + ((u64)w * P.drain + sidx) * P.nblk + b;
    if (P.extinct[w]) {
        if (tid == 0) *hdr = 0;
        return;
    }
    const double cap = P.e_max, inf = P.e_influx, d = P.e_diffuse;
    double a = 0.0, over = 0.0;
    bool isinf = false, isx = false, isover = false;
    if (c < P.ncells) {
        u32 gx = P.gx, gy = P.gy, x = c % gx, y = c / gx;
        const double* ce2 = P.ce2 + base;
        double e = P.ce[base + c];
        a = fmin(fmax(cap - e, 0.0), inf);
        double out = e + a;
        if (d > 0.0) {
            u32 up = y == 0 ? gy - 1 : y - 1, dn = y + 1 == gy ? 0 : y + 1, l = x == 0 ? gx - 1 : x - 1, r = x + 1 == gx ? 0 : x + 1;
            double vu = ce2[up * gx + x], vd = ce2[dn * gx + x], vl = ce2[y * gx + l], vr = ce2[y * gx + r];
            double nb = vu + vd + vl + vr;
            out = out + d * (nb - 4.0 * out);
            if (out > cap) {
                over = out - cap;
                out = cap;
                isover = true;
            }
        }
        P.ce[base + c] = out;
        isinf = a != 0.0 && a == inf;
        isx = a != 0.0 && a != inf;
    }
    const u32 FULL = 0xffffffffu;
    u32 mi = __ballot_sync(FULL, isinf), mx = __ballot_sync(FULL, isx), mo = __ballot_sync(FULL, isover);
    if (lane == 0) {
        cnt[0][wp] = __popc(mi);
        cnt[1][wp] = __popc(mx);
        cnt[2][wp] = __popc(mo);
    }
    __syncthreads();
    // this lane's place among the block's cells of its kind (and E_INFLUX cells before it)
    u32 lt = (1u << lane) - 1, pi = __popc(mi & lt), px = __popc(mx & lt), po = __popc(mo & lt);
    u32 ni = 0, nx = 0, no = 0;
    for (u32 k = 0; k < FB / 32; k++) {
        if (k < wp) {
            pi += cnt[0][k];
            px += cnt[1][k];
            po += cnt[2][k];
        }
        ni += cnt[0][k];
        nx += cnt[1][k];
        no += cnt[2][k];
    }
    if (tid == 0) {
        u32 words = 2 * nx + no, at = words ? atomicAdd(P.nfv + w, words) : 0;
        sok = (u64)at + words <= P.fvcap;
        if (!sok) atomicOr(P.err + w, ERR_FIELD);
        sbase = at;
        *hdr = (u64)ni | (u64)nx << 9 | (u64)no << 18 | (u64)at << 32;
    }
    __syncthreads();
    if (!sok) return;
    u64* v = P.fval + (u64)w * P.fvcap + sbase;
    if (isx) {
        v[2 * px] = pi;
        v[2 * px + 1] = (u64)__double_as_longlong(a);
    }
    if (isover) v[2 * nx + po] = (u64)__double_as_longlong(over);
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

// The host's new known-species entries: n entries of 4 u64 (slot | world << 32, key lo, key hi, id).
extern "C" __global__ void spc_put_kernel(const __grid_constant__ DevWorld P, const u64* ent, u32 n) {
    for (u32 i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x) {
        const u64* x = ent + 4 * (u64)i;
        u32 slot = (u32)x[0], w = (u32)(x[0] >> 32);
        SpC& e = P.spc[(u64)w * (P.spmask + 1) + slot];
        e.klo = x[1];
        e.khi = x[2];
        e.id = (u32)x[3];
        e.used = 1;
    }
}

// ---- alignment microbenchmark and exactness harness (smol-gpu bench-align) ----
// One block: `reps` alignments of complement(a) against b by the chosen version; out: the last
// result. mode 0/1/2: block_align with 512/128/32 threads (one group), 3: warp_align or
// coop_align (one warp), 4: row_align (one warp), 9: only the barriers block_align<512> would
// wait at (timing; out is meaningless).
extern "C" __global__ void __launch_bounds__(512, 1) bench_align_kernel(const float* score, const signed char* index, const u8* a, u32 la, const u8* b, u32 lb, u32 reps, u32 mode, Al* out, DP* scr) {
    __shared__ Shared S;
    __shared__ AlShared H;
    for (u32 i = threadIdx.x; i < 35 * SST; i += blockDim.x) S.sc[i] = score[i];
    for (u32 i = threadIdx.x; i < 256; i += blockDim.x) {
        S.ix[i] = index[i];
        S.cix[i] = index[complement((u8)i)];
    }
    if (threadIdx.x == 0) S.gap = score[34 * SST];
    __syncthreads();
    Al r = {0.0f, 0, 0, 0, 0};
    for (u32 k = 0; k < reps; k++) {
        if (mode == 0) r = block_align<512>(a, la, b, lb, S, H, 0, 0);
        else if (mode == 1) { if (threadIdx.x < 128) r = block_align<128>(a, la, b, lb, S, H, 0, 1); }
        else if (mode == 2) { if (threadIdx.x < 32) r = block_align<32>(a, la, b, lb, S, H, 0, 0); }
        else if (mode == 3) {
            if (threadIdx.x < 32)
                r = la <= 32 && lb > 256 ? coop_align(a, la, b, lb, S, scr + threadIdx.x * (MAXB + 1)) : warp_route(a, la, b, lb, S, scr + threadIdx.x * (MAXB + 1));
        }
        else if (mode == 4) { if (threadIdx.x < 32) r = row_align(a, la, b, lb, S); }
        else if (mode == 9) {
            u32 nl = (lb + CW - 1) / CW;
            for (u32 tau = 1; tau + 1 <= la + nl; tau++) gsync<512>(0);
        }
    }
    if (threadIdx.x == 0) *out = r;
}

// VESICLES (Part B candidate B2a)
#include "vesicles.cu"
