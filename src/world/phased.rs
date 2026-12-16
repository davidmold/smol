//! PHASED 1: the grid update in phases (spec: docs/phased_update.md).
//!
//! The default update visits every molecule in one random order, each seeing every change made
//! before it. Here a step is a random sequence of **phases**, one per cell colour; in a phase,
//! only molecules anchored on cells of that colour act (a free molecule on its own cell, a bound
//! pair on its active member's cell). Everything an action reads or writes lies within
//! Chebyshev radius `R` of its anchor (its **footprint**), and same-coloured cells are at least
//! `2R + 1` apart on the torus, so the actions of one phase touch disjoint cells and molecules
//! and can run on several threads.
//!
//! Output is the same for any number of threads:
//! - each action draws from its own random stream, seeded from one number drawn from the world
//!   RNG at the start of the step and the anchor cell;
//! - everything an action cannot do inside its footprint (allocating molecule slots, assigning
//!   new species ids, observer calls, OFFSPRINGLOG totals, energy-ledger sums, diagnostic log
//!   lines) is recorded as an event and applied after the phase, in anchor-cell order;
//! - counters are integers, summed after the phase; caches (binding, PARASITEFREE) change speed only.
//!
//! The action code mirrors `World::act_free` / `World::act_pair` and their helpers for the
//! supported options (see config.rs for what PHASED rejects). Keep the two in step.
//!
//! Footprint audit (R = 1), one-sided reactions:
//! - act_free: decay removes the molecule itself (energy back to its own cell); it reads its 8
//!   neighbours and may bind one (that molecule's bond, slot, turn).
//! - act_pair: the passive is a neighbour of the active (pairs form between neighbours and
//!   nothing moves); decay, release and destruction touch only the two; CELL_ENERGY pays from
//!   the executor's (active's) tank and cell; lysis feeds the active's tank, spilling to its cell;
//!   a removed molecule returns energy to its own cell; products go to empty neighbours of the
//!   active (`place_product(.., near = act, ..)`), as do STRANDCOPY's unfinished strands (only
//!   the active builds one when reactions are one-sided).

use super::*;
use crate::reaction::{exec_bits, exec_code, Ctx, Outcome, Pointers, Strand};
use rayon::prelude::*;

/// Chebyshev radius of every action's footprint.
const R: usize = 1;
/// Minimum distance between same-coloured cells.
const S: usize = 2 * R + 1;
/// Grid entry of a cell holding a product that is placed but not yet materialised (only ever
/// seen inside the footprint of the action that placed it, during its phase).
const RESERVED: u32 = u32::MAX;
/// Phases with fewer cells than this run on one thread.
const MIN_PAR_CELLS: usize = 256;
/// A phase is cut into this many chunks per thread (chunking does not change the output).
const CHUNKS_PER_THREAD: usize = 4;

/// Colour values along one axis of length n: i mod S, except that the n mod S cells past the
/// last whole block of S each get a value of their own. Returns the values and how many there are.
fn axis_colours(n: usize) -> (Vec<usize>, usize) {
    let full = S * (n / S);
    if full == 0 {
        return ((0..n).collect(), n);
    }
    ((0..n).map(|i| if i < full { i % S } else { S + (i - full) }).collect(), S + (n - full))
}

/// The cells of each colour, in increasing cell index (the anchor-cell order).
pub(super) struct Colouring {
    pub cells: Vec<Vec<u32>>,
}

impl Colouring {
    pub fn new(gx: usize, gy: usize) -> Colouring {
        let (cx, nx) = axis_colours(gx);
        let (cy, ny) = axis_colours(gy);
        let mut cells = vec![Vec::new(); nx * ny];
        for y in 0..gy {
            for x in 0..gx {
                cells[cx[x] * ny + cy[y]].push((y * gx + x) as u32);
            }
        }
        Colouring { cells }
    }
}

/// PHASED state kept in the world between steps.
pub(super) struct Phased {
    col: Colouring,
    /// None: everything runs on the calling thread
    pool: Option<rayon::ThreadPool>,
    /// one per chunk of a phase's cells (scratch and event logs, reused every phase)
    locals: Vec<Local>,
    /// per cell: the last step in which the molecule there had its turn. Under PHASED this
    /// stands in for World::acted (per molecule): molecules never move, and a product placed in
    /// a cell is marked as having had its turn, so the two agree; but threads write the cells of
    /// their own band of the grid instead of scattered molecule slots, which share cache lines.
    turn: Vec<u64>,
}

impl Phased {
    pub fn new(gx: usize, gy: usize, threads: usize) -> Phased {
        let threads = if threads == 0 { std::thread::available_parallelism().map_or(1, |n| n.get()) } else { threads };
        let pool = if threads > 1 {
            Some(rayon::ThreadPoolBuilder::new().num_threads(threads).build().expect("THREADS: cannot start the thread pool"))
        } else {
            None
        };
        // several chunks per thread, so that threads that draw cheap chunks take more of them
        let chunks = if threads > 1 { CHUNKS_PER_THREAD * threads } else { 1 };
        Phased { col: Colouring::new(gx, gy), pool, locals: (0..chunks).map(|_| Local::new()).collect(), turn: vec![0; gx * gy] }
    }
}

/// What an action leaves to be done after its phase.
enum Ev {
    /// A product: its species is looked up (or created) and reported; if it was placed (on the
    /// cell `at`, already reserved in the grid), it is materialised.
    /// xc: its EXECLOG code (0 when EXECLOG is off).
    Product { key: u128, seq: Vec<u8>, sp_act: u32, sp_pas: u32, at: Option<(usize, usize)>, xc: u8 },
    /// A released molecule whose new sequence had no species id at the start of the phase.
    Species { idx: usize, key: u128, sp_act: u32, sp_pas: u32 },
    /// A molecule was removed: OFFSPRINGLOG totals, and its slot goes back on the free list.
    Removed(usize),
    /// One action's energy flows.
    Energy(EDelta),
    /// A line for SMOL_CUTLOG (false) or SMOL_LYSISLOG (true).
    Line(bool, String),
}

/// CELL_ENERGY flows of one action (see EnergyStats). One-sided, only the active pays or lyses,
/// so there is at most one species entry.
#[derive(Clone, Copy, Default, PartialEq)]
struct EDelta {
    heat_decay: f64,
    heat_lost: f64,
    heat_lysis: f64,
    heat_copy: f64,
    heat_cap: f64,
    heat_step: f64,
    spent_mol: f64,
    spent_cell: f64,
    copies_paid: u64,
    stalls: u64,
    lysis_events: u64,
    lysis_released: u64,
    lysed_syms: u64,
    sp: Option<(u32, f64, f64, u64)>,
}

impl EDelta {
    fn sp(&mut self, sp: u32) -> &mut (u32, f64, f64, u64) {
        let e = self.sp.get_or_insert((sp, 0.0, 0.0, 0));
        assert_eq!(e.0, sp, "PHASED: two species paid in one action");
        e
    }

    fn apply(&self, st: &mut EnergyStats) {
        st.heat_decay += self.heat_decay;
        st.heat_lost += self.heat_lost;
        st.heat_lysis += self.heat_lysis;
        st.heat_copy += self.heat_copy;
        st.heat_cap += self.heat_cap;
        st.heat_step += self.heat_step;
        st.spent_mol += self.spent_mol;
        st.spent_cell += self.spent_cell;
        st.copies_paid += self.copies_paid;
        st.stalls += self.stalls;
        st.lysis_events += self.lysis_events;
        st.lysis_released += self.lysis_released;
        st.lysed_syms += self.lysed_syms;
        if let Some((sp, a, b, c)) = self.sp {
            let e = st.sp.entry(sp).or_insert((0.0, 0.0, 0));
            e.0 += a;
            e.1 += b;
            e.2 += c;
        }
    }
}

/// splitmix64's output function.
fn mix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

// ---- shared access during a phase ----------------------------------------------------------
//
// SAFETY. During a phase several threads act at once on the world's per-cell and per-molecule
// arrays (grid, cell energy, molecules, slot states, turns). They do so only through `Sh`, whose
// accessors index raw pointers taken from those arrays before the phase. The invariant that
// makes this sound: an action touches only cells within radius R of its anchor and molecules on
// those cells, and the anchors of one phase are at least 2R + 1 apart, so no element is touched
// by two actions of a phase. (Debug builds check every access against the footprint.) Nothing
// reallocates the arrays during a phase (molecules are materialised after it), and the end of
// the phase (rayon's join) orders all of a phase's writes before the next phase. The rest of the
// world is only read during a phase, through `w`; the arrays are never read through `w`.

struct Sh<'a> {
    w: &'a World,
    /// array lengths: every index is checked against them, in release builds too, so that a
    /// broken invariant panics instead of reaching past an array
    nmols: usize,
    ncells: usize,
    /// cell energy entries (0 when CELL_ENERGY is off)
    nce: usize,
    mols: *mut Mol,
    grid: *mut u32,
    slot: *mut u8,
    turn: *mut u64,
    ce: *mut f64,
}

unsafe impl Sync for Sh<'_> {}

#[cfg(debug_assertions)]
thread_local! {
    /// the anchor cell (x, y) of the action running on this thread
    static ANCHOR: std::cell::Cell<(usize, usize)> = const { std::cell::Cell::new((0, 0)) };
}

#[allow(clippy::mut_from_ref)]
impl<'a> Sh<'a> {
    fn new(w: &'a mut World, turn: &'a mut [u64]) -> Sh<'a> {
        let (nmols, ncells, nce) = (w.mols.len(), w.grid.len(), w.cell_energy.len());
        assert!(w.slot.len() == nmols && turn.len() == ncells && (nce == 0 || nce == ncells));
        let (mols, grid, slot, turn, ce) =
            (w.mols.as_mut_ptr(), w.grid.as_mut_ptr(), w.slot.as_mut_ptr(), turn.as_mut_ptr(), w.cell_energy.as_mut_ptr());
        Sh { w, nmols, ncells, nce, mols, grid, slot, turn, ce }
    }

    /// Debug builds: panic if (x, y) is outside the running action's footprint.
    #[cfg(debug_assertions)]
    fn check(&self, x: usize, y: usize) {
        let (ax, ay) = ANCHOR.with(|a| a.get());
        let d = |a: usize, b: usize, n: usize| {
            let d = a.abs_diff(b);
            d.min(n - d)
        };
        assert!(d(ax, x, self.w.gx).max(d(ay, y, self.w.gy)) <= R, "PHASED: action anchored at ({ax}, {ay}) touched ({x}, {y})");
    }
    #[inline]
    fn check_mol(&self, _i: usize) {
        assert!(_i < self.nmols, "PHASED: molecule index {_i} out of range");
        #[cfg(debug_assertions)]
        {
            let m = unsafe { &*self.mols.add(_i) };
            self.check(m.x, m.y);
        }
    }
    #[inline]
    fn check_cell(&self, _c: usize) {
        assert!(_c < self.ncells, "PHASED: cell {_c} out of range");
        #[cfg(debug_assertions)]
        self.check(_c % self.w.gx, _c / self.w.gx);
    }

    /// As the default sweep does, ask for the memory of the actions coming up in this chunk:
    /// first the molecule, then (once it has arrived) its string and its partner, then the
    /// partner's string. Changes nothing but timing. The reads are of anchors later in the same
    /// chunk, which only this thread touches during the phase (their footprints are disjoint
    /// from every other action's), so they bypass the footprint check.
    #[inline]
    fn prefetch(&self, cells: &[u32], k: usize) {
        let mol_at = |j: usize| -> Option<&Mol> {
            let c = *cells.get(j)? as usize;
            assert!(c < self.ncells);
            let g = unsafe { *self.grid.add(c) };
            if g == 0 || g == RESERVED || g as usize > self.nmols { None } else { Some(unsafe { &*self.mols.add((g - 1) as usize) }) }
        };
        let partner = |m: &Mol| match m.bond {
            Bond::Active { partner, .. } | Bond::Passive { partner } if partner < self.nmols => Some(unsafe { &*self.mols.add(partner) }),
            Bond::Active { .. } | Bond::Passive { .. } => None,
            Bond::Free => None,
        };
        if let Some(m) = mol_at(k + 3 * AHEAD) {
            prefetch_mol(m);
        }
        if let Some(m) = mol_at(k + 2 * AHEAD) {
            prefetch_str(&m.strand);
            if let Some(p) = partner(m) {
                prefetch_mol(p);
            }
        }
        if let Some(p) = mol_at(k + AHEAD).and_then(partner) {
            prefetch_str(&p.strand);
        }
    }

    #[inline]
    fn m(&self, i: usize) -> &Mol {
        self.check_mol(i);
        unsafe { &*self.mols.add(i) }
    }
    /// The caller must not hold another reference to molecule i.
    #[inline]
    fn mm(&self, i: usize) -> &mut Mol {
        self.check_mol(i);
        unsafe { &mut *self.mols.add(i) }
    }
    #[inline]
    fn grid(&self, c: usize) -> u32 {
        self.check_cell(c);
        unsafe { *self.grid.add(c) }
    }
    #[inline]
    fn set_grid(&self, c: usize, v: u32) {
        self.check_cell(c);
        unsafe { *self.grid.add(c) = v }
    }
    #[inline]
    fn slot(&self, i: usize) -> u8 {
        self.check_mol(i);
        unsafe { *self.slot.add(i) }
    }
    #[inline]
    fn set_slot(&self, i: usize, v: u8) {
        self.check_mol(i);
        unsafe { *self.slot.add(i) = v }
    }
    #[inline]
    fn turn(&self, c: usize) -> u64 {
        self.check_cell(c);
        unsafe { *self.turn.add(c) }
    }
    #[inline]
    fn set_turn(&self, c: usize, v: u64) {
        self.check_cell(c);
        unsafe { *self.turn.add(c) = v }
    }
    /// The cell of molecule i.
    #[inline]
    fn cell_of(&self, i: usize) -> usize {
        let m = self.m(i);
        self.w.cell(m.x, m.y)
    }
    #[inline]
    fn ce(&self, c: usize) -> &mut f64 {
        assert!(c < self.nce, "PHASED: cell energy {c} out of range");
        self.check_cell(c);
        unsafe { &mut *self.ce.add(c) }
    }
}

// ---- one chunk of a phase --------------------------------------------------------------------

/// Per-thread state: the action's random stream, counters, scratch, and the event log.
struct Local {
    rng: Xoshiro,
    stats: Stats,
    ed: EDelta,
    log: Vec<Ev>,
    al: Aligner,
    comp: Vec<u8>,
    label: Vec<u8>,
    other: Vec<u8>,
    products: Vec<Vec<u8>>,
    /// EXECLOG: the code of the product being placed
    xcode: u8,
    /// cache entries found during the phase (added to the world's caches after it)
    bind_new: FastMap<(u32, u32), (f32, usize, usize)>,
    selfcopy_new: HashMap<Vec<u8>, bool>,
    #[cfg(test)]
    acts: Vec<usize>,
}

impl Local {
    fn new() -> Local {
        Local {
            rng: Xoshiro::new(0),
            stats: Stats::default(),
            ed: EDelta::default(),
            log: Vec::new(),
            al: Aligner::new(),
            comp: Vec::new(),
            label: Vec::new(),
            other: Vec::new(),
            products: Vec::new(),
            xcode: 0,
            bind_new: FastMap::default(),
            selfcopy_new: HashMap::new(),
            #[cfg(test)]
            acts: Vec::new(),
        }
    }

    /// Every action anchored on `cells` (one colour's cells, or a contiguous run of them).
    fn run(&mut self, sh: &Sh, cells: &[u32], now: u64, key: u64) {
        let w = sh.w;
        for (k, &c) in cells.iter().enumerate() {
            sh.prefetch(cells, k);
            let c = c as usize;
            #[cfg(debug_assertions)]
            ANCHOR.with(|a| a.set((c % w.gx, c / w.gx)));
            let g = sh.grid(c);
            if g == 0 {
                continue;
            }
            debug_assert_ne!(g, RESERVED);
            let idx = (g - 1) as usize;
            if sh.turn(c) >= now {
                continue;
            }
            let partner = match sh.m(idx).bond {
                Bond::Free => None,
                Bond::Active { partner, .. } => Some(partner),
                Bond::Passive { .. } => continue, // a pair acts from its active's cell
            };
            self.rng = Xoshiro::new(mix64(key ^ mix64(c as u64)));
            sh.set_turn(c, now);
            #[cfg(test)]
            self.acts.push(idx);
            match partner {
                None => self.act_free(sh, idx, now),
                Some(pas) => {
                    #[cfg(test)]
                    self.acts.push(pas);
                    self.act_pair(sh, idx, pas, now)
                }
            }
            if w.energy_on && self.ed != EDelta::default() {
                self.log.push(Ev::Energy(std::mem::take(&mut self.ed)));
            }
        }
    }

    // -- as World::rate_turn, roll_decay_of, dfactor (VERTICAL is rejected under PHASED) --

    fn rate_turn(&mut self, w: &World, x: usize) -> bool {
        if w.rate_min >= 1.0 && w.rate_max >= 1.0 && w.shade <= 0.0 {
            return true;
        }
        let x = x % w.sx;
        let half = w.sx as f64 / 2.0;
        let warmth = 1.0 - ((x as f64 - half).abs() / half);
        let r = w.rate_min + (w.rate_max - w.rate_min) * warmth;
        self.rng.next_f64() < r
    }

    fn dfactor(sh: &Sh, idx: usize) -> f64 {
        match &sh.w.dweights {
            None => 1.0,
            Some(wt) => {
                let s = sh.m(idx).strand.seq();
                if s.is_empty() { 1.0 } else { s.iter().map(|&c| wt[c as usize]).sum::<f64>() / s.len() as f64 }
            }
        }
    }

    fn roll_decay_of(&mut self, sh: &Sh, a: usize, b: Option<usize>) -> bool {
        let w = sh.w;
        if w.dweights.is_none() {
            return self.rng.next_f64() < w.decay;
        }
        let f = match b { None => Self::dfactor(sh, a), Some(b) => 0.5 * (Self::dfactor(sh, a) + Self::dfactor(sh, b)) };
        self.rng.next_f64() < w.decay * f
    }

    // -- as World::remove, release, place_product, finish --

    fn remove(&mut self, sh: &Sh, idx: usize) {
        let w = sh.w;
        let c = w.cell(sh.m(idx).x, sh.m(idx).y);
        sh.set_grid(c, 0);
        if w.energy_on {
            let m = sh.mm(idx);
            let len = m.strand.len() as f64;
            let ret = len * w.e_return + m.energy;
            m.energy = 0.0;
            self.ed.heat_decay += len * (1.0 - w.e_return);
            let over = self.add_cell_energy(sh, c, ret);
            self.ed.heat_cap += over;
        }
        let m = sh.mm(idx);
        m.alive = false;
        m.bond = Bond::Free;
        sh.set_slot(idx, DEAD);
        self.log.push(Ev::Removed(idx));
    }

    fn release(&mut self, sh: &Sh, idx: usize, sp_act: u32, sp_pas: u32) {
        sh.mm(idx).bond = Bond::Free;
        sh.set_slot(idx, FREE);
        let m = sh.mm(idx);
        if !m.strand.dirty {
            return;
        }
        let key = seq_key(m.strand.seq());
        match sh.w.species.get(&key) {
            Some(&id) => m.species = id,
            // new this phase (perhaps from another action): assigned after the phase, in order
            None => self.log.push(Ev::Species { idx, key, sp_act, sp_pas }),
        }
    }

    fn can_self_copy(&mut self, w: &World, seq: &[u8]) -> bool {
        if let Some(&b) = w.selfcopy.get(seq).or_else(|| self.selfcopy_new.get(seq)) {
            return b;
        }
        let ok = self_copy_probe(seq, &mut self.al, &w.tab, w.bindlen, w.bind_t, &w.chem, w.pf_strict);
        self.selfcopy_new.insert(seq.to_vec(), ok);
        ok
    }

    fn place_product(&mut self, sh: &Sh, seq: Vec<u8>, near: usize, other: usize, sp_act: u32, sp_pas: u32) {
        let w = sh.w;
        if w.parasite_free != 0 && !self.can_self_copy(w, &seq) {
            let exact = sh.m(near).strand.seq() == &seq[..] || (other != near && sh.m(other).strand.seq() == &seq[..]);
            let block = w.parasite_free == 1 || (exact && (w.pf_prob >= 1.0 || self.rng.next_f64() < w.pf_prob));
            if block {
                self.stats.blocked += 1;
                self.dissolve_lost(sh, near, seq.len());
                return;
            }
            if exact {
                self.stats.pf_passed += 1;
            }
        }
        let (x, y) = (sh.m(near).x, sh.m(near).y);
        let mut empty = [(0usize, 0usize); 26];
        let mut n = 0;
        let mut nb = [(0, 0); 26];
        let nn = w.neighbours_into(x, y, &mut nb);
        for &(nx, ny) in &nb[..nn] {
            if sh.grid(w.cell(nx, ny)) == 0 {
                empty[n] = (nx, ny);
                n += 1;
            }
        }
        let key = seq_key(&seq);
        if n == 0 {
            let len = seq.len();
            self.log.push(Ev::Product { key, seq, sp_act, sp_pas, at: None, xc: self.xcode });
            self.dissolve_lost(sh, near, len);
            return; // no room: the product is lost
        }
        if w.offspring_log {
            sh.mm(near).made += 1;
            if other != near && sh.m(other).alive && sh.m(other).strand.seq() == &seq[..] {
                sh.mm(other).copied += 1;
            } else if sh.m(near).strand.seq() == &seq[..] {
                sh.mm(near).copied += 1;
            }
        }
        let at = empty[self.rng.below(n)];
        sh.set_grid(w.cell(at.0, at.1), RESERVED);
        self.log.push(Ev::Product { key, seq, sp_act, sp_pas, at: Some(at), xc: self.xcode });
    }

    fn flush_nascent(&mut self, sh: &Sh, act: usize, pas: usize, sp_act: u32, sp_pas: u32) {
        if !sh.w.strandcopy {
            return;
        }
        let (n, pn) = match &mut sh.mm(act).bond {
            Bond::Active { ext: Some(e), .. } => (std::mem::take(&mut e.nas), std::mem::take(&mut e.pnas)),
            _ => return,
        };
        // only the passive's own program (TWOSIDED) builds pn, and it would be placed beside
        // the passive, outside the footprint
        assert!(pn.is_empty(), "PHASED: a passive nascent strand (TWOSIDED state)");
        if !n.is_empty() {
            self.stats.products += 1;
            self.stats.unfinished += 1;
            self.place_product(sh, n, act, pas, sp_act, sp_pas);
        }
    }

    fn finish(&mut self, sh: &Sh, out: Outcome, act: usize, pas: usize, sp_act: u32, sp_pas: u32) {
        if out != Outcome::Continue {
            self.flush_nascent(sh, act, pas, sp_act, sp_pas);
        }
        match out {
            Outcome::Continue => {}
            Outcome::Ended => {
                self.stats.ended += 1;
                self.release(sh, act, sp_act, sp_pas);
                self.release(sh, pas, sp_act, sp_pas);
            }
            Outcome::ActiveDestroyed => {
                self.remove(sh, act);
                self.release(sh, pas, sp_act, sp_pas);
            }
            Outcome::PassiveDestroyed => {
                self.remove(sh, pas);
                self.release(sh, act, sp_act, sp_pas);
            }
        }
    }

    // -- the two actions: as World::act_free and World::act_pair --

    fn act_free(&mut self, sh: &Sh, idx: usize, now: u64) {
        let w = sh.w;
        if self.roll_decay_of(sh, idx, None) {
            self.remove(sh, idx);
            return;
        }
        let (x, y) = (sh.m(idx).x, sh.m(idx).y);
        if !self.rate_turn(w, x) {
            return;
        }
        let mut cand = [(0usize, 0usize); 26];
        let mut n = 0;
        let mut cells = [(0, 0); 26];
        let nc = if w.compat_partner {
            cells[..8].copy_from_slice(&w.scan_order(x, y));
            8
        } else {
            w.neighbours_into(x, y, &mut cells)
        };
        for &(nx, ny) in &cells[..nc] {
            let cj = w.cell(nx, ny);
            let g = sh.grid(cj);
            if g != 0 {
                debug_assert_ne!(g, RESERVED);
                let j = (g - 1) as usize;
                if sh.slot(j) == FREE && sh.turn(cj) < now {
                    cand[n] = (j, cj);
                    n += 1;
                }
            }
        }
        if n == 0 {
            return;
        }
        let (b, cb) = if w.compat_partner {
            self.rng.next_f64(); // the old code drew a number it then ignored
            cand[0]
        } else {
            cand[self.rng.below(n)]
        };
        if w.encounter_turn {
            sh.set_turn(cb, now);
        }
        self.stats.encounters += 1;
        // both are free (DISPLACE is rejected), so species match sequences: cached by species pair
        let key = (sh.m(idx).species, sh.m(b).species);
        let (p, s1, s2) = match w.bind_cache.get(&key).or_else(|| self.bind_new.get(&key)) {
            Some(&v) => v,
            None => {
                self.comp.clear();
                self.comp.extend(sh.m(idx).strand.seq().iter().map(|&c| complement(c)));
                let sw = self.al.align(&self.comp, sh.m(b).strand.seq(), &w.tab);
                let v = (bind_prob_rule(&sw, w.bindlen, w.bind_t), sw.s1, sw.s2);
                self.bind_new.insert(key, v);
                v
            }
        };
        let rno = self.rng.next_f64() as f32;
        if rno >= p {
            return;
        }
        let (act, pas, act_idx, pas_idx) = if s1 >= s2 { (idx, b, s1, s2) } else { (b, idx, s2, s1) };
        let (sp_act, sp_pas) = (sh.m(act).species, sh.m(pas).species);
        self.stats.binds += 1;
        sh.set_turn(cb, now);
        if sp_act == sp_pas {
            self.stats.kin_binds += 1;
        }
        let orig = if w.energy_on { [sh.m(act).strand.len() as u32, sh.m(pas).strand.len() as u32] } else { [0, 0] };
        // STRANDCOPY state (TWOSIDED is rejected under PHASED)
        let ext = if w.strandcopy { Some(Box::new(crate::world::BondExt::default())) } else { None };
        let (la, lp) = (sh.m(act).strand.len(), sh.m(pas).strand.len());
        let ma = sh.mm(act);
        ma.bond = Bond::Active { partner: pas, ptr: Pointers::at_bind_with(act_idx, pas_idx, &w.chem, la, lp), sp_act, sp_pas, p0: p, copied: 0, orig, ext, xm: 0 };
        ma.bound_at = now;
        ma.strand.dirty = false;
        let mp = sh.mm(pas);
        mp.bond = Bond::Passive { partner: act };
        mp.bound_at = now;
        mp.strand.dirty = false;
        sh.set_slot(act, BOUND);
        sh.set_slot(pas, BOUND);
    }

    fn act_pair(&mut self, sh: &Sh, act: usize, pas: usize, now: u64) {
        let w = sh.w;
        sh.set_turn(sh.cell_of(pas), now);
        let (sp_act, sp_pas) = match sh.m(act).bond {
            Bond::Active { sp_act, sp_pas, .. } => (sp_act, sp_pas),
            _ => unreachable!(),
        };
        if !w.decay_independent {
            if self.roll_decay_of(sh, act, Some(pas)) {
                self.stats.pair_decays += 1;
                self.remove(sh, act);
                self.remove(sh, pas);
                return;
            }
        } else {
            let d_act = self.roll_decay_of(sh, act, None);
            let d_pas = self.roll_decay_of(sh, pas, None);
            if d_act || d_pas {
                for (m, dies) in [(act, d_act), (pas, d_pas)] {
                    if dies {
                        self.remove(sh, m);
                    } else {
                        self.release(sh, m, sp_act, sp_pas);
                    }
                }
                return;
            }
        }
        if !self.rate_turn(w, sh.m(act).x) {
            return;
        }
        let (mut ptr, nascent) = match &mut sh.mm(act).bond {
            Bond::Active { ptr, ext, .. } => (ptr.clone(), if w.strandcopy { Some(std::mem::take(&mut ext.as_mut().expect("STRANDCOPY state").nas)) } else { None }),
            _ => unreachable!(),
        };
        let epre = if w.energy_on { self.energy_pre(sh, act, pas, &ptr) } else { EPre::Skip };
        if epre == EPre::Stall {
            self.stats.instr += 1;
            return;
        }
        assert_ne!(act, pas);
        let (own, partner) = (sh.mm(act), sh.mm(pas));
        // EXECLOG: as World::act_pair
        let xb = if w.exec_log { exec_bits(&ptr, &own.strand, &partner.strand) } else { 0 };
        let xptr = if w.exec_log { Some(ptr.clone()) } else { None };
        let mut ctx = Ctx {
            tab: &w.tab,
            al: &mut self.al,
            params: &w.chem,
            label: std::mem::take(&mut self.label),
            other: std::mem::take(&mut self.other),
            nascent,
            cut_partner: 0,
        };
        self.products.clear();
        let out = exec_step(&mut ptr, &mut own.strand, &mut partner.strand, &mut ctx, &mut self.rng, &mut self.products);
        self.label = ctx.label;
        self.other = ctx.other;
        let nascent = ctx.nascent;
        let cut = ctx.cut_partner;
        if cut > 0 {
            self.log_cut(sh, act, pas, sp_act, sp_pas, cut);
        }
        if epre != EPre::Skip {
            self.energy_post(sh, act, pas, sp_act, epre);
        }
        if w.lysis && cut > 0 {
            self.lyse(sh, act, pas, act, 1, sp_act, sp_pas, cut);
        }
        if w.energy_on {
            let (la, lp) = (sh.m(act).strand.len() as u32, sh.m(pas).strand.len() as u32);
            if let Bond::Active { orig, .. } = &mut sh.mm(act).bond {
                orig[0] = orig[0].min(la);
                orig[1] = orig[1].min(lp);
            }
        }
        if let Bond::Active { ptr: p, ext, xm, .. } = &mut sh.mm(act).bond {
            *p = ptr;
            if let Some(q) = &xptr {
                *xm |= xb;
                if !self.products.is_empty() {
                    self.xcode = exec_code(*xm, q);
                    *xm = 0;
                }
            }
            if let Some(n) = nascent {
                ext.as_mut().expect("STRANDCOPY state").nas = n;
            }
        }
        self.stats.instr += 1;
        self.stats.products += self.products.len() as u64;
        let mut products = std::mem::take(&mut self.products);
        for seq in products.drain(..) {
            self.place_product(sh, seq, act, pas, sp_act, sp_pas);
        }
        self.products = products;
        self.finish(sh, out, act, pas, sp_act, sp_pas);
    }

    // -- CELL_ENERGY / LYSIS: as the World methods of the same names --

    fn add_cell_energy(&mut self, sh: &Sh, c: usize, amount: f64) -> f64 {
        let e = sh.ce(c);
        let kept = amount.min((sh.w.e_max - *e).max(0.0));
        *e += kept;
        amount - kept
    }

    fn add_mol_energy(&mut self, sh: &Sh, idx: usize, amount: f64) -> f64 {
        let m = sh.mm(idx);
        let to_mol = amount.min((sh.w.e_mol_max - m.energy).max(0.0));
        m.energy += to_mol;
        let spill = amount - to_mol;
        if spill > 0.0 {
            let c = sh.w.cell(m.x, m.y);
            self.add_cell_energy(sh, c, spill)
        } else {
            0.0
        }
    }

    fn energy_pre(&mut self, sh: &Sh, exec: usize, other: usize, p: &Pointers) -> EPre {
        use crate::reaction::{I, R as RP, W};
        let w = sh.w;
        let (own, par) = (&sh.m(exec).strand, &sh.m(other).strand);
        let at = |side: u8, pos: usize| if side == 1 { own.at(pos) } else { par.at(pos) };
        let maxl = w.chem.maxl;
        let copy = at(p.side[I], p.get(I)) == b'=' && p.get(W) < maxl && p.get(RP) < maxl && at(p.side[RP], p.get(RP)) != 0;
        let before = own.len() + par.len();
        if !copy && w.e_step == 0.0 {
            return EPre::Skip;
        }
        let need = w.e_step + if copy { 2.0 } else { 0.0 };
        let m = sh.m(exec);
        if m.energy + *sh.ce(w.cell(m.x, m.y)) < need {
            self.ed.stalls += 1;
            return EPre::Stall;
        }
        if copy { EPre::Copy(before) } else { EPre::Step }
    }

    fn pay(&mut self, sh: &Sh, exec: usize, sp_exec: u32, amount: f64) {
        let m = sh.mm(exec);
        let from_mol = m.energy.min(amount);
        let from_cell = amount - from_mol;
        m.energy -= from_mol;
        *sh.ce(sh.w.cell(m.x, m.y)) -= from_cell;
        self.ed.spent_mol += from_mol;
        self.ed.spent_cell += from_cell;
        let e = self.ed.sp(sp_exec);
        e.1 += from_mol;
        e.2 += from_cell;
    }

    fn energy_post(&mut self, sh: &Sh, exec: usize, other: usize, sp_exec: u32, pre: EPre) {
        let w = sh.w;
        if w.e_step > 0.0 {
            self.pay(sh, exec, sp_exec, w.e_step);
            self.ed.heat_step += w.e_step;
        }
        if let EPre::Copy(before) = pre {
            let prod: usize = self.products.iter().map(|q| q.len()).sum();
            let after = sh.m(exec).strand.len() + sh.m(other).strand.len() + prod;
            let grew = after as f64 - before as f64;
            let charge = grew.max(1.0);
            self.pay(sh, exec, sp_exec, charge);
            self.ed.heat_copy += charge - grew;
            self.ed.copies_paid += 1;
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn lyse(&mut self, sh: &Sh, exec: usize, other: usize, act: usize, side: usize, sp_exec: u32, sp_other: u32, cut: usize) {
        let w = sh.w;
        if w.lysis_mode == 2 {
            let orig = match &sh.m(act).bond {
                Bond::Active { orig, .. } => orig[side] as usize,
                _ => unreachable!(),
            };
            let len_before = sh.m(other).strand.len() + cut;
            if len_before != orig {
                self.ed.lysis_released += 1;
                self.log_lysis(sh, sp_exec, sp_other, cut, len_before, false);
                return;
            }
        }
        self.log_lysis(sh, sp_exec, sp_other, cut, sh.m(other).strand.len() + cut, true);
        let piece = self.products.pop().expect("a partner cut pushes a product");
        debug_assert_eq!(piece.len(), cut);
        let mut raw = piece.len() as f64;
        let mo = sh.mm(other);
        if mo.strand.is_empty() {
            raw += mo.energy;
            mo.energy = 0.0;
        }
        let gain = raw * w.e_lysis;
        let over = self.add_mol_energy(sh, exec, gain);
        self.ed.heat_lysis += raw - gain;
        self.ed.heat_cap += over;
        self.ed.lysis_events += 1;
        self.ed.lysed_syms += piece.len() as u64;
        self.ed.sp(sp_exec).3 += piece.len() as u64;
    }

    fn dissolve_lost(&mut self, sh: &Sh, near: usize, len: usize) {
        let w = sh.w;
        if !w.energy_on {
            return;
        }
        let c = w.cell(sh.m(near).x, sh.m(near).y);
        let ret = len as f64 * w.e_return;
        self.ed.heat_lost += len as f64 - ret;
        let over = self.add_cell_energy(sh, c, ret);
        self.ed.heat_cap += over;
    }

    fn log_lysis(&mut self, sh: &Sh, sp_exec: u32, sp_other: u32, cut: usize, len_before: usize, dissolved: bool) {
        if sh.w.lysislog.is_some() {
            let l = format!("{}\t{}\t{}\t{}\t{}\t{}", sh.w.step, sp_exec, sp_other, cut, len_before, dissolved as u8);
            self.log.push(Ev::Line(true, l));
        }
    }

    fn log_cut(&mut self, sh: &Sh, exec: usize, other: usize, sp_exec: u32, sp_other: u32, n: usize) {
        if sh.w.cutlog.is_some() {
            let copy = self.products.last().map_or(false, |c| c.as_slice() == sh.m(exec).strand.seq());
            let l = format!("{}\ta\t{}\t{}\t{}\t{}\t{}", sh.w.step, sp_exec, sp_other, n, sh.m(other).strand.len(), copy as u8);
            self.log.push(Ev::Line(false, l));
        }
    }
}

// ---- the step ----------------------------------------------------------------------------------

impl World {
    /// PHASED: copy each live molecule's `acted` to its cell's turn marker, after molecules are
    /// added other than by a phase (at the start, where seed molecules have had step 1's turn,
    /// as in the default update; on restore).
    pub(super) fn sync_turns(&mut self) {
        if let Some(ph) = self.phase.as_mut() {
            for (i, m) in self.mols.iter().enumerate() {
                if m.alive {
                    ph.turn[m.y * self.gx + m.x] = self.acted[i];
                }
            }
        }
    }

    /// PHASED replacement for `sweep`: the colours in a random order, each colour's actions
    /// split across threads, then their events applied in anchor-cell order.
    pub(super) fn phased_sweep(&mut self, now: u64, obs: &mut dyn Observer) {
        let mut ph = self.phase.take().expect("PHASED state");
        let key = self.rng.next_u64();
        let mut order: Vec<usize> = (0..ph.col.cells.len()).collect();
        for i in (1..order.len()).rev() {
            let j = self.rng.below(i + 1);
            order.swap(i, j);
        }
        let Phased { col, pool, locals, turn } = &mut *ph;
        for &colour in &order {
            let cells = &col.cells[colour][..];
            let nch = if pool.is_some() && cells.len() >= MIN_PAR_CELLS { locals.len() } else { 1 };
            let per = cells.len().div_ceil(nch);
            {
                let sh = Sh::new(self, turn);
                let run = |(t, l): (usize, &mut Local)| {
                    let (lo, hi) = ((t * per).min(cells.len()), ((t + 1) * per).min(cells.len()));
                    l.run(&sh, &cells[lo..hi], now, key);
                };
                match pool {
                    Some(p) if nch > 1 => p.install(|| locals[..nch].par_iter_mut().enumerate().for_each(run)),
                    _ => run((0, &mut locals[0])),
                }
            }
            for l in &mut locals[..nch] {
                self.commit(l, turn, now, obs);
            }
        }
        self.phase = Some(ph);
    }

    /// After a phase: one chunk's events, in order, then its counters and cache entries.
    fn commit(&mut self, l: &mut Local, turn: &mut [u64], now: u64, obs: &mut dyn Observer) {
        for ev in l.log.drain(..) {
            match ev {
                Ev::Product { key, seq, sp_act, sp_pas, at, xc } => {
                    let sp = self.species_of_keyed(key, &seq, sp_act as i64, sp_pas as i64, obs);
                    obs.product(sp_act, sp_pas, sp, at.is_some());
                    if self.exec_log {
                        obs.exec_product(sp_act, sp_pas, sp, at.is_some(), xc);
                    }
                    if let Some((x, y)) = at {
                        let maxl = self.chem.maxl;
                        self.add(Strand::new(&seq, maxl), x, y, sp);
                        turn[self.cell(x, y)] = now; // products don't act in the step they're made
                    }
                }
                Ev::Species { idx, key, sp_act, sp_pas } => {
                    let sp = match self.species.get(&key) {
                        Some(&id) => id,
                        None => {
                            let seq = self.mols[idx].strand.seq().to_vec();
                            self.species_of_keyed(key, &seq, sp_act as i64, sp_pas as i64, obs)
                        }
                    };
                    self.mols[idx].species = sp;
                }
                Ev::Removed(idx) => {
                    self.record_death(idx);
                    self.free_slots.push(idx);
                }
                Ev::Energy(d) => d.apply(&mut self.e_stats),
                Ev::Line(lysis, line) => {
                    use std::io::Write;
                    let f = if lysis { self.lysislog.as_mut() } else { self.cutlog.as_mut() };
                    if let Some(f) = f {
                        writeln!(f, "{line}").unwrap();
                    }
                }
            }
        }
        self.stats.add(&l.stats);
        l.stats = Stats::default();
        for (k, v) in l.bind_new.drain() {
            if self.bind_cache.len() >= 2_000_000 {
                self.bind_cache.clear();
            }
            self.bind_cache.insert(k, v);
        }
        self.selfcopy.extend(l.selfcopy_new.drain());
        #[cfg(test)]
        self.act_log.append(&mut l.acts);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::Config;

    struct Nop;
    impl Observer for Nop {
        fn new_species(&mut self, _: u32, _: u64, _: i64, _: i64, _: &[u8]) {}
        fn product(&mut self, _: u32, _: u32, _: u32, _: bool) {}
    }

    /// Records everything the output layer would see.
    #[derive(Default, PartialEq, Debug)]
    struct Rec {
        species: Vec<(u32, u64, i64, i64, Vec<u8>)>,
        products: Vec<(u32, u32, u32, bool)>,
    }
    impl Observer for Rec {
        fn new_species(&mut self, id: u32, born: u64, pa: i64, pp: i64, seq: &[u8]) {
            self.species.push((id, born, pa, pp, seq.to_vec()));
        }
        fn product(&mut self, a: u32, p: u32, c: u32, placed: bool) {
            self.products.push((a, p, c, placed));
        }
    }

    fn torus_dist(a: usize, b: usize, gx: usize, gy: usize) -> usize {
        let d = |a: usize, b: usize, n: usize| {
            let d = a.abs_diff(b);
            d.min(n - d)
        };
        d(a % gx, b % gx, gx).max(d(a / gx, b / gx, gy))
    }

    #[test]
    fn colouring_separates_same_colours() {
        for (gx, gy, ncol) in [(125, 100, 20), (400, 300, 12), (3, 3, 9), (7, 5, 20), (1, 1, 1), (2, 5, 10), (4, 4, 16), (6, 9, 9), (10, 11, 20)] {
            let col = Colouring::new(gx, gy);
            assert_eq!(col.cells.len(), ncol, "{gx}x{gy}");
            let mut seen = vec![0u8; gx * gy];
            for cells in &col.cells {
                assert!(cells.windows(2).all(|p| p[0] < p[1]), "{gx}x{gy}: cells not in order");
                for &c in cells {
                    seen[c as usize] += 1;
                }
                for (i, &a) in cells.iter().enumerate() {
                    for &b in &cells[i + 1..] {
                        assert!(torus_dist(a as usize, b as usize, gx, gy) >= S, "{gx}x{gy}: cells {a} and {b} share a colour");
                    }
                }
            }
            assert!(seen.iter().all(|&n| n == 1), "{gx}x{gy}: not every cell coloured once");
        }
    }

    const SEED: &str = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB";

    /// A 64x51 world (12 colours, one of them from the extra column, each with more than
    /// MIN_PAR_CELLS cells so that phases are split) seeded with a block of replicators.
    fn conf(extra: &str) -> String {
        let mut t = format!("GRIDX 64\nGRIDY 51\nMUTATE 0.002\nRANDSEED 11\nDECAY 0.001\nPHASED 1\n{extra}\nAGENT {SEED}\n");
        for y in 10..35 {
            for x in 15..45 {
                if (x * 7 + y * 3) % 4 != 0 {
                    t += &format!("GRIDPOS {x} {y}\n");
                }
            }
        }
        t
    }

    fn world(extra: &str, rec: &mut Rec) -> World {
        World::new(&Config::parse(&conf(extra)).unwrap(), rec).unwrap()
    }

    /// The state that output files and checkpoints are made from.
    fn state(w: &World) -> String {
        let mut s = format!("{} {:?} {} {} {:?}\n", w.step, w.rng.s, w.next_species, w.mols.len(), w.free_slots);
        for (i, m) in w.mols.iter().enumerate().filter(|(_, m)| m.alive) {
            s += &format!("{i} {} {} {} {:?} {:?} {:x} {} {}\n", m.x, m.y, m.species, m.strand.raw(), m.bond, m.energy.to_bits(), m.made, m.copied);
        }
        s += &format!("{:?}\n", w.cell_energy.iter().map(|e| e.to_bits()).collect::<Vec<_>>());
        let e = &w.e_stats;
        s += &format!("{:?}\n", [e.heat_decay, e.heat_lost, e.heat_lysis, e.heat_copy, e.heat_cap, e.heat_step, e.spent_mol, e.spent_cell].map(f64::to_bits));
        let mut sp: Vec<_> = e.sp.iter().map(|(k, v)| (*k, v.0.to_bits(), v.1.to_bits(), v.2)).collect();
        sp.sort();
        let mut lives: Vec<_> = w.lives.iter().map(|(k, v)| (*k, v.died, v.life_sum, v.made_sum, v.copied_sum)).collect();
        lives.sort();
        s + &format!("{sp:?}\n{lives:?}\n{:?}\n", w.stats)
    }

    const OPTIONS: [&str; 6] = [
        "",
        "CELL_ENERGY 1\nLYSIS 2\nE_INFLUX 0.015\nE_STEP 0.02\nOFFSPRINGLOG 1",
        "CELL_ENERGY 1\nLYSIS 1\nE_INIT 20\nDECAY_INDEPENDENT 1",
        "PARASITEFREE 2\nPFPROB 0.5\nCOMPAT_PARTNER 1\nENCOUNTER_TURN 1\nCOMPAT_DELETION 1",
        "STRANDCOPY 1\nRATE_MIN 0.3\nDECAY_CHEM 2",
        "PARASITEFREE 1\nBINDLEN 4\nOFFSPRINGLOG 1",
    ];

    #[test]
    fn same_result_for_any_number_of_threads() {
        // the 9 regular colours are split across threads; the extra column's 3 run on one
        assert_eq!(Colouring::new(64, 51).cells.iter().filter(|c| c.len() >= MIN_PAR_CELLS).count(), 9);
        for extra in OPTIONS {
            let mut runs = Vec::new();
            for threads in [1, 2, 3, 8] {
                let mut rec = Rec::default();
                let mut w = world(&format!("{extra}\nTHREADS {threads}"), &mut rec);
                for _ in 0..400 {
                    w.step(&mut rec);
                }
                assert!(w.count() > 0, "{extra}: died out, so the test covers little");
                runs.push((threads, state(&w), rec));
            }
            for r in &runs[1..] {
                assert!(r.1 == runs[0].1, "{extra}: THREADS {} differs from THREADS 1", r.0);
                assert!(r.2 == runs[0].2, "{extra}: THREADS {}: observer calls differ", r.0);
            }
            assert!(runs[0].2.products.len() > 100, "{extra}: few products ({})", runs[0].2.products.len());
        }
    }

    #[test]
    fn each_molecule_acts_at_most_once_per_step() {
        for extra in OPTIONS {
            let mut w = world(&format!("{extra}\nTHREADS 4"), &mut Rec::default());
            for _ in 0..300 {
                let pairs_before: Vec<(usize, usize)> =
                    (0..w.mols.len()).filter_map(|i| match w.mols[i].bond { Bond::Active { partner, .. } if w.mols[i].alive => Some((i, partner)), _ => None }).collect();
                w.step(&mut Nop);
                let mut seen = vec![0u32; w.mols.len()];
                for &i in &w.act_log {
                    seen[i] += 1;
                }
                assert!(seen.iter().all(|&n| n <= 1), "{extra}: a molecule acted twice in step {}", w.step);
                for (a, p) in pairs_before {
                    assert_eq!(seen[a], seen[p], "{extra}: pair {a}-{p} did not act as one");
                    assert!(seen[a] <= 1);
                }
                // everything alive has had its turn (products are marked as having had it)
                let turn = &w.phase.as_ref().unwrap().turn;
                for (i, m) in w.mols.iter().enumerate() {
                    if m.alive {
                        assert_eq!(turn[w.cell(m.x, m.y)], w.step, "{extra}: molecule {i} missed its turn");
                    }
                }
            }
        }
    }

    #[test]
    fn seed_molecules_skip_step_one() {
        // as in the default update, molecules placed at the start have had step 1's turn
        for phased in ["PHASED 0", "PHASED 1\nTHREADS 2"] {
            let mut w = world(phased, &mut Rec::default());
            w.step(&mut Nop);
            assert!(w.act_log.is_empty(), "{phased}: {} molecules acted in step 1", w.act_log.len());
            w.step(&mut Nop);
            assert!(!w.act_log.is_empty(), "{phased}: nothing acted in step 2");
        }
    }

    #[test]
    fn energy_ledger_closes_every_step() {
        for extra in ["CELL_ENERGY 1\nLYSIS 2\nE_INFLUX 0.015\nE_INIT 20", "CELL_ENERGY 1\nLYSIS 1\nE_INFLUX 0.005\nE_STEP 0.05\nE_INIT 10\nTHREADS 4"] {
            let mut w = world(extra, &mut Rec::default());
            let e0 = w.total_energy();
            for _ in 0..1500 {
                w.step(&mut Nop);
                let s = &w.e_stats;
                let heat = s.heat_decay + s.heat_lost + s.heat_lysis + s.heat_copy + s.heat_cap + s.heat_step;
                let want = e0 + s.influx - heat;
                let got = w.total_energy();
                assert!((got - want).abs() < 1e-6 * e0, "{extra}: step {}: total {got} vs ledger {want}", w.step);
                assert!(w.cell_energy.iter().all(|&e| e >= -1e-9) && w.mols.iter().all(|m| m.energy >= -1e-9));
            }
            assert!(w.e_stats.copies_paid > 0, "{extra}: no copies paid");
        }
    }

    #[test]
    fn resume_continues_exactly() {
        use crate::output::write_checkpoint;
        let dir = std::env::temp_dir().join(format!("smol_phased_resume_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let text = conf("CELL_ENERGY 1\nLYSIS 2\nE_INFLUX 0.015\nTHREADS 3");
        let cfg = Config::parse(&text).unwrap();
        let mut a = World::new(&cfg, &mut Nop).unwrap();
        for _ in 0..200 {
            a.step(&mut Nop);
        }
        let name = write_checkpoint(&dir, &a, &text).unwrap();
        let mut gz = String::new();
        use std::io::Read;
        flate2::read::GzDecoder::new(std::fs::File::open(dir.join(&name)).unwrap()).read_to_string(&mut gz).unwrap();
        let mut b = World::restore(&cfg, &gz).unwrap();
        for (k, id) in a.species.iter() {
            b.species.insert(*k, *id);
        }
        for _ in 0..300 {
            a.step(&mut Nop);
            b.step(&mut Nop);
        }
        let _ = std::fs::remove_dir_all(&dir);
        // born, made, copied and the OFFSPRINGLOG totals restart on resume; compare the rest
        let strip = |w: &World| w.mols.iter().filter(|m| m.alive).map(|m| (m.x, m.y, m.species, m.strand.raw().to_vec(), format!("{:?}", m.bond), m.energy.to_bits())).collect::<Vec<_>>();
        assert_eq!(a.rng.s, b.rng.s);
        assert!(strip(&a) == strip(&b), "resumed world diverged");
        assert_eq!(a.cell_energy.iter().map(|e| e.to_bits()).collect::<Vec<_>>(), b.cell_energy.iter().map(|e| e.to_bits()).collect::<Vec<_>>());
    }

    #[test]
    fn restore_rejects_inconsistent_checkpoints() {
        use crate::output::write_checkpoint;
        let dir = std::env::temp_dir().join(format!("smol_phased_bad_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let text = conf("THREADS 2");
        let cfg = Config::parse(&text).unwrap();
        let mut w = World::new(&cfg, &mut Nop).unwrap();
        for _ in 0..150 {
            w.step(&mut Nop);
        }
        let name = write_checkpoint(&dir, &w, &text).unwrap();
        let mut gz = String::new();
        use std::io::Read;
        flate2::read::GzDecoder::new(std::fs::File::open(dir.join(&name)).unwrap()).read_to_string(&mut gz).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        assert!(World::restore(&cfg, &gz).is_ok(), "a good checkpoint was rejected");
        // the first active molecule's line: "idx x y species seq A partner ..."
        let lines: Vec<&str> = gz.lines().collect();
        let k = lines.iter().position(|l| l.split_whitespace().nth(5) == Some("A")).expect("no bound pair");
        let edit = |f: &dyn Fn(&mut Vec<String>)| {
            let mut v: Vec<String> = lines[k].split_whitespace().map(String::from).collect();
            f(&mut v);
            let mut t: Vec<String> = lines.iter().map(|l| l.to_string()).collect();
            t[k] = v.join(" ");
            t.join("\n")
        };
        let me: usize = lines[k].split_whitespace().next().unwrap().parse().unwrap();
        let partner: usize = lines[k].split_whitespace().nth(6).unwrap().parse().unwrap();
        let other = (0..w.mols.len()).find(|&i| w.mols[i].alive && i != me && i != partner && w.mols[i].bond == Bond::Free).unwrap();
        let bad = [
            ("partner out of range", edit(&|v| v[6] = "99999999".into())),
            ("partner not reciprocal", edit(&|v| v[6] = other.to_string())),
            ("cell outside the grid", edit(&|v| v[1] = "500".into())),
            ("two molecules in one cell", edit(&|v| {
                let (x, y) = (w.mols[other].x, w.mols[other].y);
                v[1] = x.to_string();
                v[2] = y.to_string();
            })),
        ];
        for (what, t) in &bad {
            assert!(World::restore(&cfg, t).is_err(), "accepted a checkpoint with {what}");
        }
        // a non-neighbour pair is rejected under PHASED (the parallel sweep relies on it)
        let mut w2 = World::restore(&cfg, &gz).unwrap();
        let (mx, my) = (w2.mols[me].x, w2.mols[me].y);
        let far = (0..w2.gx * w2.gy).map(|c| (c % w2.gx, c / w2.gx)).find(|&(x, y)| {
            w2.grid[w2.cell(x, y)] == 0 && x.abs_diff(mx).min(w2.gx - x.abs_diff(mx)).max(y.abs_diff(my).min(w2.gy - y.abs_diff(my))) > 1
        }).unwrap();
        let c0 = w2.cell(mx, my);
        let c1 = w2.cell(far.0, far.1);
        w2.grid[c0] = 0;
        w2.grid[c1] = me as u32 + 1;
        w2.mols[me].x = far.0;
        w2.mols[me].y = far.1;
        assert!(w2.validate().is_err(), "a pair that is not neighbours passed validation");
    }

    #[test]
    fn world_rejects_unsupported_options_from_a_hand_built_config() {
        for set in [|c: &mut Config| c.vertical = true, |c: &mut Config| c.displace = true, |c: &mut Config| c.twosided = true, |c: &mut Config| c.depth = 2] {
            let mut cfg = Config::parse("MUTATE 0\nPHASED 1\n").unwrap();
            set(&mut cfg);
            assert!(World::new(&cfg, &mut Nop).is_err(), "a phased world was built with an unsupported option");
        }
    }

    #[test]
    fn rejected_options() {
        for k in ["TWOSIDED 1", "DISPLACE 1", "VERTICAL 1", "DEPTH 2", "TRACESEQ ABC"] {
            assert!(Config::parse(&format!("MUTATE 0\nPHASED 1\n{k}\n")).is_err(), "{k} accepted with PHASED");
            assert!(Config::parse(&format!("MUTATE 0\nPHASED 0\n{k}\n")).is_ok(), "{k} rejected without PHASED");
        }
    }
}
