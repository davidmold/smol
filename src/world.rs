//! The world: grid, molecules, binding, the timestep (spec: The world, Binding, One timestep).

use crate::align::{bind_prob_rule, Aligner};
use crate::config::Config;
use crate::reaction::{clamp_ptrs, exec_bits, exec_code, exec_step, ChemParams, Ctx, Outcome, Pointers, Strand};
use crate::rng::{Rng, Xoshiro};
use crate::symbols::{complement, Table};
use crate::FastMap;
use std::collections::HashMap;

mod phased;

/// Event counters, reset by whoever reads them.
#[derive(Clone, Debug, Default)]
pub struct Stats {
    /// DISTURB: molecules removed
    pub disturbed: u64,
    pub encounters: u64,
    pub binds: u64,
    pub kin_binds: u64,
    pub ended: u64,
    pub products: u64,
    pub pair_decays: u64,
    pub displacements: u64,
    /// displacements after which a strand differed from its state at bind time
    pub disp_damaged: u64,
    /// products made by the passive side (TWOSIDED)
    pub pas_products: u64,
    /// reactions ended by the passive side (TWOSIDED)
    pub pas_ended: u64,
    /// STRANDCOPY: unfinished nascent strands released when a reaction ended
    pub unfinished: u64,
    /// DAMAGE: symbols hit
    pub damage_hits: u64,
    pub instr: u64,
    /// PARASITEFREE: products discarded because they cannot copy themselves
    pub blocked: u64,
    /// PARASITEFREE 2 with PFPROB < 1: exact copies of non-self-copiers let through
    pub pf_passed: u64,
}

impl Stats {
    /// Add another set of counters (PHASED: per-thread counters after each phase).
    pub fn add(&mut self, o: &Stats) {
        self.disturbed += o.disturbed;
        self.encounters += o.encounters;
        self.binds += o.binds;
        self.kin_binds += o.kin_binds;
        self.ended += o.ended;
        self.products += o.products;
        self.pair_decays += o.pair_decays;
        self.displacements += o.displacements;
        self.disp_damaged += o.disp_damaged;
        self.pas_products += o.pas_products;
        self.pas_ended += o.pas_ended;
        self.unfinished += o.unfinished;
        self.damage_hits += o.damage_hits;
        self.instr += o.instr;
        self.blocked += o.blocked;
        self.pf_passed += o.pf_passed;
    }
}

/// CELL_ENERGY: what an instruction must pay (see World::energy_pre).
#[derive(Clone, Copy, Debug, PartialEq)]
enum EPre {
    /// nothing to pay
    Skip,
    /// cannot pay: the instruction does not run
    Stall,
    /// E_STEP only
    Step,
    /// E_STEP and a copy; the pair's total string length before it
    Copy(usize),
}

/// CELL_ENERGY: energy flows since the output layer last drained them (energy.tsv).
/// Ledger: change in total_energy() = influx - (all heat terms).
#[derive(Clone, Debug, Default)]
pub struct EnergyStats {
    pub influx: f64,
    /// lost when molecules are removed (1 - E_RETURN per symbol)
    pub heat_decay: f64,
    /// lost when products found no room (or were blocked)
    pub heat_lost: f64,
    /// lost in lysis (1 - E_LYSIS)
    pub heat_lysis: f64,
    /// copy charges not turned into string length (overwrites, deletions, hidden symbols)
    pub heat_copy: f64,
    /// overflow past E_MAX / E_MOL_MAX
    pub heat_cap: f64,
    /// E_STEP: charged per executed instruction
    pub heat_step: f64,
    pub spent_mol: f64,
    pub spent_cell: f64,
    pub copies_paid: u64,
    pub stalls: u64,
    pub lysis_events: u64,
    /// LYSIS 2: partner cuts released as products because something had been written onto the partner
    pub lysis_released: u64,
    pub lysed_syms: u64,
    /// executing species -> (spent from tank, spent from cell, symbols lysed)
    pub sp: FastMap<u32, (f64, f64, u64)>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Bond {
    Free,
    /// The executing molecule: its partner, pointers, and both species at binding time.
    /// p0: binding probability when the bond formed; copied: `=` instructions run since.
    /// orig: how much of each string (active, passive) is still material it had when the bond
    /// formed (LYSIS 2; kept, and checkpointed, only when CELL_ENERGY is on).
    /// ext: TWOSIDED / STRANDCOPY state, present exactly when either is on (kept out of line so
    /// that a molecule stays small).
    /// xm: EXECLOG, the side bits (reaction::exec_bits) of the `=` run since binding or since the
    /// reaction's last product (always 0 when EXECLOG is off; checkpointed when it is on).
    Active { partner: usize, ptr: Pointers, sp_act: u32, sp_pas: u32, p0: f32, copied: u32, orig: [u32; 2], ext: Option<Box<BondExt>>, xm: u8 },
    Passive { partner: usize },
}

/// A bond's TWOSIDED / STRANDCOPY state. pptr: the passive's own pointers when reactions are
/// two-sided. nas, pnas: the active's and passive's nascent strands (STRANDCOPY).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct BondExt {
    pub pptr: Option<Pointers>,
    pub nas: Vec<u8>,
    pub pnas: Vec<u8>,
}

impl Bond {
    /// The active's TWOSIDED / STRANDCOPY state (present when either is on).
    pub fn ext(&self) -> Option<&BondExt> {
        match self {
            Bond::Active { ext, .. } => ext.as_deref(),
            _ => None,
        }
    }
    fn ext_mut(&mut self) -> &mut BondExt {
        match self {
            Bond::Active { ext: Some(e), .. } => e,
            _ => unreachable!("no TWOSIDED / STRANDCOPY state on this bond"),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Mol {
    pub strand: Strand,
    pub x: usize,
    pub y: usize,
    pub species: u32,
    pub bond: Bond,
    pub alive: bool,
    /// OFFSPRINGLOG bookkeeping (not checkpointed; reset on resume): step placed, placed
    /// products this molecule made while executing, placed exact copies of this molecule.
    pub born: u64,
    pub made: u32,
    pub copied: u32,
    /// TRACESEQ lineage tag (not checkpointed) and the step of the current bind (for the trace)
    pub tag: bool,
    pub bound_at: u64,
    /// CELL_ENERGY: private energy tank (checkpointed when CELL_ENERGY is on)
    pub energy: f64,
    /// B2b knockout filler: a fixed weight for V_DECAY_CHEM in place of its strand's (checkpointed
    /// as w=<f32 bits> when set; `replace_with`)
    pub wover: Option<f32>,
}

/// B2b knockout filler weight (`World::replace_with`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FillerWeight {
    /// no override (the filler's own strand weight)
    None,
    Fixed(f32),
    /// the weight of the molecule it replaces
    Keep,
}

/// TRACESEQ: event log for one introduced sequence and its descendants (trace.tsv).
#[derive(Clone, Debug, Default)]
pub struct Trace {
    pub seq: Vec<u8>,
    pub max: usize,
    pub n: usize,
    pub buf: Vec<String>,
}

/// Edit distance (for assigning a mutated product to the nearer parent; used only in the trace).
fn edit_distance(a: &[u8], b: &[u8]) -> usize {
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut cur = vec![0; b.len() + 1];
    for i in 1..=a.len() {
        cur[0] = i;
        for j in 1..=b.len() {
            cur[j] = (prev[j] + 1).min(cur[j - 1] + 1).min(prev[j - 1] + (a[i - 1] != b[j - 1]) as usize);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

/// OFFSPRINGLOG: per-species totals over molecules that died in the current window.
#[derive(Clone, Debug, Default)]
pub struct LifeAgg {
    pub died: u64,
    pub life_sum: u64,
    pub made_any: u64,
    pub made_sum: u64,
    pub copied_any: u64,
    pub copied_sum: u64,
}

/// What happened during a step that the output layer needs to know about.
pub trait Observer {
    fn new_species(&mut self, id: u32, born: u64, pa: i64, pp: i64, seq: &[u8]);
    /// placed: false when there was no room and the product was lost
    fn product(&mut self, sp_act: u32, sp_pas: u32, sp_prod: u32, placed: bool);
    /// EXECLOG: the same product with its execution code (reaction::exec_code); called right
    /// after `product`, only when EXECLOG is on
    fn exec_product(&mut self, _sp_act: u32, _sp_pas: u32, _sp_prod: u32, _placed: bool, _code: u8) {}
}

pub struct World {
    // The grid, the molecules, the free list, cell energy and the dimensions are crate-private:
    // PHASED's parallel sweep relies on their consistency (see world/phased.rs). Read them
    // through the accessors below.
    /// storage width: slice width * depth
    pub(crate) gx: usize,
    pub(crate) gy: usize,
    /// slice width and number of slices (DEPTH)
    pub(crate) sx: usize,
    pub(crate) gz: usize,
    /// cell -> molecule index + 1, 0 for empty
    pub(crate) grid: Vec<u32>,
    pub(crate) mols: Vec<Mol>,
    pub(crate) free_slots: Vec<usize>,
    /// sequence -> species id, keyed by a 128-bit hash of the sequence (memory)
    pub species: FastMap<u128, u32>,
    /// SPECIESFORGET: next_species at the previous forget sweep
    pub forget_cutoff: u32,
    pub next_species: u32,
    pub step: u64,
    pub rng: Xoshiro,
    pub(crate) decay: f64,
    pub(crate) damage: f64,
    pub(crate) damage_shield_bound: bool,
    pub(crate) rate_min: f64,
    pub(crate) rate_max: f64,
    pub(crate) vertical: bool,
    pub(crate) shade: f64,
    /// DECAY_CHEM weights, None when off
    pub(crate) dweights: Option<[f64; 256]>,
    /// B2b V_DECAY_CHEM: the symbol weight table of vesicle durability (None when off)
    pub(crate) vweights: Option<[f64; 256]>,
    pub(crate) bindlen: usize,
    pub(crate) bind_t: f64,
    pub(crate) compat_partner: bool,
    pub(crate) decay_independent: bool,
    pub(crate) encounter_turn: bool,
    pub(crate) displace: bool,
    pub(crate) displace_k: f64,
    pub(crate) displace_rate: f64,
    pub(crate) displace_restore: bool,
    pub(crate) twosided: bool,
    pub(crate) strandcopy: bool,
    pub(crate) offspring_log: bool,
    /// EXECLOG: report each product's execution code (`xcode`: that of the product being placed)
    pub(crate) exec_log: bool,
    pub(crate) xcode: u8,
    /// DISTURB (see config.rs): every, until, size, mode, seed
    pub(crate) disturb: (u64, u64, usize, u32, u64),
    /// OFFSPRINGLOG: deaths in the current window, by species; drained by the output layer
    pub lives: FastMap<u32, LifeAgg>,
    /// TRACESEQ event log, None when off
    pub trace: Option<Trace>,
    /// strands of each active and its passive at bind time (DISPLACE only; checkpointed as DSNAP
    /// for the actives bound now, the only entries a displacement can look up)
    snap: HashMap<usize, (Vec<u8>, Vec<u8>)>,
    /// SPECIESFORGET: the checkpoint records `forget_cutoff` and the kept ids below it
    pub(crate) species_forget: bool,
    /// SPECIESFORGET, from a checkpoint's FORGET line: the registry's ids below `forget_cutoff`
    /// (None: no such line, an old checkpoint). Used by resume to rebuild the registry exactly,
    /// then cleared; kept by a restore-and-rewrite (smol-gpu knockout).
    pub forget_kept: Option<std::collections::HashSet<u32>>,
    pub(crate) chem: ChemParams,
    pub stats: Stats,
    tab: Table,
    al: Aligner,
    /// PARASITEFREE and its cache: sequence -> can copy itself
    parasite_free: u8,
    pf_prob: f64,
    pf_strict: bool,
    selfcopy: HashMap<Vec<u8>, bool>,
    acted: Vec<u64>,
    /// per molecule slot: DEAD, FREE or BOUND, mirroring `alive` and `bond`, so the scans over
    /// every slot and over a molecule's neighbours do not have to touch the molecules
    slot: Vec<u8>,
    order: Vec<usize>,
    comp: Vec<u8>,
    bind_cache: FastMap<(u32, u32), (f32, usize, usize)>,
    products: Vec<Vec<u8>>,
    label: Vec<u8>,
    other: Vec<u8>,
    /// SMOL_CUTLOG (environment variable, a file path): log every `%` that cuts the partner
    /// (Part B gate G0). Diagnostic only: not a config key, not checkpointed, no effect on dynamics.
    cutlog: Option<std::io::BufWriter<std::fs::File>>,
    lysislog: Option<std::io::BufWriter<std::fs::File>>,
    /// CELL_ENERGY / LYSIS (see config.rs)
    pub(crate) energy_on: bool,
    pub(crate) lysis: bool,
    /// 1: every partner cut is dissolved; 2: only cuts of original material (see lyse)
    pub(crate) lysis_mode: u8,
    pub(crate) e_max: f64,
    pub(crate) e_influx: f64,
    pub(crate) e_diffuse: f64,
    pub(crate) e_return: f64,
    pub(crate) e_mol_max: f64,
    pub(crate) e_lysis: f64,
    pub(crate) e_step: f64,
    /// energy per cell (empty when CELL_ENERGY is off)
    pub(crate) cell_energy: Vec<f64>,
    e_buf: Vec<f64>,
    pub e_stats: EnergyStats,
    /// PHASED: colouring, thread pool and per-thread state (None when PHASED is off)
    phase: Option<Box<phased::Phased>>,
    /// tests: every molecule that acted in the last step (both members of a pair), in order
    #[cfg(test)]
    act_log: Vec<usize>,
}

/// 128-bit key for a sequence: two SipHash values (fixed keys, so deterministic).
pub fn seq_key(seq: &[u8]) -> u128 {
    use std::hash::Hasher;
    let mut a = std::collections::hash_map::DefaultHasher::new();
    a.write(seq);
    let mut b = std::collections::hash_map::DefaultHasher::new();
    b.write(&[0xA5, 0x5A, seq.len() as u8]);
    b.write(seq);
    ((a.finish() as u128) << 64) | b.finish() as u128
}

const DEAD: u8 = 0;
const FREE: u8 = 1;
const BOUND: u8 = 2;

impl World {
    pub fn new(cfg: &Config, obs: &mut dyn Observer) -> Result<World, String> {
        // PHASED's parallel sweep needs every action to stay within radius 1 of its anchor and
        // nothing to move; Config::parse rejects the options that break that, and so does this
        // (a Config can be built by hand). They cannot be changed afterwards (crate-private).
        if cfg.phased && (cfg.twosided || cfg.displace || cfg.vertical || cfg.depth > 1) {
            return Err("PHASED is not implemented with TWOSIDED, DISPLACE, VERTICAL or DEPTH > 1".into());
        }
        let mut w = World {
            gx: cfg.gridx * cfg.depth,
            gy: cfg.gridy,
            sx: cfg.gridx,
            gz: cfg.depth,
            grid: vec![0; cfg.gridx * cfg.depth * cfg.gridy],
            mols: Vec::new(),
            free_slots: Vec::new(),
            species: FastMap::default(),
            forget_cutoff: 1,
            next_species: 1,
            step: 0,
            rng: Xoshiro::new(cfg.seed),
            decay: cfg.decay,
            damage: cfg.damage,
            damage_shield_bound: cfg.damage_shield_bound,
            rate_min: cfg.rate_min,
            rate_max: cfg.rate_max,
            vertical: cfg.vertical,
            shade: if cfg.vertical { cfg.shade } else { 0.0 },
            dweights: if cfg.decay_chem > 0.0 { Some(crate::symbols::decay_weights(cfg.decay_chem, cfg.decay_chem_seed)) } else { None },
            vweights: if cfg.vesicles && cfg.v_decay_chem > 0.0 { Some(crate::symbols::decay_weights(cfg.v_decay_chem, cfg.v_decay_chem_seed)) } else { None },
            bindlen: cfg.bindlen,
            bind_t: cfg.bind_t,
            compat_partner: cfg.compat_partner,
            decay_independent: cfg.decay_independent,
            encounter_turn: cfg.encounter_turn,
            displace: cfg.displace,
            displace_k: cfg.displace_k,
            displace_rate: cfg.displace_rate,
            displace_restore: cfg.displace_restore,
            species_forget: cfg.species_forget,
            forget_kept: None,
            twosided: cfg.twosided,
            strandcopy: cfg.strandcopy,
            offspring_log: cfg.offspring_log,
            exec_log: cfg.exec_log,
            xcode: 0,
            disturb: (cfg.disturb_every, cfg.disturb_until, cfg.disturb_size, cfg.disturb_mode, cfg.disturb_seed),
            lives: FastMap::default(),
            trace: None,
            snap: HashMap::new(),
            chem: ChemParams {
                maxl: cfg.maxl,
                mutate: cfg.mutate,
                compat_deletion_skip: cfg.compat_deletion,
                codon: if cfg.translate && cfg.strandcopy { Some(crate::symbols::codon_table(cfg.translate_seed)) } else { None },
                translate_stop: cfg.translate_stop,
                qsearch: cfg.qsearch,
                exact_p1: cfg.exact_p1,
                pin: crate::reaction::pin_sides(cfg.pointers),
                pinned: cfg.pointers != crate::reaction::POINTERS_DEFAULT,
                wend: cfg.pointers_wend,
                fend: cfg.pointers_fend,
                lang: cfg.lang,
            },
            stats: Stats::default(),
            tab: Table::for_lang(&cfg.lang),
            al: Aligner::new(),
            parasite_free: cfg.parasite_free,
            pf_prob: cfg.pf_prob,
            pf_strict: cfg.pf_strict,
            selfcopy: HashMap::new(),
            acted: Vec::new(),
            slot: Vec::new(),
            order: Vec::new(),
            comp: Vec::new(),
            bind_cache: FastMap::default(),
            products: Vec::new(),
            label: Vec::new(),
            other: Vec::new(),
            cutlog: std::env::var("SMOL_CUTLOG").ok().map(|f| {
                use std::io::Write;
                let mut w = std::io::BufWriter::new(std::fs::File::create(f).expect("SMOL_CUTLOG: cannot create file"));
                writeln!(w, "step\tside\tsp_exec\tsp_other\tcut_len\tremain\tcut_is_exec_copy").unwrap();
                w
            }),
            lysislog: std::env::var("SMOL_LYSISLOG").ok().map(|f| {
                use std::io::Write;
                let mut w = std::io::BufWriter::new(std::fs::File::create(f).expect("SMOL_LYSISLOG: cannot create file"));
                writeln!(w, "step\tsp_exec\tsp_cut\tcut_len\tlen_before\tdissolved").unwrap();
                w
            }),
            energy_on: cfg.cell_energy,
            lysis: cfg.lysis_mode > 0,
            lysis_mode: cfg.lysis_mode,
            e_max: cfg.e_max,
            e_influx: cfg.e_influx,
            e_diffuse: cfg.e_diffuse,
            e_return: cfg.e_return,
            e_mol_max: cfg.e_mol_max,
            e_lysis: cfg.e_lysis,
            e_step: cfg.e_step,
            cell_energy: if cfg.cell_energy { vec![cfg.e_init.min(cfg.e_max); cfg.gridx * cfg.depth * cfg.gridy] } else { Vec::new() },
            e_buf: if cfg.cell_energy { vec![0.0; cfg.gridx * cfg.depth * cfg.gridy] } else { Vec::new() },
            e_stats: EnergyStats::default(),
            phase: if cfg.phased { Some(Box::new(phased::Phased::new(cfg.gridx, cfg.gridy, cfg.threads))) } else { None },
            #[cfg(test)]
            act_log: Vec::new(),
        };
        for (seq, x, y) in &cfg.agents {
            if w.grid[w.cell(*x, *y)] != 0 {
                return Err(format!("two molecules at {x} {y}"));
            }
            let sp = w.species_of(seq, -1, -1, obs);
            w.add(Strand::new(seq, cfg.maxl), *x, *y, sp);
        }
        w.sync_turns();
        Ok(w)
    }

    /// Molecule slots (dead ones included; check `alive`).
    pub fn mols(&self) -> &[Mol] {
        &self.mols
    }

    /// Cell -> molecule index + 1, 0 for empty; row-major, `gx()` wide.
    pub fn grid(&self) -> &[u32] {
        &self.grid
    }

    /// The free list (dead slots, reused last-in first-out).
    pub fn free_slots(&self) -> &[usize] {
        &self.free_slots
    }

    pub fn energy_on(&self) -> bool {
        self.energy_on
    }

    /// CELL_ENERGY: energy per cell (empty when off).
    pub fn cell_energy(&self) -> &[f64] {
        &self.cell_energy
    }

    /// DECAY_CHEM weights, None when off.
    pub fn dweights(&self) -> Option<&[f64; 256]> {
        self.dweights.as_ref()
    }

    /// B2b V_DECAY_CHEM: the symbol weight table (None when off).
    pub fn vweights(&self) -> Option<&[f64; 256]> {
        self.vweights.as_ref()
    }

    /// B2b: a sequence's weight, the mean of its symbols' weights in `w` (1 when empty).
    pub fn seq_weight(w: &[f64; 256], s: &[u8]) -> f64 {
        if s.is_empty() {
            1.0
        } else {
            s.iter().map(|&c| w[c as usize]).sum::<f64>() / s.len() as f64
        }
    }

    pub fn gx(&self) -> usize {
        self.gx
    }

    pub fn gy(&self) -> usize {
        self.gy
    }

    /// Check a restored world: every live molecule on its own in-bounds cell and the grid
    /// pointing back at it, bonds between live molecules and reciprocal (and, under PHASED,
    /// between neighbours, as the parallel sweep requires), the free list exactly the dead slots.
    fn validate(&self) -> Result<(), String> {
        let n = self.mols.len();
        for (i, m) in self.mols.iter().enumerate().filter(|(_, m)| m.alive) {
            if m.x >= self.gx || m.y >= self.gy {
                return Err(format!("molecule {i} at ({}, {}) is outside the grid", m.x, m.y));
            }
            if self.grid[self.cell(m.x, m.y)] != i as u32 + 1 {
                return Err(format!("molecule {i} shares its cell ({}, {})", m.x, m.y));
            }
            let (partner, back) = match m.bond {
                Bond::Free => continue,
                Bond::Active { partner, .. } => (partner, Bond::Passive { partner: i }),
                Bond::Passive { partner } => (partner, Bond::Active { partner: i, ptr: Pointers::default(), sp_act: 0, sp_pas: 0, p0: 0.0, copied: 0, orig: [0, 0], ext: None, xm: 0 }),
            };
            if partner >= n || partner == i || !self.mols[partner].alive {
                return Err(format!("molecule {i} is bound to {partner}, which is not a live molecule"));
            }
            let reciprocal = match (&self.mols[partner].bond, &back) {
                (Bond::Passive { partner: p }, Bond::Passive { .. }) | (Bond::Active { partner: p, .. }, Bond::Active { .. }) => *p == i,
                _ => false,
            };
            if !reciprocal {
                return Err(format!("molecules {i} and {partner}: bond is not reciprocal"));
            }
            if self.phase.is_some() {
                let q = &self.mols[partner];
                let d = |a: usize, b: usize, len: usize| a.abs_diff(b).min(len - a.abs_diff(b));
                if d(m.x, q.x, self.gx).max(d(m.y, q.y, self.gy)) > 1 {
                    return Err(format!("PHASED: bound molecules {i} and {partner} are not neighbours"));
                }
            }
        }
        for (c, &g) in self.grid.iter().enumerate() {
            if g != 0 {
                let i = (g - 1) as usize;
                if i >= n || !self.mols[i].alive || self.cell(self.mols[i].x, self.mols[i].y) != c {
                    return Err(format!("grid cell {c} points at molecule {i}, which is not there"));
                }
            }
        }
        let mut seen = vec![false; n];
        for &f in &self.free_slots {
            if f >= n || self.mols[f].alive || std::mem::replace(&mut seen[f], true) {
                return Err(format!("free list entry {f} is not a distinct dead slot"));
            }
        }
        if self.free_slots.len() != self.mols.iter().filter(|m| !m.alive).count() {
            return Err(format!("free list ({}) does not hold every dead slot ({} of {})", self.free_slots.len(), self.mols.iter().filter(|m| !m.alive).count(), n));
        }
        Ok(())
    }

    fn slot_state(m: &Mol) -> u8 {
        if !m.alive { DEAD } else if m.bond == Bond::Free { FREE } else { BOUND }
    }

    #[inline]
    pub fn cell(&self, x: usize, y: usize) -> usize {
        y * self.gx + x
    }

    pub fn count(&self) -> usize {
        self.mols.len() - self.free_slots.len()
    }

    fn add(&mut self, strand: Strand, x: usize, y: usize, species: u32) -> usize {
        let m = Mol { strand, x, y, species, bond: Bond::Free, alive: true, born: self.step, made: 0, copied: 0, tag: false, bound_at: 0, energy: 0.0, wover: None };
        let idx = if let Some(i) = self.free_slots.pop() {
            self.mols[i] = m;
            i
        } else {
            self.mols.push(m);
            self.acted.push(0);
            self.slot.push(DEAD);
            self.mols.len() - 1
        };
        self.slot[idx] = FREE;
        let c = self.cell(x, y);
        self.grid[c] = idx as u32 + 1;
        self.acted[idx] = self.step + 1; // products don't act in the step they're made
        idx
    }

    fn remove(&mut self, idx: usize) {
        if self.trace.is_some() && self.mols[idx].tag {
            let m = &self.mols[idx];
            let l = format!("{}\tdie\t{}\t{}\t{}\t{}\t{}\t{}\t{}", self.step, idx, m.born, m.species,
                            (m.bond != Bond::Free) as u8, self.step.saturating_sub(m.born), m.made, m.copied);
            self.tr(l);
        }
        let (x, y) = (self.mols[idx].x, self.mols[idx].y);
        let c = self.cell(x, y);
        self.grid[c] = 0;
        if self.energy_on {
            let len = self.mols[idx].strand.len() as f64;
            let ret = len * self.e_return + self.mols[idx].energy;
            self.mols[idx].energy = 0.0;
            self.e_stats.heat_decay += len * (1.0 - self.e_return);
            let over = self.add_cell_energy(c, ret);
            self.e_stats.heat_cap += over;
        }
        self.record_death(idx);
        self.mols[idx].alive = false;
        self.mols[idx].bond = Bond::Free;
        self.slot[idx] = DEAD;
        self.free_slots.push(idx);
        if self.vertical {
            // the column above falls by one (reactions in it carry on; bonds are by index)
            let mut yy = y;
            while yy > 0 {
                let above = self.cell(x, yy - 1);
                let g = self.grid[above];
                if g == 0 {
                    break;
                }
                let here = self.cell(x, yy);
                self.grid[here] = g;
                self.grid[above] = 0;
                self.mols[(g - 1) as usize].y = yy;
                yy -= 1;
            }
        }
    }

    /// OFFSPRINGLOG: add a molecule that is being removed to its species' lifetime totals.
    fn record_death(&mut self, idx: usize) {
        if self.offspring_log {
            let m = &self.mols[idx];
            let e = self.lives.entry(m.species).or_default();
            e.died += 1;
            e.life_sum += self.step.saturating_sub(m.born);
            e.made_any += (m.made > 0) as u64;
            e.made_sum += m.made as u64;
            e.copied_any += (m.copied > 0) as u64;
            e.copied_sum += m.copied as u64;
        }
    }

    /// Species id for a sequence, creating it (and reporting it) if new.
    fn species_of(&mut self, seq: &[u8], pa: i64, pp: i64, obs: &mut dyn Observer) -> u32 {
        self.species_of_keyed(seq_key(seq), seq, pa, pp, obs)
    }

    /// `species_of` with the sequence's key already computed.
    fn species_of_keyed(&mut self, k: u128, seq: &[u8], pa: i64, pp: i64, obs: &mut dyn Observer) -> u32 {
        if let Some(&id) = self.species.get(&k) {
            return id;
        }
        let id = self.next_species;
        self.next_species += 1;
        self.species.insert(k, id);
        obs.new_species(id, self.step + 1, pa, pp, seq);
        id
    }

    /// Restore an entry from species.tsv when resuming.
    pub fn known_species(&mut self, id: u32, seq: &[u8]) {
        self.species.insert(seq_key(seq), id);
        if id >= self.next_species {
            self.next_species = id + 1;
        }
    }

    /// SPECIESFORGET sweep: drop sequences that are absent from the world and were
    /// created before the previous sweep. If one arises again it gets a new id.
    /// Returns the number forgotten.
    pub fn forget_species(&mut self) -> usize {
        let live: std::collections::HashSet<u32> = self.mols.iter().filter(|m| m.alive).map(|m| m.species).collect();
        let cutoff = self.forget_cutoff;
        let before = self.species.len();
        self.species.retain(|_, id| *id >= cutoff || live.contains(id));
        self.species.shrink_to_fit();
        self.forget_cutoff = self.next_species;
        before - self.species.len()
    }

    /// SPECIESFORGET resume: which species-log ids the registry holds at the checkpoint (None
    /// with the switch off: all). From the FORGET line: ids >= the cutoff and the listed ones;
    /// an old checkpoint without it: the live species (the previous rule).
    pub fn resume_keep(&self) -> Option<Box<dyn Fn(u32) -> bool>> {
        if !self.species_forget {
            return None;
        }
        let cutoff = self.forget_cutoff;
        Some(match &self.forget_kept {
            Some(k) => {
                let k = k.clone();
                Box::new(move |id| id >= cutoff || k.contains(&id))
            }
            None => {
                let live = self.live_species();
                Box::new(move |id| live.contains(&id))
            }
        })
    }

    /// DISPLACE: the bind-time strands of each pair bound now, by active slot in slot order
    /// (the checkpoint's DSNAP block). Stale entries of ended reactions are left out: a new
    /// bind overwrites them before any displacement could read them.
    pub(crate) fn displace_snaps(&self) -> Vec<(usize, &[u8], &[u8])> {
        let mut v: Vec<(usize, &[u8], &[u8])> = self
            .snap
            .iter()
            .filter(|(&a, _)| self.mols.get(a).is_some_and(|m| m.alive && matches!(m.bond, Bond::Active { .. })))
            .map(|(&a, (sa, sp))| (a, &sa[..], &sp[..]))
            .collect();
        v.sort_unstable_by_key(|e| e.0);
        v
    }

    fn tr(&mut self, line: String) {
        if let Some(t) = &mut self.trace {
            if t.n < t.max {
                t.n += 1;
                t.buf.push(line);
            }
        }
    }

    /// TRACESEQ: tag every molecule now carrying `seq` (call after resume) and log them.
    /// With `at`, only molecules in those cells are tagged (so residents that already carry `seq`
    /// are not mistaken for the newcomers).
    pub fn tag_seq(&mut self, seq: &[u8], max: usize, at: Option<&[(usize, usize)]>) {
        assert!(self.phase.is_none(), "TRACESEQ is not implemented with PHASED");
        self.trace = Some(Trace { seq: seq.to_vec(), max, ..Default::default() });
        let hits: Vec<usize> = (0..self.mols.len())
            .filter(|&i| self.mols[i].alive && self.mols[i].strand.seq() == seq)
            .filter(|&i| at.map_or(true, |c| c.contains(&(self.mols[i].x, self.mols[i].y))))
            .collect();
        for i in hits {
            self.mols[i].tag = true;
            let m = &self.mols[i];
            let l = format!("{}\ttag\t{}\t{}\t{}\t{}\t{}", self.step, i, m.born, m.species, m.x, m.y);
            self.tr(l);
        }
    }

    /// Species ids of the molecules now in the world.
    pub fn live_species(&self) -> std::collections::HashSet<u32> {
        self.mols.iter().filter(|m| m.alive).map(|m| m.species).collect()
    }

    pub fn neighbours(&self, x: usize, y: usize) -> ([(usize, usize); 26], usize) {
        let mut out = [(0, 0); 26];
        let n = self.neighbours_into(x, y, &mut out);
        (out, n)
    }

    /// `neighbours`, written into the caller's array; returns how many.
    #[inline]
    fn neighbours_into(&self, x: usize, y: usize, out: &mut [(usize, usize); 26]) -> usize {
        if self.gz > 1 {
            let (nb, n) = self.neighbours3(x, y);
            *out = nb;
            return n;
        }
        let (gx, gy) = (self.gx, self.gy);
        let mut k = 0;
        for dy in [gy - 1, 0, 1] {
            for dx in [gx - 1, 0, 1] {
                if dx == 0 && dy == 0 {
                    continue;
                }
                out[k] = (wrap(x + dx, gx), wrap(y + dy, gy));
                if self.vertical && ((dy == gy - 1 && y == 0) || (dy == 1 && y + 1 == gy)) {
                    out[k] = (x, y); // no wrap in height: the molecule's own cell stands in
                }
                k += 1;
            }
        }
        8
    }

    /// DEPTH > 1: the 3x3x3 block around (slice, x, y); x wraps within a slice, slices don't
    /// wrap, y wraps unless VERTICAL. Off-grid cells are left out.
    fn neighbours3(&self, xf: usize, y: usize) -> ([(usize, usize); 26], usize) {
        let (sx, gy, gz) = (self.sx, self.gy, self.gz);
        let (z, x) = (xf / sx, xf % sx);
        let mut out = [(0, 0); 26];
        let mut k = 0;
        for dz in [-1i64, 0, 1] {
            let nz = z as i64 + dz;
            if nz < 0 || nz >= gz as i64 {
                continue;
            }
            for dy in [-1i64, 0, 1] {
                let mut ny = y as i64 + dy;
                if ny < 0 || ny >= gy as i64 {
                    if self.vertical {
                        continue;
                    }
                    ny = (ny + gy as i64) % gy as i64;
                }
                for dx in [-1i64, 0, 1] {
                    if dx == 0 && dy == 0 && dz == 0 {
                        continue;
                    }
                    let nx = ((x as i64 + dx + sx as i64) % sx as i64) as usize;
                    out[k] = (nz as usize * sx + nx, ny as usize);
                    k += 1;
                }
            }
        }
        (out, k)
    }

    /// VERTICAL: a cell can hold a molecule if it is on the ground or the cell below is occupied.
    fn supported(&self, x: usize, y: usize) -> bool {
        !self.vertical || y + 1 == self.gy || self.grid[self.cell(x, y + 1)] != 0
    }

    /// The old code's neighbour scan order: x offset outer, y offset inner, -1..=1.
    fn scan_order(&self, x: usize, y: usize) -> [(usize, usize); 8] {
        let (gx, gy) = (self.gx, self.gy);
        let mut out = [(0, 0); 8];
        let mut k = 0;
        for dx in [gx - 1, 0, 1] {
            for dy in [gy - 1, 0, 1] {
                if dx == 0 && dy == 0 {
                    continue;
                }
                out[k] = (wrap(x + dx, gx), wrap(y + dy, gy));
                k += 1;
            }
        }
        out
    }

    /// End a molecule's reaction from its side: it becomes free, and its species is
    /// re-read from its (possibly changed) sequence.
    fn release(&mut self, idx: usize, sp_act: u32, sp_pas: u32, obs: &mut dyn Observer) {
        if self.trace.is_some() && self.mols[idx].tag {
            let m = &self.mols[idx];
            let l = format!("{}\tend\t{}\t{}\t{}\t{}", self.step, idx, m.born, m.species, self.step.saturating_sub(m.bound_at));
            self.tr(l);
        }
        self.mols[idx].bond = Bond::Free;
        self.slot[idx] = FREE;
        if !self.mols[idx].strand.dirty {
            return; // untouched since it bound, when its species matched its sequence
        }
        let known = self.species.get(&seq_key(self.mols[idx].strand.seq())).copied();
        let sp = match known {
            Some(id) => id,
            None => {
                let seq = self.mols[idx].strand.seq().to_vec();
                self.species_of(&seq, sp_act as i64, sp_pas as i64, obs)
            }
        };
        self.mols[idx].species = sp;
    }

    /// PARASITEFREE: can this sequence copy itself? Bound to a copy of itself (the same
    /// active/passive choice and starting pointers as a real bind), mutation off, run to the end
    /// of the reaction (at most 5000 steps); true if an exact copy appears in any of 3 trials
    /// (the soft search and label tests draw random numbers). Cached per sequence.
    fn can_self_copy(&mut self, seq: &[u8]) -> bool {
        if let Some(&b) = self.selfcopy.get(seq) {
            return b;
        }
        let ok = self_copy_probe(seq, &mut self.al, &self.tab, self.bindlen, self.bind_t, &self.chem, self.pf_strict);
        self.selfcopy.insert(seq.to_vec(), ok);
        ok
    }

    /// The PARASITEFREE probe (can_self_copy) for tools: B2a's census uses it as Part B's
    /// "cannot copy itself" test (experiments/b2/B2_PLAN.md).
    pub fn self_copies(&mut self, seq: &[u8]) -> bool {
        self.can_self_copy(seq)
    }

    /// Switch the probe to strict (net gain) or lax for tools (smol-selfcopy --strict). Clears
    /// the cache, which holds results of one mode only.
    pub fn set_selfcopy_strict(&mut self, strict: bool) {
        self.pf_strict = strict;
        self.selfcopy.clear();
    }

    /// near: the molecule that made the product; other: its partner in the reaction.
    fn place_product(&mut self, seq: Vec<u8>, near: usize, other: usize, sp_act: u32, sp_pas: u32, obs: &mut dyn Observer) {
        // PARASITEFREE 1: block every product that cannot copy itself.
        // PARASITEFREE 2: block only exact copies of such molecules (of either reactant), so
        // mutants that cannot copy themselves still appear (mutational stepping stones) but
        // cannot multiply.
        if self.parasite_free != 0 && !self.can_self_copy(&seq) {
            let exact = self.mols[near].strand.seq() == &seq[..]
                || (other != near && self.mols[other].strand.seq() == &seq[..]);
            // PFPROB < 1 (mode 2 only): an exact copy is blocked with that probability. The draw
            // is made only when PFPROB < 1, so PFPROB 1 leaves the random sequence unchanged.
            let block = self.parasite_free == 1
                || (exact && (self.pf_prob >= 1.0 || self.rng.next_f64() < self.pf_prob));
            if block {
                self.stats.blocked += 1;
                self.dissolve_lost(near, seq.len());
                return;
            }
            if exact {
                self.stats.pf_passed += 1;
            }
        }
        let (x, y) = (self.mols[near].x, self.mols[near].y);
        let mut empty = [(0usize, 0usize); 26];
        let mut n = 0;
        let mut nb = [(0, 0); 26];
        let nn = self.neighbours_into(x, y, &mut nb);
        for &(nx, ny) in &nb[..nn] {
            if self.grid[self.cell(nx, ny)] == 0 && self.supported(nx, ny) {
                empty[n] = (nx, ny);
                n += 1;
            }
        }
        let sp = self.species_of(&seq, sp_act as i64, sp_pas as i64, obs);
        obs.product(sp_act, sp_pas, sp, n > 0);
        if self.exec_log {
            obs.exec_product(sp_act, sp_pas, sp, n > 0, self.xcode);
        }
        if n == 0 {
            if self.trace.is_some() && (self.mols[near].tag || (other != near && self.mols[other].tag)) {
                let (m, o) = (&self.mols[near], &self.mols[other]);
                let l = format!("{}\tlost\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", self.step, near, m.born, m.species, m.tag as u8,
                                other, o.born, o.species, o.tag as u8, sp);
                self.tr(l);
            }
            self.dissolve_lost(near, seq.len());
            return; // no room: the product is lost
        }
        if self.offspring_log {
            // an exact copy is credited once: to the partner (the template) if it matches,
            // otherwise to the maker
            self.mols[near].made += 1;
            if other != near && self.mols[other].alive && self.mols[other].strand.seq() == &seq[..] {
                self.mols[other].copied += 1;
            } else if self.mols[near].strand.seq() == &seq[..] {
                self.mols[near].copied += 1;
            }
        }
        let (px, py) = empty[self.rng.below(n)];
        let maxl = self.chem.maxl;
        let traced = self.trace.is_some() && (self.mols[near].tag || (other != near && self.mols[other].tag));
        let (exact, tagged) = if traced {
            let (sm, so) = (self.mols[near].strand.seq().to_vec(), self.mols[other].strand.seq().to_vec());
            let (tm, to) = (self.mols[near].tag, other != near && self.mols[other].tag);
            // exact copy: compare species as at the bind (the strands may have been edited since)
            if other != near && (sp == self.mols[other].species || so == seq) {
                ('P', to)
            } else if sp == self.mols[near].species || sm == seq {
                ('M', tm)
            } else {
                // a mutated or partial product: it descends from whichever parent it is closer to
                let (dm, dp) = (edit_distance(&seq, &sm), if other != near { edit_distance(&seq, &so) } else { usize::MAX });
                ('-', if dp < dm { to } else { tm })
            }
        } else {
            ('-', false)
        };
        let ni = self.add(Strand::new(&seq, maxl), px, py, sp);
        if traced {
            self.mols[ni].tag = tagged;
            let (m, o) = (&self.mols[near], &self.mols[other]);
            let l = format!("{}\tprod\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", self.step, near, m.born, m.species, m.tag as u8,
                            other, o.born, o.species, o.tag as u8, sp, exact, tagged as u8, ni);
            self.tr(l);
        }
    }

    fn pair_of(&self, idx: usize) -> Option<(usize, usize)> {
        match self.mols[idx].bond {
            Bond::Free => None,
            Bond::Active { partner, .. } => Some((idx, partner)),
            Bond::Passive { partner } => Some((partner, idx)),
        }
    }

    /// DISTURB: remove every molecule in the chosen cells; a removed molecule's partner (if it
    /// survives) is freed, as when one member of a pair decays under DECAY_INDEPENDENT.
    /// Returns the number of molecules removed.
    fn disturb_now(&mut self, now: u64, obs: &mut dyn Observer) -> usize {
        let (_, _, size, mode, seed) = self.disturb;
        let mut r = Xoshiro::new(seed ^ now.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let (gx, gy) = (self.gx, self.gy);
        let mut cells: Vec<(usize, usize)> = Vec::with_capacity(size * size);
        if mode == 2 {
            let mut seen = std::collections::HashSet::new();
            while cells.len() < (size * size).min(gx * gy) {
                let c = (r.below(gx), r.below(gy));
                if seen.insert(c) {
                    cells.push(c);
                }
            }
        } else {
            let (x0, y0) = (r.below(gx), r.below(gy));
            for i in 0..size {
                for j in 0..size {
                    cells.push(((x0 + i) % gx, (y0 + j) % gy));
                }
            }
        }
        let mut n = 0;
        for (x, y) in cells {
            let g = self.grid[self.cell(x, y)];
            if g == 0 {
                continue;
            }
            let idx = (g - 1) as usize;
            if !self.mols[idx].alive {
                continue;
            }
            let pair = self.pair_of(idx);
            self.remove(idx);
            n += 1;
            if let Some((a, p)) = pair {
                let other = if a == idx { p } else { a };
                if self.mols[other].alive {
                    let (sa, sp) = match self.mols[a].bond.clone() {
                        Bond::Active { sp_act, sp_pas, .. } => (sp_act, sp_pas),
                        _ => (self.mols[a].species, self.mols[p].species),
                    };
                    self.release(other, sa, sp, obs);
                }
            }
        }
        n
    }

    /// Knockout (B2a Stage 1, experiments/b2/B2_PLAN.md): remove the molecules in these cells. A
    /// removed molecule's partner, if it is not removed too, is freed with its bond's species,
    /// as when one member of a pair decays under DECAY_INDEPENDENT (its species re-read from its
    /// possibly changed sequence). Empty cells are skipped. Returns the number removed.
    pub fn knock_out(&mut self, cells: &[usize], obs: &mut dyn Observer) -> usize {
        let idxs: Vec<usize> = cells.iter().filter(|&&c| self.grid[c] != 0).map(|&c| (self.grid[c] - 1) as usize).collect();
        let gone: std::collections::HashSet<usize> = idxs.iter().copied().collect();
        let mut n = 0;
        for &idx in &idxs {
            if !self.mols[idx].alive {
                continue;
            }
            let freed = match self.pair_of(idx) {
                Some((a, p)) => {
                    let other = if a == idx { p } else { a };
                    let (sa, sp) = match &self.mols[a].bond {
                        Bond::Active { sp_act, sp_pas, .. } => (*sp_act, *sp_pas),
                        _ => unreachable!("pair_of: the first is active"),
                    };
                    (!gone.contains(&other)).then_some((other, sa, sp))
                }
                None => None,
            };
            // both members of a removed pair: clear the bond first, so neither is freed
            if let Some((a, p)) = self.pair_of(idx) {
                if gone.contains(&a) && gone.contains(&p) {
                    self.mols[a].bond = Bond::Free;
                    self.mols[p].bond = Bond::Free;
                }
            }
            self.remove(idx);
            n += 1;
            if let Some((other, sa, sp)) = freed {
                self.release(other, sa, sp, obs);
            }
        }
        n
    }

    /// Knockout with filler (B2a, experiments/b2/B2_PLAN.md protocol v4): knock out the molecules
    /// in these cells (`knock_out`: partners freed), then put a free molecule `filler` in each
    /// cell that held one, so the cell count is unchanged. The filler's species is looked up
    /// (or created) as for any sequence. Returns the number replaced.
    ///
    /// B2b (docs/b2b_durability.md section 2): `weight` gives each filler a weight override for
    /// V_DECAY_CHEM: Fixed(W), or Keep (the weight of the molecule it replaces: its override if
    /// it has one, else its strand's weight in the V_DECAY_CHEM table, which must be on).
    pub fn replace_with(&mut self, cells: &[usize], filler: &[u8], weight: FillerWeight, obs: &mut dyn Observer) -> Result<usize, String> {
        let held: Vec<usize> = cells.iter().copied().filter(|&c| self.grid[c] != 0).collect();
        let mut ws = Vec::with_capacity(held.len());
        for &c in &held {
            let m = &self.mols[(self.grid[c] - 1) as usize];
            ws.push(match weight {
                FillerWeight::None => None,
                FillerWeight::Fixed(w) => Some(w),
                FillerWeight::Keep => Some(match m.wover {
                    Some(w) => w,
                    None => Self::seq_weight(self.vweights.as_ref().ok_or("--filler-weight keep needs V_DECAY_CHEM > 0")?, m.strand.seq()) as f32,
                }),
            });
        }
        let n = self.knock_out(&held, obs);
        let maxl = self.chem.maxl;
        let sp = self.species_of(filler, -1, -1, obs);
        for (&c, wv) in held.iter().zip(ws) {
            let (x, y) = (c % self.gx, c / self.gx);
            let i = self.add(Strand::new(filler, maxl), x, y, sp);
            self.mols[i].wover = wv;
        }
        Ok(n)
    }

    pub fn step(&mut self, obs: &mut dyn Observer) {
        let now = self.step + 1;
        if self.energy_on {
            self.energy_influx();
        }
        let (de, du, ..) = self.disturb;
        if de > 0 && now % de == 0 && (du == 0 || now <= du) {
            let n = self.disturb_now(now, obs);
            self.stats.disturbed += n as u64;
        }
        debug_assert!(self.mols.iter().zip(&self.slot).all(|(m, &s)| s == Self::slot_state(m)), "slot states out of step");
        #[cfg(test)]
        self.act_log.clear();
        if self.phase.is_some() {
            assert!(!self.twosided && !self.displace && !self.vertical && self.gz == 1 && self.trace.is_none(), "PHASED with an unsupported option");
            self.phased_sweep(now, obs);
        } else {
            self.sweep(now, obs);
        }
        if self.damage > 0.0 {
            self.apply_damage(obs);
        }
        self.step = now;
    }

    /// The default update: every molecule in a fresh random order, one at a time.
    fn sweep(&mut self, now: u64, obs: &mut dyn Observer) {
        self.order.clear();
        for (i, &s) in self.slot.iter().enumerate() {
            if s != DEAD {
                self.order.push(i);
            }
        }
        // Fisher-Yates
        for i in (1..self.order.len()).rev() {
            let j = self.rng.below(i + 1);
            self.order.swap(i, j);
        }
        let order = std::mem::take(&mut self.order);
        for (k, &idx) in order.iter().enumerate() {
            // Molecules are visited in random order, so most visits would wait on memory.
            // Ask for the ones coming up: first the molecule, then (once it has arrived) its
            // string and its partner, then the partner's string.
            if let Some(&i) = order.get(k + 3 * AHEAD) {
                prefetch_mol(&self.mols[i]);
            }
            if let Some(&i) = order.get(k + 2 * AHEAD) {
                let m = &self.mols[i];
                prefetch_str(&m.strand);
                if let Bond::Active { partner, .. } | Bond::Passive { partner } = m.bond {
                    prefetch_mol(&self.mols[partner]);
                }
            }
            if let Some(&i) = order.get(k + AHEAD) {
                if let Bond::Active { partner, .. } | Bond::Passive { partner } = self.mols[i].bond {
                    prefetch_str(&self.mols[partner].strand);
                }
            }
            if self.slot[idx] == DEAD || self.acted[idx] >= now {
                continue;
            }
            self.acted[idx] = now;
            #[cfg(test)]
            self.act_log.push(idx);
            match self.pair_of(idx) {
                Some((a, p)) => {
                    #[cfg(test)]
                    self.act_log.push(if idx == a { p } else { a });
                    self.act_pair(idx, a, p, now, obs)
                }
                None => self.act_free(idx, now, obs),
            }
        }
        self.order = order;
    }

    /// DAMAGE: after every molecule has acted, each is hit with probability
    /// 1 - (1 - damage)^len; a hit replaces one random symbol with a random symbol. A free
    /// molecule's species is re-read at once (the binding cache relies on it); a bound one's is
    /// re-read when its reaction ends, as for any change made during a reaction.
    fn apply_damage(&mut self, obs: &mut dyn Observer) {
        for idx in 0..self.mols.len() {
            if !self.mols[idx].alive || (self.damage_shield_bound && self.mols[idx].bond != Bond::Free) {
                continue;
            }
            let len = self.mols[idx].strand.len();
            if len == 0 {
                continue;
            }
            let p = 1.0 - (1.0 - self.damage).powi(len as i32);
            if self.rng.next_f64() >= p {
                continue;
            }
            let at = self.rng.below(len);
            // the language's alphabet (classic: the 33 in KEY order, as before)
            let k = self.rng.below(self.tab.n);
            self.mols[idx].strand.put(at, self.tab.key[k]);
            self.stats.damage_hits += 1;
            if self.mols[idx].bond == Bond::Free {
                let seq = self.mols[idx].strand.seq().to_vec();
                let old = self.mols[idx].species as i64;
                let sp = self.species_of(&seq, old, -1, obs);
                self.mols[idx].species = sp;
            }
        }
    }

    /// RATE field: true if the molecule at column x gets its reaction turn this step.
    fn rate_turn(&mut self, x: usize, y: usize) -> bool {
        if self.rate_min >= 1.0 && self.rate_max >= 1.0 && self.shade <= 0.0 {
            return true;
        }
        if self.vertical {
            // light: RATE_MIN on the ground, RATE_MAX at the top row
            let h = (self.gy - 1 - y) as f64 / (self.gy.max(2) - 1) as f64;
            let mut r = self.rate_min + (self.rate_max - self.rate_min) * h;
            if self.shade > 0.0 {
                // shading: each molecule stacked above cuts the light
                let mut k = 0;
                let mut yy = y;
                while yy > 0 && self.grid[self.cell(x, yy - 1)] != 0 {
                    k += 1;
                    yy -= 1;
                }
                r *= self.shade.powi(k);
            }
            return self.rng.next_f64() < r;
        }
        let x = x % self.sx;
        let half = self.sx as f64 / 2.0;
        let warmth = 1.0 - ((x as f64 - half).abs() / half);
        let r = self.rate_min + (self.rate_max - self.rate_min) * warmth;
        self.rng.next_f64() < r
    }

    fn roll_decay(&mut self) -> bool {
        self.rng.next_f64() < self.decay
    }

    /// DECAY_CHEM: mean stability weight of a molecule's symbols (1 when off or empty).
    fn dfactor(&self, idx: usize) -> f64 {
        match &self.dweights {
            None => 1.0,
            Some(w) => {
                let s = self.mols[idx].strand.seq();
                if s.is_empty() { 1.0 } else { s.iter().map(|&c| w[c as usize]).sum::<f64>() / s.len() as f64 }
            }
        }
    }

    /// Decay roll for one molecule (or a pair: the mean of both factors).
    fn roll_decay_of(&mut self, a: usize, b: Option<usize>) -> bool {
        if self.dweights.is_none() {
            return self.roll_decay();
        }
        let f = match b { None => self.dfactor(a), Some(b) => 0.5 * (self.dfactor(a) + self.dfactor(b)) };
        self.rng.next_f64() < self.decay * f
    }

    // PHASED has its own copy of this (world/phased.rs): keep the two in step.
    fn act_free(&mut self, idx: usize, now: u64, obs: &mut dyn Observer) {
        if self.roll_decay_of(idx, None) {
            self.remove(idx);
            return;
        }
        let (x, y) = (self.mols[idx].x, self.mols[idx].y);
        if !self.rate_turn(x, y) {
            return;
        }
        let mut cand = [0usize; 26];
        let mut n = 0;
        let mut cells = [(0, 0); 26];
        let nc = if self.compat_partner {
            cells[..8].copy_from_slice(&self.scan_order(x, y));
            8
        } else {
            self.neighbours_into(x, y, &mut cells)
        };
        for &(nx, ny) in &cells[..nc] {
            let g = self.grid[self.cell(nx, ny)];
            if g != 0 {
                let j = (g - 1) as usize;
                let free = self.slot[j] == FREE;
                if (free && self.acted[j] < now) || (!free && self.displace) {
                    cand[n] = j;
                    n += 1;
                }
            }
        }
        if n == 0 {
            return;
        }
        let b = if self.compat_partner {
            self.rng.next_f64(); // the old code drew a number it then ignored
            cand[0]
        } else {
            cand[self.rng.below(n)]
        };
        let busy = self.mols[b].bond != Bond::Free;
        if self.encounter_turn && !busy {
            self.acted[b] = now; // an encounter uses up the partner's turn, bound or not
        }
        self.stats.encounters += 1;
        // The alignment depends only on the two sequences, and a free molecule's species always
        // matches its sequence, so results for two free molecules are cached by species pair.
        // (A bound one may be mid-copy in the in-place chemistry, so it is always aligned.)
        let key = (self.mols[idx].species, self.mols[b].species);
        let cached = if busy { None } else { self.bind_cache.get(&key).copied() };
        let (p, s1, s2) = match cached {
            Some(v) => v,
            None => {
                self.comp.clear();
                let a_seq = self.mols[idx].strand.seq();
                self.comp.extend(a_seq.iter().map(|&c| complement(c)));
                let sw = self.al.align(&self.comp, self.mols[b].strand.seq(), &self.tab);
                let v = (bind_prob_rule(&sw, self.bindlen, self.bind_t), sw.s1, sw.s2);
                if !busy {
                    if self.bind_cache.len() >= 2_000_000 {
                        self.bind_cache.clear();
                    }
                    self.bind_cache.insert(key, v);
                }
                v
            }
        };
        let rno = self.rng.next_f64() as f32;
        if busy {
            // strand displacement: the newcomer must bind, and the old bond must give way.
            // The old bond starts at its formation probability p0 and hardens as its copy
            // grows; after DISPLACE_K copy instructions it can no longer be broken into.
            let (oa, op) = self.pair_of(b).unwrap();
            let (p0, copied, sa, sp) = match self.mols[oa].bond {
                Bond::Active { p0, copied, sp_act, sp_pas, .. } => (p0, copied, sp_act, sp_pas),
                _ => unreachable!(),
            };
            let soft = (1.0 - copied as f64 / self.displace_k).max(0.0);
            let take = self.displace_rate * p as f64 * (1.0 - p0 as f64) * soft;
            if (rno as f64) >= take {
                return;
            }
            let other = if b == oa { op } else { oa };
            if let Some((sa0, sp0)) = self.snap.remove(&oa) {
                if self.mols[oa].strand.seq() != &sa0[..] || self.mols[op].strand.seq() != &sp0[..] {
                    self.stats.disp_damaged += 1;
                    if self.displace_restore {
                        let maxl = self.chem.maxl;
                        self.mols[oa].strand = Strand::new(&sa0, maxl);
                        self.mols[op].strand = Strand::new(&sp0, maxl);
                    }
                }
            }
            self.flush_nascent(oa, op, sa, sp, obs);
            self.release(oa, sa, sp, obs);
            self.release(op, sa, sp, obs);
            self.acted[other] = now;
            self.stats.displacements += 1;
        } else if rno >= p {
            return;
        }
        let (act, pas, act_idx, pas_idx) = if s1 >= s2 { (idx, b, s1, s2) } else { (b, idx, s2, s1) };
        let (sp_act, sp_pas) = (self.mols[act].species, self.mols[pas].species);
        self.stats.binds += 1;
        self.acted[b] = now;
        if sp_act == sp_pas {
            self.stats.kin_binds += 1;
        }
        let pptr = if self.twosided { Some(Pointers::at_bind(pas_idx, act_idx)) } else { None };
        let orig = if self.energy_on { [self.mols[act].strand.len() as u32, self.mols[pas].strand.len() as u32] } else { [0, 0] };
        let ext = if self.twosided || self.strandcopy { Some(Box::new(BondExt { pptr, ..Default::default() })) } else { None };
        self.mols[act].bond = Bond::Active { partner: pas, ptr: Pointers::at_bind_with(act_idx, pas_idx, &self.chem, self.mols[act].strand.len(), self.mols[pas].strand.len()), sp_act, sp_pas, p0: p, copied: 0, orig, ext, xm: 0 };
        self.mols[pas].bond = Bond::Passive { partner: act };
        self.slot[act] = BOUND;
        self.slot[pas] = BOUND;
        self.mols[act].bound_at = now;
        self.mols[pas].bound_at = now;
        // both are free, so each one's species matches its sequence (see release)
        self.mols[act].strand.dirty = false;
        self.mols[pas].strand.dirty = false;
        if self.trace.is_some() && (self.mols[act].tag || self.mols[pas].tag) {
            for (me, role, other) in [(act, 'A', pas), (pas, 'P', act)] {
                if self.mols[me].tag {
                    let (m, o) = (&self.mols[me], &self.mols[other]);
                    let l = format!("{}\tbind\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", now, me, m.born, m.species, role,
                                    other, o.born, o.species, o.tag as u8);
                    self.tr(l);
                }
            }
        }
        if self.displace {
            let v = (self.mols[act].strand.seq().to_vec(), self.mols[pas].strand.seq().to_vec());
            self.snap.insert(act, v);
        }
    }

    // PHASED has its own copy of this (world/phased.rs): keep the two in step.
    fn act_pair(&mut self, drawn: usize, act: usize, pas: usize, now: u64, obs: &mut dyn Observer) {
        let other = if drawn == act { pas } else { act };
        self.acted[other] = now;
        let (sp_act, sp_pas) = match self.mols[act].bond {
            Bond::Active { sp_act, sp_pas, .. } => (sp_act, sp_pas),
            _ => unreachable!(),
        };
        if !self.decay_independent {
            // baseline (old) rule: one roll for the pair, both die
            if self.roll_decay_of(drawn, Some(other)) {
                self.stats.pair_decays += 1;
                self.remove(drawn);
                self.remove(other);
                return;
            }
        } else {
        // DECAY_INDEPENDENT: each member rolls; a decaying molecule dies, its partner is freed
        let d_drawn = self.roll_decay_of(drawn, None);
        let d_other = self.roll_decay_of(other, None);
        if d_drawn || d_other {
            for (m, dies) in [(drawn, d_drawn), (other, d_other)] {
                if dies {
                    self.remove(m);
                } else {
                    self.release(m, sp_act, sp_pas, obs);
                }
            }
            return;
        }
        }
        if !self.rate_turn(self.mols[drawn].x, self.mols[drawn].y) {
            return;
        }
        // one instruction of the active's program
        let mut ptr = match &self.mols[act].bond {
            Bond::Active { ptr, .. } => ptr.clone(),
            _ => unreachable!(),
        };
        if self.displace {
            let at = ptr.get(crate::reaction::I);
            let c = if ptr.side[crate::reaction::I] == 1 { self.mols[act].strand.at(at) } else { self.mols[pas].strand.at(at) };
            if c == b'=' {
                if let Bond::Active { copied, .. } = &mut self.mols[act].bond {
                    *copied += 1;
                }
            }
        }
        let nascent = self.take_nascent(act, false);
        let epre = if self.energy_on { self.energy_pre(act, pas, &ptr) } else { EPre::Skip };
        if epre == EPre::Stall {
            // CELL_ENERGY: not enough energy for this copy; nothing moves this turn
            self.stats.instr += 1;
            if self.twosided {
                self.passive_turn(act, pas, sp_act, sp_pas, obs);
            }
            return;
        }
        let (own, partner) = two_mut(&mut self.mols, act, pas);
        // EXECLOG: this instruction's side bits, and a product's code from the pointers before it
        let xb = if self.exec_log { exec_bits(&ptr, &own.strand, &partner.strand) } else { 0 };
        let xptr = if self.exec_log { Some(ptr.clone()) } else { None };
        let mut ctx = Ctx {
            tab: &self.tab,
            al: &mut self.al,
            params: &self.chem,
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
            self.log_cut('a', act, pas, sp_act, sp_pas, cut);
        }
        if epre != EPre::Skip {
            self.energy_post(act, pas, sp_act, epre);
        }
        if self.lysis && cut > 0 {
            self.lyse(act, pas, act, 1, sp_act, sp_pas, cut);
        }
        if self.energy_on {
            self.clamp_orig(act, pas);
        }
        if let Bond::Active { ptr: p, xm, .. } = &mut self.mols[act].bond {
            *p = ptr;
            if let Some(q) = &xptr {
                *xm |= xb;
                if !self.products.is_empty() {
                    self.xcode = exec_code(*xm, q);
                    *xm = 0;
                }
            }
        }
        if let Some(n) = nascent {
            self.mols[act].bond.ext_mut().nas = n;
        }
        self.stats.instr += 1;
        self.stats.products += self.products.len() as u64;
        let mut products = std::mem::take(&mut self.products);
        for seq in products.drain(..) {
            self.place_product(seq, act, pas, sp_act, sp_pas, obs);
        }
        self.products = products;
        if out == Outcome::Continue && self.twosided {
            self.passive_turn(act, pas, sp_act, sp_pas, obs);
            return;
        }
        self.finish(out, act, pas, sp_act, sp_pas, obs);
    }

    // ---- CELL_ENERGY / LYSIS -------------------------------------------------------------

    /// Add to a cell, capped at E_MAX; returns the overflow (lost).
    fn add_cell_energy(&mut self, c: usize, amount: f64) -> f64 {
        let kept = amount.min((self.e_max - self.cell_energy[c]).max(0.0));
        self.cell_energy[c] += kept;
        amount - kept
    }

    /// Add to a molecule's tank, capped at E_MOL_MAX, overflow to its cell; returns what is lost.
    fn add_mol_energy(&mut self, idx: usize, amount: f64) -> f64 {
        let to_mol = amount.min((self.e_mol_max - self.mols[idx].energy).max(0.0));
        self.mols[idx].energy += to_mol;
        let spill = amount - to_mol;
        if spill > 0.0 {
            let c = self.cell(self.mols[idx].x, self.mols[idx].y);
            self.add_cell_energy(c, spill)
        } else {
            0.0
        }
    }

    /// Influx (capped at E_MAX) and conservative 4-neighbour diffusion on the torus.
    fn energy_influx(&mut self) {
        let (cap, inf) = (self.e_max, self.e_influx);
        let mut added = 0.0;
        for e in self.cell_energy.iter_mut() {
            let a = (cap - *e).max(0.0).min(inf);
            *e += a;
            added += a;
        }
        self.e_stats.influx += added;
        let d = self.e_diffuse;
        if d > 0.0 {
            let (gx, gy) = (self.gx, self.gy);
            let ce = &self.cell_energy;
            for y in 0..gy {
                let (up, mid, dn) = (((y + gy - 1) % gy) * gx, y * gx, ((y + 1) % gy) * gx);
                let (up, row, dn) = (&ce[up..up + gx], &ce[mid..mid + gx], &ce[dn..dn + gx]);
                let out = &mut self.e_buf[mid..mid + gx];
                // the two edge columns wrap; the rest is a plain stencil
                for x in [0, gx - 1] {
                    let (l, r) = ((x + gx - 1) % gx, (x + 1) % gx);
                    let c = row[x];
                    let nb = up[x] + dn[x] + row[l] + row[r];
                    out[x] = c + d * (nb - 4.0 * c);
                }
                for x in 1..gx.saturating_sub(1) {
                    let c = row[x];
                    let nb = up[x] + dn[x] + row[x - 1] + row[x + 1];
                    out[x] = c + d * (nb - 4.0 * c);
                }
            }
            std::mem::swap(&mut self.cell_energy, &mut self.e_buf);
            // diffusion can lift a cell a hair above E_MAX; that excess is lost
            let mut over = 0.0;
            for e in self.cell_energy.iter_mut() {
                if *e > cap {
                    over += *e - cap;
                    *e = cap;
                }
            }
            self.e_stats.heat_cap += over;
        }
    }

    fn energy_avail(&self, idx: usize) -> f64 {
        self.mols[idx].energy + self.cell_energy[self.cell(self.mols[idx].x, self.mols[idx].y)]
    }

    /// Before `exec` runs one instruction against `other` with pointers `p`: what it must pay.
    /// Every executed instruction costs E_STEP (dissipated); a copy that would write also costs
    /// max(1, growth), charged after it runs, and needs 2 units (plus E_STEP) on hand.
    fn energy_pre(&mut self, exec: usize, other: usize, p: &Pointers) -> EPre {
        use crate::reaction::{I, R, W};
        let (own, par) = (&self.mols[exec].strand, &self.mols[other].strand);
        let at = |side: u8, pos: usize| if side == 1 { own.at(pos) } else { par.at(pos) };
        let maxl = self.chem.maxl;
        let copy = at(p.side[I], p.get(I)) == b'='
            && p.get(W) < maxl && p.get(R) < maxl && at(p.side[R], p.get(R)) != 0;
        let before = own.len() + par.len();
        if !copy && self.e_step == 0.0 {
            return EPre::Skip;
        }
        let need = self.e_step + if copy { 2.0 } else { 0.0 };
        if self.energy_avail(exec) < need {
            self.e_stats.stalls += 1;
            return EPre::Stall;
        }
        if copy { EPre::Copy(before) } else { EPre::Step }
    }

    /// Take `amount` from `exec`'s tank, then its cell; returns (from tank, from cell).
    fn pay(&mut self, exec: usize, sp_exec: u32, amount: f64) -> (f64, f64) {
        let from_mol = self.mols[exec].energy.min(amount);
        let from_cell = amount - from_mol;
        self.mols[exec].energy -= from_mol;
        let c = self.cell(self.mols[exec].x, self.mols[exec].y);
        self.cell_energy[c] -= from_cell;
        let st = &mut self.e_stats;
        st.spent_mol += from_mol;
        st.spent_cell += from_cell;
        let e = st.sp.entry(sp_exec).or_insert((0.0, 0.0, 0));
        e.0 += from_mol;
        e.1 += from_cell;
        (from_mol, from_cell)
    }

    /// After the instruction: charge E_STEP, and for a copy max(1, growth).
    fn energy_post(&mut self, exec: usize, other: usize, sp_exec: u32, pre: EPre) {
        if self.e_step > 0.0 {
            self.pay(exec, sp_exec, self.e_step);
            self.e_stats.heat_step += self.e_step;
        }
        if let EPre::Copy(before) = pre {
            let prod: usize = self.products.iter().map(|q| q.len()).sum();
            let after = self.mols[exec].strand.len() + self.mols[other].strand.len() + prod;
            let grew = after as f64 - before as f64;
            let charge = grew.max(1.0);
            self.pay(exec, sp_exec, charge);
            self.e_stats.heat_copy += charge - grew;
            self.e_stats.copies_paid += 1;
        }
    }

    /// LYSIS: the piece `exec` just cut from `other` (the last product) is dissolved into
    /// `exec`'s tank instead of being placed. LYSIS 1: always. LYSIS 2: only if `other` still
    /// ended where its original material ends (nothing written onto it is cut away with it);
    /// otherwise the piece is released as an ordinary product. `act` is the bond's active and
    /// `side` the index of `other` in its `orig` (0 = active, 1 = passive).
    fn lyse(&mut self, exec: usize, other: usize, act: usize, side: usize, sp_exec: u32, sp_other: u32, cut: usize) {
        if self.lysis_mode == 2 {
            let orig = match &self.mols[act].bond {
                Bond::Active { orig, .. } => orig[side] as usize,
                _ => unreachable!(),
            };
            let len_before = self.mols[other].strand.len() + cut;
            if len_before != orig {
                self.e_stats.lysis_released += 1;
                self.log_lysis(sp_exec, sp_other, cut, len_before, false);
                return;
            }
        }
        self.log_lysis(sp_exec, sp_other, cut, self.mols[other].strand.len() + cut, true);
        let piece = self.products.pop().expect("a partner cut pushes a product");
        debug_assert_eq!(piece.len(), cut);
        let mut raw = piece.len() as f64;
        if self.mols[other].strand.is_empty() {
            raw += self.mols[other].energy;
            self.mols[other].energy = 0.0;
        }
        let gain = raw * self.e_lysis;
        let over = self.add_mol_energy(exec, gain);
        let st = &mut self.e_stats;
        st.heat_lysis += raw - gain;
        st.heat_cap += over;
        st.lysis_events += 1;
        st.lysed_syms += piece.len() as u64;
        st.sp.entry(sp_exec).or_insert((0.0, 0.0, 0)).2 += piece.len() as u64;
    }

    /// LYSIS 2 bookkeeping: a string only gets shorter by being cut, which leaves it ending at
    /// the cut, so original material = min(original, current length) after every instruction.
    fn clamp_orig(&mut self, act: usize, pas: usize) {
        let (la, lp) = (self.mols[act].strand.len() as u32, self.mols[pas].strand.len() as u32);
        if let Bond::Active { orig, .. } = &mut self.mols[act].bond {
            orig[0] = orig[0].min(la);
            orig[1] = orig[1].min(lp);
        }
    }

    /// A product that could not be placed returns E_RETURN per symbol to its maker's cell.
    fn dissolve_lost(&mut self, near: usize, len: usize) {
        if !self.energy_on {
            return;
        }
        let c = self.cell(self.mols[near].x, self.mols[near].y);
        let ret = len as f64 * self.e_return;
        self.e_stats.heat_lost += len as f64 - ret;
        let over = self.add_cell_energy(c, ret);
        self.e_stats.heat_cap += over;
    }

    /// Energy in cells, tanks and string length (the conserved total).
    pub fn total_energy(&self) -> f64 {
        let cells: f64 = self.cell_energy.iter().sum();
        let mols: f64 = self.mols.iter().filter(|m| m.alive).map(|m| m.strand.len() as f64 + m.energy).sum();
        cells + mols
    }

    /// SMOL_LYSISLOG (environment variable, a file path): one line per partner cut under LYSIS:
    /// executing and cut species (as at the bind), symbols cut, the partner's length before the
    /// cut, and whether the piece was dissolved (1) or released as a product (0, LYSIS 2).
    /// Diagnostic only: no effect on dynamics, not checkpointed.
    fn log_lysis(&mut self, sp_exec: u32, sp_other: u32, cut: usize, len_before: usize, dissolved: bool) {
        if let Some(w) = self.lysislog.as_mut() {
            use std::io::Write;
            writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}", self.step, sp_exec, sp_other, cut, len_before, dissolved as u8).unwrap();
        }
    }

    /// SMOL_CUTLOG: one line per partner cut. `exec` executed the `%`; the cut piece is the last
    /// product pushed; cut_is_exec_copy = it equals the executor's own string (replication by
    /// writing onto the partner and cutting it off, rather than predation-like damage).
    fn log_cut(&mut self, side: char, exec: usize, other: usize, sp_exec: u32, sp_other: u32, n: usize) {
        if let Some(w) = self.cutlog.as_mut() {
            use std::io::Write;
            let copy = self.products.last().map_or(false, |c| c.as_slice() == self.mols[exec].strand.seq());
            writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{}", self.step, side, sp_exec, sp_other, n, self.mols[other].strand.len(), copy as u8).unwrap();
        }
    }

    /// TWOSIDED: one instruction of the passive's own program, seen from its side (its own
    /// string is side 1). The active's pointers are pulled back if the passive cut a string.
    fn passive_turn(&mut self, act: usize, pas: usize, sp_act: u32, sp_pas: u32, obs: &mut dyn Observer) {
        let (alen, plen) = (self.mols[act].strand.len(), self.mols[pas].strand.len());
        let mut pptr = match &mut self.mols[act].bond {
            Bond::Active { ptr, ext: Some(e), .. } => {
                clamp_ptrs(ptr, alen, plen);
                let mut q = e.pptr.clone().expect("TWOSIDED: the passive's pointers");
                clamp_ptrs(&mut q, plen, alen);
                q
            }
            _ => unreachable!(),
        };
        let nascent = self.take_nascent(act, true);
        let epre = if self.energy_on { self.energy_pre(pas, act, &pptr) } else { EPre::Skip };
        if epre == EPre::Stall {
            // CELL_ENERGY: the passive cannot pay for its copy; its pointers stay put
            self.finish(Outcome::Continue, act, pas, sp_act, sp_pas, obs);
            return;
        }
        let (own, partner) = two_mut(&mut self.mols, pas, act);
        let mut ctx = Ctx {
            tab: &self.tab,
            al: &mut self.al,
            params: &self.chem,
            label: std::mem::take(&mut self.label),
            other: std::mem::take(&mut self.other),
            nascent,
            cut_partner: 0,
        };
        self.products.clear();
        let out = exec_step(&mut pptr, &mut own.strand, &mut partner.strand, &mut ctx, &mut self.rng, &mut self.products);
        self.label = ctx.label;
        self.other = ctx.other;
        let nascent = ctx.nascent;
        let cut = ctx.cut_partner;
        if cut > 0 {
            self.log_cut('p', pas, act, sp_pas, sp_act, cut);
        }
        if epre != EPre::Skip {
            self.energy_post(pas, act, sp_pas, epre);
        }
        if self.lysis && cut > 0 {
            self.lyse(pas, act, act, 0, sp_pas, sp_act, cut);
        }
        if self.energy_on {
            self.clamp_orig(act, pas);
        }
        let (alen, plen) = (self.mols[act].strand.len(), self.mols[pas].strand.len());
        if let Bond::Active { ptr, ext: Some(e), .. } = &mut self.mols[act].bond {
            e.pptr = Some(pptr);
            clamp_ptrs(ptr, alen, plen);
            if let Some(n) = nascent {
                e.pnas = n;
            }
        }
        self.stats.instr += 1;
        self.stats.products += self.products.len() as u64;
        self.stats.pas_products += self.products.len() as u64;
        let mut products = std::mem::take(&mut self.products);
        for seq in products.drain(..) {
            // the passive is the copier here
            self.place_product(seq, pas, act, sp_pas, sp_act, obs);
        }
        self.products = products;
        // map the passive's view back onto the pair
        let out = match out {
            Outcome::Continue => Outcome::Continue,
            Outcome::Ended => {
                self.stats.pas_ended += 1;
                Outcome::Ended
            }
            Outcome::ActiveDestroyed => Outcome::PassiveDestroyed,
            Outcome::PassiveDestroyed => Outcome::ActiveDestroyed,
        };
        self.finish(out, act, pas, sp_act, sp_pas, obs);
    }

    /// STRANDCOPY: move a side's nascent strand out of the bond for one instruction.
    fn take_nascent(&mut self, act: usize, passive: bool) -> Option<Vec<u8>> {
        if !self.strandcopy {
            return None;
        }
        let e = self.mols[act].bond.ext_mut();
        Some(std::mem::take(if passive { &mut e.pnas } else { &mut e.nas }))
    }

    /// STRANDCOPY: when a reaction ends, whatever each side had built so far is released as a
    /// product next to its builder (an unfinished copy dissociates).
    fn flush_nascent(&mut self, act: usize, pas: usize, sp_act: u32, sp_pas: u32, obs: &mut dyn Observer) {
        if !self.strandcopy {
            return;
        }
        let (n, pn) = match &mut self.mols[act].bond {
            Bond::Active { ext: Some(e), .. } => (std::mem::take(&mut e.nas), std::mem::take(&mut e.pnas)),
            _ => return,
        };
        if !n.is_empty() {
            self.stats.products += 1;
            self.stats.unfinished += 1;
            self.place_product(n, act, pas, sp_act, sp_pas, obs);
        }
        if !pn.is_empty() {
            self.stats.products += 1;
            self.stats.unfinished += 1;
            self.stats.pas_products += 1;
            self.place_product(pn, pas, act, sp_pas, sp_act, obs);
        }
    }

    fn finish(&mut self, out: Outcome, act: usize, pas: usize, sp_act: u32, sp_pas: u32, obs: &mut dyn Observer) {
        if out != Outcome::Continue {
            self.flush_nascent(act, pas, sp_act, sp_pas, obs);
        }
        match out {
            Outcome::Continue => {}
            Outcome::Ended => {
                self.stats.ended += 1;
                self.release(act, sp_act, sp_pas, obs);
                self.release(pas, sp_act, sp_pas, obs);
            }
            Outcome::ActiveDestroyed => {
                self.remove(act);
                self.release(pas, sp_act, sp_pas, obs);
            }
            Outcome::PassiveDestroyed => {
                self.remove(pas);
                self.release(act, sp_act, sp_pas, obs);
            }
        }
    }
}

/// The PARASITEFREE probe (see World::can_self_copy), uncached.
///
/// Lax (default): true as soon as an exact copy of `seq` is released, whatever then happens to
/// the two reactants (a reaction that releases a copy while cutting its partner to nothing
/// passes).
///
/// Strict (PFSTRICT 1, smol-selfcopy --strict): the reaction runs to its end (or the step cap)
/// and passes only on net gain: more than 2 copies of `seq` among {final active, final passive,
/// released products}, as Rstringmol's SelfReplicator (reaction_type.R). A destroyed reactant
/// has an empty string and counts 0. At the step cap the strings are counted as they stand.
fn self_copy_probe(seq: &[u8], al: &mut Aligner, tab: &Table, bindlen: usize, bind_t: f64, chem: &ChemParams, strict: bool) -> bool {
    let mut comp = Vec::with_capacity(seq.len());
    let sw = crate::bind_align(seq, seq, al, tab, &mut comp);
    let p = bind_prob_rule(&sw, bindlen, bind_t);
    let mut ok = false;
    if p > 0.0 && !seq.is_empty() {
        let (act_idx, pas_idx) = if sw.s1 >= sw.s2 { (sw.s1, sw.s2) } else { (sw.s2, sw.s1) };
        let mut params = *chem;
        params.mutate = 0.0;
        let params = &params;
        for trial in 0..3u64 {
            let mut own = Strand::new(seq, params.maxl);
            let mut partner = Strand::new(seq, params.maxl);
            let mut ptr = Pointers::at_bind_with(act_idx, pas_idx, params, seq.len(), seq.len());
            let mut prods: Vec<Vec<u8>> = Vec::new();
            let mut rng = Xoshiro::new(0x5eed + trial);
            let mut ctx = Ctx { tab, al: &mut *al, params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
            for _ in 0..5000 {
                let o = exec_step(&mut ptr, &mut own, &mut partner, &mut ctx, &mut rng, &mut prods);
                if !strict && prods.iter().any(|q| &q[..] == seq) {
                    ok = true;
                    break;
                }
                if o != Outcome::Continue {
                    break;
                }
            }
            if strict {
                let n = prods.iter().filter(|q| &q[..] == seq).count()
                    + (own.seq() == seq) as usize
                    + (partner.seq() == seq) as usize;
                ok = n > 2;
            }
            if ok {
                break;
            }
        }
    }
    ok
}

/// How far ahead of the molecule being visited `step` asks for memory (see there).
const AHEAD: usize = 4;

/// A hint to load the cache line at `p`. It changes nothing but timing.
#[inline(always)]
fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    unsafe {
        use core::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
        _mm_prefetch(p as *const i8, _MM_HINT_T0);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}

/// The first two cache lines of a string (most are no longer).
#[inline(always)]
fn prefetch_str(s: &Strand) {
    let p = s.raw().as_ptr();
    prefetch(p);
    prefetch(p.wrapping_add(64));
}

#[inline(always)]
fn prefetch_mol(m: &Mol) {
    let p = m as *const Mol as *const u8;
    for off in (0..std::mem::size_of::<Mol>()).step_by(64) {
        prefetch(p.wrapping_add(off));
    }
}

/// v % n for v < 2n, without the division.
#[inline]
fn wrap(v: usize, n: usize) -> usize {
    if v >= n { v - n } else { v }
}

fn two_mut(v: &mut [Mol], a: usize, b: usize) -> (&mut Mol, &mut Mol) {
    assert_ne!(a, b);
    if a < b {
        let (l, r) = v.split_at_mut(b);
        (&mut l[a], &mut r[0])
    } else {
        let (l, r) = v.split_at_mut(a);
        (&mut r[0], &mut l[b])
    }
}

impl World {
    /// Rebuild a world from a checkpoint written by `output::write_checkpoint`.
    /// `cfg` supplies the parameters (the checkpoint's own CONFIG block, normally).
    pub fn restore(cfg: &Config, text: &str) -> Result<World, String> {
        struct Nop;
        impl Observer for Nop {
            fn new_species(&mut self, _: u32, _: u64, _: i64, _: i64, _: &[u8]) {}
            fn product(&mut self, _: u32, _: u32, _: u32, _: bool) {}
        }
        let mut empty = cfg.clone();
        empty.agents.clear();
        let mut w = World::new(&empty, &mut Nop)?;
        let mut lines = text.lines();
        let mut next = || lines.next().ok_or("truncated checkpoint".to_string());
        let hdr = next()?;
        if hdr != "SMOLCKPT 1" {
            return Err(format!("not a checkpoint: {hdr}"));
        }
        let field = |l: &str, k: &str| -> Result<Vec<u64>, String> {
            let mut it = l.split_whitespace();
            if it.next() != Some(k) {
                return Err(format!("expected {k}, got {l}"));
            }
            it.map(|v| v.parse::<u64>().map_err(|e| e.to_string())).collect()
        };
        w.step = field(next()?, "STEP")?[0];
        let r = field(next()?, "RNG")?;
        w.rng.s = [r[0], r[1], r[2], r[3]];
        w.next_species = field(next()?, "NEXTSPECIES")?[0] as u32;
        let nconf = field(next()?, "CONFIG")?[0];
        for _ in 0..nconf {
            next()?;
        }
        let slots = field(next()?, "SLOTS")?[0] as usize;
        let free = field(next()?, "FREE")?;
        let nm = field(next()?, "MOLS")?[0] as usize;
        let maxl = cfg.maxl;
        for _ in 0..nm {
            let l = next()?;
            let p: Vec<&str> = l.split_whitespace().collect();
            let idx: usize = p[0].parse().map_err(|_| "bad index")?;
            let (x, y): (usize, usize) = (p[1].parse().unwrap(), p[2].parse().unwrap());
            let species: u32 = p[3].parse().unwrap();
            let seq: Vec<u8> = p[4].bytes().map(|c| if c == b'.' { 0 } else { c }).collect();
            let energy = p.iter().find_map(|t| t.strip_prefix("e=")).map(|v| f64::from_bits(u64::from_str_radix(v, 16).unwrap())).unwrap_or(0.0);
            let orig = p.iter().find_map(|t| t.strip_prefix("o=")).map(|v| {
                let mut it = v.split(',').map(|x| x.parse::<u32>().unwrap());
                [it.next().unwrap(), it.next().unwrap()]
            }).unwrap_or([0, 0]);
            let wover = p.iter().find_map(|t| t.strip_prefix("w=")).map(|v| f32::from_bits(u32::from_str_radix(v, 16).unwrap()));
            // EXECLOG: an active's side bits since its last product
            let xm = p.iter().find_map(|t| t.strip_prefix("x=")).map(|v| u8::from_str_radix(v, 16).unwrap()).unwrap_or(0);
            let p: Vec<&str> = p.iter().copied().filter(|t| !t.starts_with("e=") && !t.starts_with("o=") && !t.starts_with("w=") && !t.starts_with("x=")).collect();
            let strand = Strand::from_raw(&seq, maxl);
            let bond = match p[5] {
                "F" => Bond::Free,
                "P" => Bond::Passive { partner: p[6].parse().unwrap() },
                "A" => {
                    let n: Vec<usize> = p[6..21].iter().map(|v| v.parse().unwrap()).collect();
                    let mut ptr = Pointers::default();
                    for k in 0..4 {
                        ptr.pos[k] = [n[3 + 2 * k] as u32, n[4 + 2 * k] as u32];
                        ptr.side[k] = n[11 + k] as u8;
                    }
                    let (p0, copied) = if p.len() > 21 { (p[21].parse().unwrap(), p[22].parse().unwrap()) } else { (0.0, 0) };
                    let ext = if w.twosided || w.strandcopy {
                        Some(Box::new(BondExt { pptr: parse_pptr(&p), nas: parse_tag(&p, "n="), pnas: parse_tag(&p, "pn=") }))
                    } else {
                        None
                    };
                    Bond::Active { partner: n[0], ptr, sp_act: n[1] as u32, sp_pas: n[2] as u32, p0, copied, orig, ext, xm }
                }
                b => return Err(format!("bad bond {b}")),
            };
            while w.mols.len() <= idx {
                w.mols.push(Mol { strand: Strand::new(&[], 0), x: 0, y: 0, species: 0, bond: Bond::Free, alive: false, born: 0, made: 0, copied: 0, tag: false, bound_at: 0, energy: 0.0, wover: None });
                w.acted.push(0);
            }
            if x >= w.gx || y >= w.gy {
                return Err(format!("bad checkpoint: molecule {idx} at ({x}, {y}) is outside the grid"));
            }
            let c = w.cell(x, y);
            w.grid[c] = idx as u32 + 1;
            w.mols[idx] = Mol { strand, x, y, species, bond, alive: true, born: w.step, made: 0, copied: 0, tag: false, bound_at: 0, energy, wover };
        }
        while w.mols.len() < slots {
            w.mols.push(Mol { strand: Strand::new(&[], 0), x: 0, y: 0, species: 0, bond: Bond::Free, alive: false, born: 0, made: 0, copied: 0, tag: false, bound_at: 0, energy: 0.0, wover: None });
            w.acted.push(0);
        }
        w.slot = w.mols.iter().map(Self::slot_state).collect();
        // free list in its saved order, so a resumed run continues exactly
        w.free_slots = free[1..].iter().map(|&v| v as usize).collect();
        if w.energy_on {
            let n = field(next()?, "ENERGY")?[0] as usize;
            let mut v = Vec::with_capacity(n);
            while v.len() < n {
                for t in next()?.split_whitespace() {
                    v.push(f64::from_bits(u64::from_str_radix(t, 16).map_err(|e| e.to_string())?));
                }
            }
            if v.len() != w.cell_energy.len() {
                return Err("ENERGY block does not match the grid".into());
            }
            w.cell_energy = v;
        }
        // optional trailers (absent in default checkpoints and in older ones):
        // DSNAP k + k lines "active seq_a seq_p" (DISPLACE) and FORGET cutoff n id... (SPECIESFORGET)
        w.forget_cutoff = w.next_species; // an old checkpoint: resume keeps only the live species
        while let Some(l) = lines.next() {
            let mut it = l.split_whitespace();
            match it.next() {
                Some("FORGET") => {
                    let v: Vec<u32> = it.map(|t| t.parse::<u32>()).collect::<Result<_, _>>().map_err(|_| format!("bad checkpoint line: {l}"))?;
                    if v.len() < 2 || v.len() != 2 + v[1] as usize {
                        return Err(format!("bad FORGET line ({} fields)", v.len()));
                    }
                    w.forget_cutoff = v[0];
                    w.forget_kept = Some(v[2..].iter().copied().collect());
                }
                Some("DSNAP") => {
                    let k: usize = it.next().and_then(|v| v.parse().ok()).ok_or(format!("bad checkpoint line: {l}"))?;
                    let dec = |t: &str| -> Vec<u8> { if t == "-" { Vec::new() } else { t.bytes().map(|c| if c == b'.' { 0 } else { c }).collect() } };
                    for _ in 0..k {
                        let l = lines.next().ok_or("truncated checkpoint (DSNAP)".to_string())?;
                        let p: Vec<&str> = l.split_whitespace().collect();
                        let a: usize = match p.as_slice() {
                            [a, _, _] => a.parse().map_err(|_| format!("bad DSNAP line: {l}"))?,
                            _ => return Err(format!("bad DSNAP line: {l}")),
                        };
                        w.snap.insert(a, (dec(p[1]), dec(p[2])));
                    }
                }
                _ => {}
            }
        }
        w.validate().map_err(|e| format!("bad checkpoint: {e}"))?;
        w.sync_turns();
        Ok(w)
    }
}

/// Optional passive pointers on a checkpoint A line: 8 positions and 4 sides after p0, copied.
fn parse_tag(p: &[&str], tag: &str) -> Vec<u8> {
    p.iter().find_map(|t| t.strip_prefix(tag)).map(|v| if v == "-" { Vec::new() } else { v.as_bytes().to_vec() }).unwrap_or_default()
}

fn parse_pptr(p: &[&str]) -> Option<Pointers> {
    let p: Vec<&str> = p.iter().copied().filter(|t| !t.starts_with("n=") && !t.starts_with("pn=")).collect();
    if p.len() < 35 {
        return None;
    }
    let n: Vec<usize> = p[23..35].iter().map(|v| v.parse().unwrap()).collect();
    let mut q = Pointers::default();
    for k in 0..4 {
        q.pos[k] = [n[2 * k] as u32, n[2 * k + 1] as u32];
        q.side[k] = n[8 + k] as u8;
    }
    Some(q)
}

#[cfg(test)]
mod energy_tests {
    use super::*;
    use crate::config::Config;

    struct Nop;
    impl Observer for Nop {
        fn new_species(&mut self, _: u32, _: u64, _: i64, _: i64, _: &[u8]) {}
        fn product(&mut self, _: u32, _: u32, _: u32, _: bool) {}
    }

    const SEED: &str = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB";
    /// the seed with `^%` before its code: as the active it cuts away its whole partner
    const PRED: &str = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE^%$BLUBO^B>C$=?>$$BLUBO%}OYHOB";

    fn world(extra: &str) -> World {
        let mut t = format!("GRIDX 40\nGRIDY 40\nMUTATE 0.002\nRANDSEED 7\nDECAY 0.0005\nCELL_ENERGY 1\nE_INIT 20\nE_MAX 80\n{extra}\nAGENT {SEED}\n");
        for y in 14..25 {
            for x in 14..25 {
                if (x + y) % 3 != 0 {
                    t += &format!("GRIDPOS {x} {y}\n");
                }
            }
        }
        t += &format!("AGENT {PRED}\n");
        for y in 14..25 {
            for x in 14..25 {
                if (x + y) % 3 == 0 {
                    t += &format!("GRIDPOS {x} {y}\n");
                }
            }
        }
        World::new(&Config::parse(&t).unwrap(), &mut Nop).unwrap()
    }

    fn heat(s: &EnergyStats) -> f64 {
        s.heat_decay + s.heat_lost + s.heat_lysis + s.heat_copy + s.heat_cap + s.heat_step
    }

    /// change in total energy == influx - heat, every step
    fn check_ledger(mut w: World, steps: usize) -> World {
        let e0 = w.total_energy();
        for _ in 0..steps {
            w.step(&mut Nop);
            let want = e0 + w.e_stats.influx - heat(&w.e_stats);
            let got = w.total_energy();
            assert!((got - want).abs() < 1e-6 * e0.max(1.0), "step {}: total {got} vs ledger {want}", w.step);
            for h in [w.e_stats.heat_decay, w.e_stats.heat_lost, w.e_stats.heat_lysis, w.e_stats.heat_copy, w.e_stats.heat_cap] {
                assert!(h >= -1e-9, "negative heat term at step {}", w.step);
            }
            assert!(w.cell_energy.iter().all(|&e| e >= -1e-9), "negative cell energy");
            assert!(w.mols.iter().all(|m| m.energy >= -1e-9), "negative tank");
        }
        w
    }

    #[test]
    fn b1_energy_conservation() {
        let w = check_ledger(world("LYSIS 1\nE_INFLUX 0.005"), 3000);
        assert!(w.e_stats.lysis_events > 0, "the predator never lysed: test does not cover lysis");
        assert!(w.mols.iter().any(|m| m.alive && m.energy > 0.0), "lysis fuel never reached a tank");
        assert!(w.e_stats.copies_paid > 0);
    }

    #[test]
    fn b1_energy_conservation_twosided() {
        let w = check_ledger(world("LYSIS 1\nE_INFLUX 0.005\nTWOSIDED 1"), 3000);
        assert!(w.e_stats.lysis_events > 0);
        assert!(w.stats.pas_products > 0 || w.stats.instr > 0);
    }

    #[test]
    fn b1_lysis2_conservation() {
        for extra in ["LYSIS 2\nE_INFLUX 0.005", "LYSIS 2\nE_INFLUX 0.005\nTWOSIDED 1", "LYSIS 2\nE_INFLUX 0.005\nE_STEP 0.05", "LYSIS 2\nE_INFLUX 0.005\nE_STEP 0.05\nTWOSIDED 1"] {
            let w = check_ledger(world(extra), 3000);
            assert!(w.e_stats.lysis_events > 0, "{extra}: the predator never lysed");
        }
    }

    #[test]
    fn b1_lysis2_rule() {
        // a lone predator/seed pair, predator active: it cuts away the untouched seed -> dissolved
        let mk = |extra: &str, a: &str, b: &str| {
            let t = format!("GRIDX 10\nGRIDY 10\nMUTATE 0\nRANDSEED 3\nDECAY 0\nCELL_ENERGY 1\n{extra}\nAGENT {a}\nGRIDPOS 4 4\nAGENT {b}\nGRIDPOS 5 4\n");
            World::new(&Config::parse(&t).unwrap(), &mut Nop).unwrap()
        };
        let mut w = mk("LYSIS 2", PRED, SEED);
        for _ in 0..400 {
            w.step(&mut Nop);
        }
        // the predator either lysed the seed (it was active) or was copied by it (seed active)
        assert!(w.e_stats.lysis_events > 0 || w.count() > 2, "neither lysis nor copying happened");
        // two seeds: ordinary replication cuts its own string, so nothing is ever dissolved
        let mut w = mk("LYSIS 2", SEED, SEED);
        for _ in 0..2000 {
            w.step(&mut Nop);
        }
        assert_eq!(w.e_stats.lysis_events, 0);
        assert!(w.count() > 2, "the seed did not replicate under CELL_ENERGY");
    }

    #[test]
    fn b1_no_free_energy_exploit() {
        // closed box: no influx, so the total can only fall
        for extra in ["LYSIS 1\nE_INFLUX 0", "LYSIS 2\nE_INFLUX 0\nTWOSIDED 1", "LYSIS 2\nE_INFLUX 0\nE_STEP 0.1"] {
            let mut w = world(extra);
            let mut last = w.total_energy();
            for _ in 0..3000 {
                w.step(&mut Nop);
                let t = w.total_energy();
                assert!(t <= last + 1e-6, "{extra}: energy rose from {last} to {t} at step {}", w.step);
                last = t;
            }
        }
    }

    #[test]
    fn b1_starved_world_stalls() {
        // no energy except what decaying molecules return: copies mostly stall
        let w = check_ledger(world("E_INIT 0\nE_INFLUX 0"), 500);
        assert!(w.e_stats.stalls > 10 * w.e_stats.copies_paid, "stalls {} paid {}", w.e_stats.stalls, w.e_stats.copies_paid);
    }
}
