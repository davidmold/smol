//! Stringmol, reimplemented from the written specification.

pub mod align;
pub mod config;
pub mod output;
pub mod reaction;
pub mod rng;
mod score_table;
pub mod symbols;
pub mod world;

use align::{bind_prob_rule, Align, Aligner};
use symbols::{complement, Table};

/// Align the complement of `a` against `b`, as when `a` tries to bind `b`.
pub fn bind_align(a: &[u8], b: &[u8], al: &mut Aligner, tab: &Table, comp: &mut Vec<u8>) -> Align {
    comp.clear();
    comp.extend(a.iter().map(|&c| complement(c)));
    al.align(comp, b, tab)
}

/// Binding probability of `a` initiating with `b`.
pub fn bind_probability(a: &[u8], b: &[u8], bindlen: usize, al: &mut Aligner, tab: &Table) -> (f32, Align) {
    bind_probability_rule(a, b, bindlen, 0.0, al, tab)
}

pub fn bind_probability_rule(a: &[u8], b: &[u8], bindlen: usize, bind_t: f64, al: &mut Aligner, tab: &Table) -> (f32, Align) {
    let mut comp = Vec::with_capacity(a.len());
    let sw = bind_align(a, b, al, tab, &mut comp);
    (bind_prob_rule(&sw, bindlen, bind_t), sw)
}

/// A cheap hasher for the simulator's internal maps (keys are species ids or sequence keys that
/// are already hashes). Nothing depends on a map's iteration order, so this is invisible in the
/// output.
#[derive(Clone, Copy, Default)]
pub struct FastHasher(u64);

impl FastHasher {
    #[inline]
    fn add(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(5) ^ v).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}

impl std::hash::Hasher for FastHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for c in bytes.chunks(8) {
            let mut b = [0u8; 8];
            b[..c.len()].copy_from_slice(c);
            self.add(u64::from_le_bytes(b));
        }
    }
    #[inline]
    fn write_u32(&mut self, v: u32) {
        self.add(v as u64);
    }
    #[inline]
    fn write_u64(&mut self, v: u64) {
        self.add(v);
    }
    #[inline]
    fn write_u128(&mut self, v: u128) {
        self.add(v as u64);
        self.add((v >> 64) as u64);
    }
    #[inline]
    fn write_usize(&mut self, v: usize) {
        self.add(v as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0.rotate_left(26)
    }
}

pub type FastMap<K, V> = std::collections::HashMap<K, V, std::hash::BuildHasherDefault<FastHasher>>;
