//! POINTERS properties test (docs/two_to_tango.md section 3, Stage T0).
//!
//! Random bindable pairs (random letters and instructions, lengths 10-80, and mutants of the
//! designs), at least 100,000 reactions sampled over all 81 conditions and the four
//! POINTERS_WEND x POINTERS_FEND combinations. Every step of every reaction is run twice: constrained (the condition), and
//! unconstrained (2222) from a copy of the same state and generator. The unconstrained result
//! plus the spec's rules (section 2), written out again here independently of reaction.rs, give
//! the expected constrained result, which must match exactly: pointers, strings, products,
//! outcome and generator state. That checks rules 1-5 and property (b) (a toggleable pointer
//! behaves exactly as under 2222 for the same history). Also checked at every step: (a) a fixed
//! pointer is always on its side; (c) every position stays within the strand buffers (<= maxl +
//! 1; positions past a string's end are normal Stringmol: reads there give 0); (d) no panic.
//! Plus hand-made cases for each rule.
//!
//!   cargo test --release --test pointers -- --nocapture

use smol::align::Aligner;
use smol::reaction::{exec_step, pin_sides, ChemParams, Ctx, Outcome, Pointers, Strand, F, I, R, W};
use smol::rng::{Rng, Xoshiro};
use smol::symbols::{Table, KEY, NSYM};

const MAXL: usize = 2000;
const STEPS: usize = 3000;

fn params(pointers: [u8; 4], wend: bool, mutate: f32) -> ChemParams {
    params_f(pointers, wend, false, mutate)
}

fn params_f(pointers: [u8; 4], wend: bool, fend: bool, mutate: f32) -> ChemParams {
    ChemParams {
        maxl: MAXL,
        mutate,
        compat_deletion_skip: false,
        codon: None,
        translate_stop: false,
        qsearch: false, exact_p1: false,
        pin: pin_sides(pointers),
        pinned: pointers != [2; 4],
        wend,
        fend,
        lang: Default::default(),
    }
}

/// The spec's digits (the code's side numbers, Susan 13 Dec 2026), read independently of
/// pin_sides: 0 = fixed on the partner's strand (side 0), 1 = fixed on the executing molecule's
/// own strand (side 1), 2 = toggleable.
fn fixed_side(pointers: [u8; 4], k: usize) -> Option<u8> {
    match pointers[k] {
        0 => Some(0),
        1 => Some(1),
        2 => None,
        d => panic!("POINTERS digit {d}"),
    }
}

fn sym_at(own: &Strand, partner: &Strand, side: u8, i: usize) -> u8 {
    if side == 1 { own.at(i) } else { partner.at(i) }
}

/// Rule 1 (and POINTERS_WEND / POINTERS_FEND), written from the spec: positions as at_bind (each
/// pointer at the binding-site start on each strand), fixed pointers on their side, and with
/// WEND a fixed W, with FEND a fixed F, one past the last symbol of the strand it is fixed on.
fn expected_bind(pointers: [u8; 4], wend: bool, fend: bool, act_idx: usize, pas_idx: usize, own_len: usize, partner_len: usize) -> Pointers {
    let mut p = Pointers { pos: [[pas_idx as u32, act_idx as u32]; 4], side: [1; 4] };
    for k in 0..4 {
        if let Some(s) = fixed_side(pointers, k) {
            p.side[k] = s;
        }
    }
    if wend {
        if let Some(s) = fixed_side(pointers, W) {
            p.pos[W][s as usize] = if s == 1 { own_len } else { partner_len } as u32;
        }
    }
    if fend {
        if let Some(s) = fixed_side(pointers, F) {
            p.pos[F][s as usize] = if s == 1 { own_len } else { partner_len } as u32;
        }
    }
    p
}

#[derive(Default, Debug)]
struct Fired {
    caret_held: u64,
    jump_held: u64,
    jump_fixed_ok: u64,
    dollar_held: u64,
    destroyed_kept: u64,
    steps: u64,
    reactions: u64,
    max_past_end: u64,
}

/// One step: the constrained step on the real state, the unconstrained step on a copy, and the
/// expected constrained pointers from the unconstrained ones and rules 2-5.
#[allow(clippy::too_many_arguments)]
fn step(
    pointers: [u8; 4],
    pc: &ChemParams,
    pu: &ChemParams,
    tab: &Table,
    al: &mut Aligner,
    al2: &mut Aligner,
    p: &mut Pointers,
    own: &mut Strand,
    partner: &mut Strand,
    rng: &mut Xoshiro,
    fired: &mut Fired,
) -> Outcome {
    let (p0, own0, partner0, rng0) = (p.clone(), own.clone(), partner.clone(), rng.clone());
    let (mut q, mut own_u, mut partner_u, mut rng_u) = (p0.clone(), own0.clone(), partner0.clone(), rng0.clone());
    let mut prods = Vec::new();
    let mut prods_u = Vec::new();
    let o = {
        let mut ctx = Ctx { tab, al: &mut *al, params: pc, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
        exec_step(p, own, partner, &mut ctx, rng, &mut prods)
    };
    let ou = {
        let mut ctx = Ctx { tab, al: &mut *al2, params: pu, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
        exec_step(&mut q, &mut own_u, &mut partner_u, &mut ctx, &mut rng_u, &mut prods_u)
    };
    // strings, products, outcome and draws: the constraints never change them within a step
    assert_eq!(o, ou, "outcome");
    assert_eq!(own.raw(), own_u.raw(), "own strand");
    assert_eq!(partner.raw(), partner_u.raw(), "partner strand");
    assert_eq!(prods, prods_u, "products");
    assert_eq!(*rng, rng_u, "generator state");
    // expected pointers
    let ip = p0.get(I);
    let c = sym_at(&own0, &partner0, p0.side[I], ip);
    let m = sym_at(&own0, &partner0, p0.side[I], ip + 1);
    let bump_i = |x: &Pointers| {
        let mut e = x.clone();
        e.pos[I][x.side[I] as usize] += 1;
        e
    };
    let mut exp = q.clone();
    match c {
        b'^' => {
            let t = match m {
                b'A' => I,
                b'B' => R,
                b'C' => W,
                _ => F,
            };
            if fixed_side(pointers, t).is_some() {
                exp = bump_i(&p0); // rule 2: no toggle; I advances on its own side
                fired.caret_held += 1;
            }
        }
        b'>' => {
            let t = match m {
                b'B' => R,
                b'C' => W,
                _ => I,
            };
            if let Some(s) = fixed_side(pointers, t) {
                if p0.side[F] != s {
                    exp = bump_i(&p0); // rule 3: F on the other side: nothing
                    fired.jump_held += 1;
                } else {
                    fired.jump_fixed_ok += 1;
                }
            }
        }
        b'$' => {
            if let Some(s) = fixed_side(pointers, F) {
                if q.side[F] != s {
                    // rule 4: F would change side: F unchanged (both positions and side)
                    exp.side[F] = p0.side[F];
                    exp.pos[F] = p0.pos[F];
                    fired.dollar_held += 1;
                }
            }
        }
        _ => {}
    }
    if matches!(o, Outcome::ActiveDestroyed | Outcome::PassiveDestroyed) {
        for k in 0..4 {
            if let Some(s) = fixed_side(pointers, k) {
                if exp.side[k] != s {
                    fired.destroyed_kept += 1;
                }
                exp.side[k] = s;
            }
        }
    }
    assert_eq!(*p, exp, "pointers after {:?} (constrained {:?}, unconstrained {:?}, before {:?})", c as char, p, q, p0);
    // (a) fixed pointers on their side
    for k in 0..4 {
        if let Some(s) = fixed_side(pointers, k) {
            assert_eq!(p.side[k], s, "fixed pointer {k} off its side");
        }
    }
    // (c) positions within the buffers
    for k in 0..4 {
        for sd in 0..2 {
            let v = p.pos[k][sd] as usize;
            assert!(v <= MAXL + 1, "position {v} of pointer {k} side {sd} past the buffer");
            let len = if sd == 1 { own.len() } else { partner.len() };
            fired.max_past_end = fired.max_past_end.max(v.saturating_sub(len) as u64);
        }
    }
    fired.steps += 1;
    o
}

fn rand_seq(rng: &mut Xoshiro, n: usize) -> Vec<u8> {
    (0..n).map(|_| KEY[((rng.next_f64() * NSYM as f64) as usize).min(NSYM - 1)]).collect()
}

fn mutant(rng: &mut Xoshiro, s: &[u8]) -> Vec<u8> {
    let mut v = Vec::new();
    for &c in s {
        let r = rng.next_f64();
        if r < 0.03 {
            continue; // deletion
        }
        if r < 0.06 {
            v.push(KEY[((rng.next_f64() * NSYM as f64) as usize).min(NSYM - 1)]);
        } else {
            v.push(c);
        }
        if rng.next_f64() < 0.03 {
            v.push(KEY[((rng.next_f64() * NSYM as f64) as usize).min(NSYM - 1)]);
        }
    }
    v
}

fn designs() -> Vec<Vec<u8>> {
    let mut v = Vec::new();
    for f in ["designs/evolved.txt", "designs/cross.txt"] {
        let t = std::fs::read_to_string(f).unwrap_or_default();
        for w in t.split_whitespace().collect::<Vec<_>>().chunks(3) {
            if w.len() == 3 {
                v.push(w[2].as_bytes().to_vec());
            }
        }
    }
    assert!(v.len() >= 5, "designs not found (run from the repository root)");
    v
}

#[test]
fn pointers_properties() {
    let tab = Table::new();
    let (mut al, mut al2, mut alb) = (Aligner::new(), Aligner::new(), Aligner::new());
    let base = designs();
    let mut g = Xoshiro::new(20261213);
    let mut fired = Fired::default();
    let mut per_cond = vec![0u64; 324];
    let mut comp = Vec::new();
    let target: u64 = std::env::var("POINTERS_REACTIONS").ok().and_then(|v| v.parse().ok()).unwrap_or(100_000);
    while fired.reactions < target {
        let ci = ((g.next_f64() * 324.0) as usize).min(323);
        let (cond, wend, fend) = (ci / 4, ci % 2 == 1, ci / 2 % 2 == 1);
        let pointers = [(cond / 27 % 3) as u8, (cond / 9 % 3) as u8, (cond / 3 % 3) as u8, (cond % 3) as u8];
        let mutate = if g.next_f64() < 0.5 { 0.0 } else { 0.01 };
        let pc = params_f(pointers, wend, fend, mutate);
        let pu = params([2; 4], false, mutate);
        // a bindable pair: random, a mutant of a design, or a design; itself or another
        let pick = |g: &mut Xoshiro| -> Vec<u8> {
            let r = g.next_f64();
            if r < 0.5 {
                let n = 10 + (g.next_f64() * 71.0) as usize;
                rand_seq(g, n.min(80))
            } else if r < 0.9 {
                let b = &base[((g.next_f64() * base.len() as f64) as usize).min(base.len() - 1)];
                mutant(g, b)
            } else {
                base[((g.next_f64() * base.len() as f64) as usize).min(base.len() - 1)].clone()
            }
        };
        let x = pick(&mut g);
        let y = if g.next_f64() < 0.5 { x.clone() } else { pick(&mut g) };
        if x.is_empty() || y.is_empty() {
            continue;
        }
        let sw = smol::bind_align(&x, &y, &mut alb, &tab, &mut comp);
        if smol::align::bind_prob_rule(&sw, 0, 0.0) <= 0.0 {
            continue;
        }
        let (act_is_x, act_idx, pas_idx) = if sw.s1 >= sw.s2 { (true, sw.s1, sw.s2) } else { (false, sw.s2, sw.s1) };
        let mut own = Strand::new(if act_is_x { &x } else { &y }, MAXL);
        let mut partner = Strand::new(if act_is_x { &y } else { &x }, MAXL);
        let mut p = Pointers::at_bind_with(act_idx, pas_idx, &pc, own.len(), partner.len());
        assert_eq!(p, expected_bind(pointers, wend, fend, act_idx, pas_idx, own.len(), partner.len()), "binding (rule 1 / WEND / FEND)");
        let mut rng = Xoshiro::new(1 + fired.reactions);
        for _ in 0..STEPS {
            let o = step(pointers, &pc, &pu, &tab, &mut al, &mut al2, &mut p, &mut own, &mut partner, &mut rng, &mut fired);
            if o != Outcome::Continue {
                break;
            }
        }
        fired.reactions += 1;
        per_cond[ci] += 1;
    }
    let lo = per_cond.iter().min().unwrap();
    println!("POINTERS properties: {} reactions, {} steps over 81 conditions x WEND 0/1 x FEND 0/1 (min {lo} per cell); rules fired: {:?}", fired.reactions, fired.steps, fired);
    assert!(*lo > 0, "a condition was never sampled");
    assert!(fired.caret_held > 0 && fired.jump_held > 0 && fired.jump_fixed_ok > 0 && fired.dollar_held > 0, "a rule never fired");
}

// ---- hand-made cases, one per rule ----

/// Run one instruction of `own` (I at `ip` on own) bound to `partner` with these pointers.
fn one(pointers: [u8; 4], own: &[u8], partner: &[u8], p: &mut Pointers) -> (Outcome, Strand, Strand) {
    let tab = Table::new();
    let mut al = Aligner::new();
    let pc = params(pointers, false, 0.0);
    let (mut o, mut q) = (Strand::new(own, MAXL), Strand::new(partner, MAXL));
    let mut ctx = Ctx { tab: &tab, al: &mut al, params: &pc, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
    let mut rng = Xoshiro::new(1);
    let out = exec_step(p, &mut o, &mut q, &mut ctx, &mut rng, &mut Vec::new());
    (out, o, q)
}

fn at(i: u32, own_side: [u32; 4], partner_side: [u32; 4], side: [u8; 4]) -> Pointers {
    let mut p = Pointers { pos: [[0, 0]; 4], side };
    for k in 0..4 {
        p.pos[k] = [partner_side[k], own_side[k]];
    }
    p.pos[I][side[I] as usize] = i;
    p
}

#[test]
fn rule1_binding_and_wend() {
    let pc = params([1, 0, 0, 2], false, 0.0);
    let p = Pointers::at_bind_with(3, 5, &pc, 10, 20);
    assert_eq!(p.side, [1, 0, 0, 1]);
    assert_eq!(p.pos, [[5, 3]; 4]);
    let pc = params([2, 2, 0, 2], true, 0.0);
    let p = Pointers::at_bind_with(3, 5, &pc, 10, 20);
    assert_eq!(p.side, [1, 1, 0, 1]);
    assert_eq!(p.pos[W], [20, 3], "WEND: W fixed on the partner starts at the partner's end");
    let pc = params([2, 2, 1, 2], true, 0.0);
    assert_eq!(Pointers::at_bind_with(3, 5, &pc, 10, 20).pos[W], [5, 10]);
    let pc = params([2, 2, 2, 2], true, 0.0);
    assert_eq!(Pointers::at_bind_with(3, 5, &pc, 10, 20), Pointers::at_bind(3, 5), "WEND acts on a fixed W only");
    assert_eq!(Pointers::at_bind_with(3, 5, &params([2; 4], false, 0.0), 10, 20), Pointers::at_bind(3, 5));
}

#[test]
fn fend_alone_and_with_wend() {
    // F fixed on own, FEND: F at own's end; W toggleable, untouched
    let p = Pointers::at_bind_with(3, 5, &params_f([2, 2, 2, 1], false, true, 0.0), 10, 20);
    assert_eq!((p.side, p.pos[F], p.pos[W]), ([1, 1, 1, 1], [5, 10], [5, 3]));
    // F fixed on the partner: the partner's end
    let p = Pointers::at_bind_with(3, 5, &params_f([2, 2, 2, 0], false, true, 0.0), 10, 20);
    assert_eq!((p.side[F], p.pos[F]), (0, [20, 3]));
    // both: W fixed on the partner, F fixed on own, WEND and FEND
    let p = Pointers::at_bind_with(3, 5, &params_f([2, 2, 0, 1], true, true, 0.0), 10, 20);
    assert_eq!((p.side, p.pos[W], p.pos[F]), ([1, 1, 0, 1], [20, 3], [5, 10]));
    // FEND acts on a fixed F only; WEND alone leaves F at the binding site
    assert_eq!(Pointers::at_bind_with(3, 5, &params_f([2, 2, 1, 2], false, true, 0.0), 10, 20), Pointers { pos: [[5, 3]; 4], side: [1, 1, 1, 1] });
    assert_eq!(Pointers::at_bind_with(3, 5, &params_f([2; 4], true, true, 0.0), 10, 20), Pointers::at_bind(3, 5));
    assert_eq!(Pointers::at_bind_with(3, 5, &params_f([2, 2, 1, 1], true, false, 0.0), 10, 20).pos[F], [5, 3]);
    // an end-started F used by `%`: a cut at one past the last symbol cuts nothing (I advances)
    let mut p = at(0, [0, 0, 0, 3], [0; 4], [1, 1, 1, 1]);
    let (o, own, _) = one([2, 2, 2, 1], b"%XX", b"ABCD", &mut p);
    assert_eq!((o, own.len(), p.pos[I]), (Outcome::Continue, 3, [0, 1]));
}

#[test]
fn rule2_caret() {
    // ^B with R fixed on the partner: R keeps its side, I advances
    let mut p = at(0, [0; 4], [0; 4], [1, 0, 1, 1]);
    one([2, 0, 2, 2], b"^BXX", b"XXXX", &mut p);
    assert_eq!((p.side, p.pos[I]), ([1, 0, 1, 1], [0, 1]));
    // the same toggles R under 2222
    let mut p = at(0, [0; 4], [0; 4], [1, 0, 1, 1]);
    one([2; 4], b"^BXX", b"XXXX", &mut p);
    assert_eq!(p.side, [1, 1, 1, 1]);
    // ^A with I fixed on its own strand: no toggle, I advances on its own strand
    let mut p = at(0, [0; 4], [7; 4], [1, 1, 1, 1]);
    one([1, 2, 2, 2], b"^AXX", b"XXXXXXXXXX", &mut p);
    assert_eq!((p.side[I], p.pos[I]), (1, [7, 1]));
    // ^X (anything else) aimed at a fixed F
    let mut p = at(0, [0; 4], [0; 4], [1, 1, 1, 0]);
    one([2, 2, 2, 0], b"^QXX", b"XXXX", &mut p);
    assert_eq!(p.side[F], 0);
}

#[test]
fn rule3_jump() {
    // >B, R fixed on the partner, F on own: nothing to R
    let mut p = at(0, [0, 0, 0, 3], [0, 2, 0, 0], [1, 0, 1, 1]);
    one([2, 0, 2, 2], b">BXX", b"XXXX", &mut p);
    assert_eq!((p.side[R], p.pos[R]), (0, [2, 0]));
    assert_eq!(p.pos[I], [0, 1]);
    // >B, R fixed on the partner, F on the partner: R moves to F
    let mut p = at(0, [0; 4], [0, 2, 0, 3], [1, 0, 1, 0]);
    one([2, 0, 2, 2], b">BXX", b"XXXX", &mut p);
    assert_eq!((p.side[R], p.pos[R]), (0, [3, 0]));
    // >A (a jump), I fixed on own, F on the partner: I just advances
    let mut p = at(0, [0; 4], [0, 0, 0, 3], [1, 1, 1, 0]);
    one([1, 2, 2, 2], b">AXX", b"XXXX", &mut p);
    assert_eq!((p.side[I], p.pos[I]), (1, [0, 1]));
    // the same jump under 2222 goes to the partner (then advances there)
    let mut p = at(0, [0; 4], [0, 0, 0, 3], [1, 1, 1, 0]);
    one([2; 4], b">AXX", b"XXXX", &mut p);
    assert_eq!((p.side[I], p.pos[I][0]), (0, 4));
}

#[test]
fn rule4_dollar() {
    // `$` with no label: F fixed on the partner, I on own: F unchanged
    let mut p = at(2, [0, 0, 0, 0], [0, 0, 0, 5], [1, 1, 1, 0]);
    one([2, 2, 2, 0], b"XX$=XX", b"XXXXXXXX", &mut p);
    assert_eq!((p.side[F], p.pos[F]), (0, [5, 0]));
    assert_eq!(p.pos[I], [0, 3]);
    // F fixed on own, I on own: F goes to I as now
    let mut p = at(2, [0, 0, 0, 0], [0, 0, 0, 5], [1, 1, 1, 1]);
    one([2, 2, 2, 1], b"XX$=XX", b"XXXXXXXX", &mut p);
    assert_eq!((p.side[F], p.pos[F]), (1, [5, 2]));
    // toggleable F: moved to own as now
    let mut p = at(2, [0, 0, 0, 0], [0, 0, 0, 5], [1, 1, 1, 0]);
    one([2; 4], b"XX$=XX", b"XXXXXXXX", &mut p);
    assert_eq!((p.side[F], p.pos[F]), (1, [5, 2]));
}

#[test]
fn rule5_destroyed_keeps_fixed_sides() {
    // `%` with F at 0 on the partner cuts the whole partner: PassiveDestroyed; unfixed pointers
    // go to own as before, the fixed ones keep their side
    let mut p = at(0, [0; 4], [0; 4], [1, 0, 0, 0]);
    let (o, _, q) = one([2, 0, 2, 0], b"%XX", b"ABCD", &mut p);
    assert_eq!(o, Outcome::PassiveDestroyed);
    assert!(q.is_empty());
    assert_eq!(p.side, [1, 0, 1, 0]);
    let mut p = at(0, [0; 4], [0; 4], [1, 0, 0, 0]);
    one([2; 4], b"%XX", b"ABCD", &mut p);
    assert_eq!(p.side, [1, 1, 1, 1]);
}
