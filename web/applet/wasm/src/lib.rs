//! Stringmol reaction applet: one reaction between two molecules, traced step by step, using
//! smol's own reaction engine (the same code as `smol-react` and the simulator), compiled to
//! WebAssembly. No wasm-bindgen: the page calls plain exports.
//!
//!   sm_alloc(n) -> ptr            a buffer for the input text
//!   sm_react(ptr, n) -> ptr       runs the reaction; returns a buffer: 4-byte little-endian
//!                                 length, then JSON
//!   sm_screen(ptr, n) -> ptr      runs one condition over many seeds (no trace); same return
//!   sm_free(ptr, n)               releases a buffer
//!
//! sm_react input, one field per line: molecule A, molecule B, seed, max steps, mutation rate,
//! POINTERS (four digits I R W F: 0 = fixed on the partner's strand, 1 = fixed on the executing
//! molecule's own strand, 2 = toggleable; default 2222), POINTERS_WEND (0/1), POINTERS_FEND (0/1),
//! COMPAT_DELETION (0/1), START0 (0/1: applet-only proposal, not in smol: every pointer starts at
//! position 0 of each strand instead of the binding site).
//! As `smol-react`: A initiates; the molecule whose alignment starts later is active; mutation off
//! by default; the reaction is run whatever P(bind) is (P(bind) is reported).
//!
//! sm_screen input: A, B, POINTERS, WEND, FEND, COMPAT, START0, number of seeds, max steps. Seeds
//! 1..=n, mutation off. A seed passes (as experiments/tango/screen.py): the reaction ends before
//! the step cap, an exact copy of A or B is among the products, and more than 2 exact copies of A
//! or B are among the products and the two final reactants (net gain).

use smol::align::Aligner;
use smol::reaction::{exec_step, pin_sides, ChemParams, Ctx, Outcome, Pointers, Strand};
use smol::rng::{Rng, Xoshiro};
use smol::symbols::Table;
use std::fmt::Write;

#[no_mangle]
pub extern "C" fn sm_alloc(n: usize) -> *mut u8 {
    let mut v = Vec::<u8>::with_capacity(n.max(1));
    let p = v.as_mut_ptr();
    std::mem::forget(v);
    p
}

/// # Safety
/// `p` and `n` must come from `sm_alloc` (or a buffer returned by an export, with its full size).
#[no_mangle]
pub unsafe extern "C" fn sm_free(p: *mut u8, n: usize) {
    drop(Vec::from_raw_parts(p, 0, n.max(1)));
}

unsafe fn reply(p: *const u8, n: usize, f: fn(&str) -> String) -> *mut u8 {
    let input = std::slice::from_raw_parts(p, n);
    let text = String::from_utf8_lossy(input).into_owned();
    let json = f(&text);
    let mut out = Vec::with_capacity(json.len() + 4);
    out.extend_from_slice(&(json.len() as u32).to_le_bytes());
    out.extend_from_slice(json.as_bytes());
    let ptr = out.as_mut_ptr();
    std::mem::forget(out);
    ptr
}

/// # Safety
/// `p` must point to `n` readable bytes from `sm_alloc`.
#[no_mangle]
pub unsafe extern "C" fn sm_react(p: *const u8, n: usize) -> *mut u8 {
    reply(p, n, run_text)
}

/// # Safety
/// `p` must point to `n` readable bytes from `sm_alloc`.
#[no_mangle]
pub unsafe extern "C" fn sm_screen(p: *const u8, n: usize) -> *mut u8 {
    reply(p, n, screen_text)
}

/// Reaction settings beyond the molecules.
#[derive(Clone, Copy)]
pub struct Opts {
    pub pointers: [u8; 4],
    pub wend: bool,
    pub fend: bool,
    pub compat: bool,
    pub start0: bool,
}

impl Default for Opts {
    fn default() -> Self {
        Opts { pointers: [2; 4], wend: false, fend: false, compat: false, start0: false }
    }
}

fn parse_pointers(s: &str) -> Option<[u8; 4]> {
    let b = s.as_bytes();
    if b.len() != 4 || !b.iter().all(|c| (b'0'..=b'2').contains(c)) {
        return None;
    }
    Some([b[0] - b'0', b[1] - b'0', b[2] - b'0', b[3] - b'0'])
}

fn flag(f: &[&str], i: usize) -> bool {
    f.get(i).map(|s| *s == "1").unwrap_or(false)
}

fn params(o: &Opts, mutate: f32) -> ChemParams {
    ChemParams {
        maxl: 2000,
        mutate,
        compat_deletion_skip: o.compat,
        codon: None,
        translate_stop: false,
        qsearch: false,
        pin: pin_sides(o.pointers),
        pinned: o.pointers != [2; 4],
        wend: o.wend,
        fend: o.fend,
    }
}

fn start_ptrs(act_idx: usize, pas_idx: usize, params: &ChemParams, o: &Opts, own_len: usize, pas_len: usize) -> Pointers {
    let mut p = Pointers::at_bind_with(act_idx, pas_idx, params, own_len, pas_len);
    if o.start0 {
        for k in 0..4 {
            // WEND / FEND still put a fixed W / F at the end of its strand
            let keep_end = (k == 2 && params.wend || k == 3 && params.fend) && params.pin[k].is_some();
            if !keep_end {
                p.pos[k] = [0, 0];
            }
        }
    }
    p
}

/// The JSON result for an input text (also used by the native test binary).
pub fn run_text(text: &str) -> String {
    let f: Vec<&str> = text.lines().map(|l| l.trim()).collect();
    let a = f.first().copied().unwrap_or("");
    let b = f.get(1).copied().unwrap_or("");
    let seed: u64 = f.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
    let maxsteps: usize = f.get(3).and_then(|s| s.parse().ok()).unwrap_or(5000).min(100_000);
    let mutate: f32 = f.get(4).and_then(|s| s.parse().ok()).unwrap_or(0.0);
    let pointers = match f.get(5).filter(|s| !s.is_empty()) {
        None => [2; 4],
        Some(s) => match parse_pointers(s) {
            Some(p) => p,
            None => return format!("{{\"error\":{}}}", js(b"POINTERS is four digits 0-2 (I R W F)")),
        },
    };
    let o = Opts { pointers, wend: flag(&f, 6), fend: flag(&f, 7), compat: flag(&f, 8), start0: flag(&f, 9) };
    run(a.as_bytes(), b.as_bytes(), seed, maxsteps, mutate, &o)
}

fn js(s: &[u8]) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for &c in s {
        match c {
            b'"' => o.push_str("\\\""),
            b'\\' => o.push_str("\\\\"),
            0x20..=0x7e => o.push(c as char),
            _ => {
                let _ = write!(o, "\\u{:04x}", c);
            }
        }
    }
    o.push('"');
    o
}

fn check(tab: &Table, a: &[u8], b: &[u8]) -> Option<String> {
    for (name, s) in [("A", a), ("B", b)] {
        if s.is_empty() {
            return Some(format!("{{\"error\":{}}}", js(format!("molecule {name} is empty").as_bytes())));
        }
        if let Some(&c) = s.iter().find(|&&c| tab.index[c as usize] < 0) {
            return Some(format!("{{\"error\":{}}}", js(format!("molecule {name}: '{}' is not a Stringmol symbol", c as char).as_bytes())));
        }
    }
    None
}

fn ptr_json(out: &mut String, ptr: &Pointers) {
    out.push_str(",\"ptr\":[");
    for k in 0..4 {
        if k > 0 {
            out.push(',');
        }
        let s = ptr.side[k] as usize;
        let _ = write!(out, "[{},{},{}]", ptr.side[k], ptr.pos[k][s], ptr.pos[k][1 - s]);
    }
    out.push(']');
}

pub fn run(a: &[u8], b: &[u8], seed: u64, maxsteps: usize, mutate: f32, o: &Opts) -> String {
    let tab = Table::new();
    if let Some(e) = check(&tab, a, b) {
        return e;
    }
    let mut out = String::new();
    let mut al = Aligner::new();
    let params = params(o, mutate);
    // the same chemistry without the pointer rules: run one step from the same state to see
    // which pointers a rule held back
    let free = ChemParams { pin: [None; 4], pinned: false, wend: false, fend: false, ..params };
    let (p, sw) = smol::bind_probability_rule(a, b, 0, 0.0, &mut al, &tab);
    let act_is_a = sw.s1 >= sw.s2;
    let (act_idx, pas_idx) = if act_is_a { (sw.s1, sw.s2) } else { (sw.s2, sw.s1) };
    let (act, pas) = if act_is_a { (a, b) } else { (b, a) };
    let mut own = Strand::new(act, params.maxl);
    let mut partner = Strand::new(pas, params.maxl);
    let mut ptr = start_ptrs(act_idx, pas_idx, &params, o, own.len(), partner.len());
    let mut rng = Xoshiro::new(seed);
    let mut products: Vec<Vec<u8>> = Vec::new();

    let _ = write!(
        out,
        "{{\"pbind\":{:.6},\"score\":{:.4},\"align\":[{},{},{},{}],\"active\":\"{}\",\"seed\":{},\"mutate\":{},\"pointers\":\"{}{}{}{}\",\"trace\":[",
        p, sw.score, sw.s1, sw.e1, sw.s2, sw.e2, if act_is_a { "A" } else { "B" }, seed, mutate,
        o.pointers[0], o.pointers[1], o.pointers[2], o.pointers[3]
    );
    let mut last_own: Vec<u8> = Vec::new();
    let mut last_pas: Vec<u8> = Vec::new();
    let mut nprod_seen = 0;
    let mut steps = 0;
    let mut end = "ran out of steps";
    let traced = maxsteps.min(20_000);
    let mut blocked: Vec<usize> = Vec::new();
    loop {
        // state before this step (or the final state when the loop ends)
        if steps <= traced {
            if steps > 0 {
                out.push(',');
            }
            let op = if ptr.side[0] == 1 { own.at(ptr.get(0)) } else { partner.at(ptr.get(0)) };
            let _ = write!(out, "{{\"t\":{},\"op\":{}", steps, js(&[if op == 0 { b'0' } else { op }]));
            ptr_json(&mut out, &ptr);
            if steps == 0 || own.seq() != last_own.as_slice() {
                last_own = own.seq().to_vec();
                let _ = write!(out, ",\"own\":{}", js(&last_own));
            }
            if steps == 0 || partner.seq() != last_pas.as_slice() {
                last_pas = partner.seq().to_vec();
                let _ = write!(out, ",\"pas\":{}", js(&last_pas));
            }
            if nprod_seen < products.len() {
                out.push_str(",\"made\":[");
                for (i, s) in products[nprod_seen..].iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    out.push_str(&js(s));
                }
                out.push(']');
                nprod_seen = products.len();
            }
            if !blocked.is_empty() {
                // the previous step: pointers the rules kept from moving or changing side
                out.push_str(",\"blk\":[");
                for (i, k) in blocked.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    let _ = write!(out, "{k}");
                }
                out.push(']');
            }
            out.push('}');
        }
        if steps >= maxsteps {
            break;
        }
        blocked.clear();
        let shadow = if params.pinned && steps < traced {
            let (mut p2, mut o2, mut q2, mut r2, mut pr2) = (ptr.clone(), own.clone(), partner.clone(), rng.clone(), Vec::new());
            let mut c2 = Ctx { tab: &tab, al: &mut al, params: &free, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
            exec_step(&mut p2, &mut o2, &mut q2, &mut c2, &mut r2 as &mut dyn Rng, &mut pr2);
            Some(p2)
        } else {
            None
        };
        let o_ = {
            let mut ctx = Ctx { tab: &tab, al: &mut al, params: &params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
            exec_step(&mut ptr, &mut own, &mut partner, &mut ctx, &mut rng as &mut dyn Rng, &mut products)
        };
        if let Some(p2) = shadow {
            for k in 0..4 {
                if ptr.side[k] != p2.side[k] || ptr.get(k) != p2.get(k) {
                    blocked.push(k);
                }
            }
        }
        steps += 1;
        match o_ {
            Outcome::Continue => continue,
            Outcome::Ended => end = "unbound normally",
            Outcome::ActiveDestroyed => end = "active destroyed",
            Outcome::PassiveDestroyed => end = "passive destroyed",
        }
        // record the final state, then stop
        if steps <= traced {
            out.push(',');
            let _ = write!(out, "{{\"t\":{},\"op\":\"\"", steps);
            ptr_json(&mut out, &ptr);
            let _ = write!(out, ",\"own\":{},\"pas\":{}", js(own.seq()), js(partner.seq()));
            if !blocked.is_empty() {
                let b: Vec<String> = blocked.iter().map(|k| k.to_string()).collect();
                let _ = write!(out, ",\"blk\":[{}]", b.join(","));
            }
            if nprod_seen < products.len() {
                out.push_str(",\"made\":[");
                for (i, s) in products[nprod_seen..].iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    out.push_str(&js(s));
                }
                out.push(']');
            }
            out.push('}');
        }
        break;
    }
    out.push_str("],");
    let _ = write!(out, "\"steps\":{},\"end\":{},\"truncated\":{},", steps, js(end.as_bytes()), steps > traced);
    out.push_str("\"products\":[");
    for (i, s) in products.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        out.push_str(&js(s));
    }
    let fa = if end == "active destroyed" { b"-".to_vec() } else { own.seq().to_vec() };
    let fp = if end == "passive destroyed" { b"-".to_vec() } else { partner.seq().to_vec() };
    let _ = write!(out, "],\"final_active\":{},\"final_passive\":{}}}", js(&fa), js(&fp));
    out
}

/// One reaction, no trace: (ended before the cap, products, final active, final passive)
fn quick(a: &[u8], b: &[u8], seed: u64, maxsteps: usize, o: &Opts, tab: &Table, al: &mut Aligner) -> (bool, Vec<Vec<u8>>, Vec<u8>, Vec<u8>) {
    let params = params(o, 0.0);
    let (_, sw) = smol::bind_probability_rule(a, b, 0, 0.0, al, tab);
    let act_is_a = sw.s1 >= sw.s2;
    let (act_idx, pas_idx) = if act_is_a { (sw.s1, sw.s2) } else { (sw.s2, sw.s1) };
    let (act, pas) = if act_is_a { (a, b) } else { (b, a) };
    let mut own = Strand::new(act, params.maxl);
    let mut partner = Strand::new(pas, params.maxl);
    let mut ptr = start_ptrs(act_idx, pas_idx, &params, o, own.len(), partner.len());
    let mut rng = Xoshiro::new(seed);
    let mut products = Vec::new();
    let mut ctx = Ctx { tab, al, params: &params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
    for _ in 0..maxsteps {
        ctx.cut_partner = 0;
        match exec_step(&mut ptr, &mut own, &mut partner, &mut ctx, &mut rng as &mut dyn Rng, &mut products) {
            Outcome::Continue => continue,
            Outcome::Ended => return (true, products, own.seq().to_vec(), partner.seq().to_vec()),
            Outcome::ActiveDestroyed => return (true, products, Vec::new(), partner.seq().to_vec()),
            Outcome::PassiveDestroyed => return (true, products, own.seq().to_vec(), Vec::new()),
        }
    }
    (false, products, own.seq().to_vec(), partner.seq().to_vec())
}

pub fn screen_text(text: &str) -> String {
    let f: Vec<&str> = text.lines().map(|l| l.trim()).collect();
    let a = f.first().copied().unwrap_or("").as_bytes();
    let b = f.get(1).copied().unwrap_or("").as_bytes();
    let Some(pointers) = f.get(2).and_then(|s| parse_pointers(s)) else {
        return format!("{{\"error\":{}}}", js(b"POINTERS is four digits 0-2"));
    };
    let o = Opts { pointers, wend: flag(&f, 3), fend: flag(&f, 4), compat: flag(&f, 5), start0: flag(&f, 6) };
    let nseeds: u64 = f.get(7).and_then(|s| s.parse().ok()).unwrap_or(20).clamp(1, 100);
    let maxsteps: usize = f.get(8).and_then(|s| s.parse().ok()).unwrap_or(5000).clamp(1, 100_000);
    let tab = Table::new();
    if let Some(e) = check(&tab, a, b) {
        return e;
    }
    let mut al = Aligner::new();
    let (p, _) = smol::bind_probability_rule(a, b, 0, 0.0, &mut al, &tab);
    let (mut pass, mut capped, mut noprod) = (0, 0, 0);
    for seed in 1..=nseeds {
        let (ended, prods, fa, fp) = quick(a, b, seed, maxsteps, &o, &tab, &mut al);
        let exact = |s: &Vec<u8>| s.as_slice() == a || s.as_slice() == b;
        let copy = prods.iter().any(exact);
        let n = prods.iter().filter(|s| exact(s)).count() + exact(&fa) as usize + exact(&fp) as usize;
        if !ended {
            capped += 1;
        } else if prods.is_empty() {
            noprod += 1;
        }
        if ended && copy && n > 2 {
            pass += 1;
        }
    }
    format!("{{\"pbind\":{:.6},\"n\":{},\"pass\":{},\"capped\":{},\"noprod\":{}}}", p, nseeds, pass, capped, noprod)
}
