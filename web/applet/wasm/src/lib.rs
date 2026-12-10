//! Stringmol reaction applet: one reaction between two molecules, traced step by step, using
//! smol's own reaction engine (the same code as `smol-react` and the simulator), compiled to
//! WebAssembly. No wasm-bindgen: the page calls three plain exports.
//!
//!   sm_alloc(n) -> ptr            a buffer for the input text
//!   sm_react(ptr, n) -> ptr     runs the reaction; returns a buffer: 4-byte little-endian length,
//!                              then JSON
//!   sm_free(ptr, n)               releases a buffer
//!
//! Input text, one field per line: molecule A, molecule B, seed, max steps, mutation rate.
//! As `smol-react`: A initiates; the molecule whose alignment starts later is active; mutation off
//! by default; the reaction is run whatever P(bind) is (P(bind) is reported).

use smol::align::Aligner;
use smol::reaction::{exec_step, ChemParams, Ctx, Outcome, Pointers, Strand};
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
/// `p` and `n` must come from `sm_alloc` (or a buffer returned by `sm_react`, with its full size).
#[no_mangle]
pub unsafe extern "C" fn sm_free(p: *mut u8, n: usize) {
    drop(Vec::from_raw_parts(p, 0, n.max(1)));
}

/// # Safety
/// `p` must point to `n` readable bytes from `sm_alloc`.
#[no_mangle]
pub unsafe extern "C" fn sm_react(p: *const u8, n: usize) -> *mut u8 {
    let input = std::slice::from_raw_parts(p, n);
    let text = String::from_utf8_lossy(input).into_owned();
    let json = run_text(&text);
    let mut out = Vec::with_capacity(json.len() + 4);
    out.extend_from_slice(&(json.len() as u32).to_le_bytes());
    out.extend_from_slice(json.as_bytes());
    let ptr = out.as_mut_ptr();
    std::mem::forget(out);
    ptr
}

/// The JSON result for an input text (also used by the native test binary).
pub fn run_text(text: &str) -> String {
    let f: Vec<&str> = text.lines().map(|l| l.trim()).collect();
    let a = f.first().copied().unwrap_or("");
    let b = f.get(1).copied().unwrap_or("");
    let seed: u64 = f.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
    let maxsteps: usize = f.get(3).and_then(|s| s.parse().ok()).unwrap_or(5000).min(100_000);
    let mutate: f32 = f.get(4).and_then(|s| s.parse().ok()).unwrap_or(0.0);
    run(a.as_bytes(), b.as_bytes(), seed, maxsteps, mutate)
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

pub fn run(a: &[u8], b: &[u8], seed: u64, maxsteps: usize, mutate: f32) -> String {
    let tab = Table::new();
    let mut out = String::new();
    // reject symbols outside the alphabet: they would be undefined in the score table
    for (name, s) in [("A", a), ("B", b)] {
        if s.is_empty() {
            return format!("{{\"error\":{}}}", js(format!("molecule {name} is empty").as_bytes()));
        }
        if let Some(&c) = s.iter().find(|&&c| tab.index[c as usize] < 0) {
            return format!("{{\"error\":{}}}", js(format!("molecule {name}: '{}' is not a Stringmol symbol", c as char).as_bytes()));
        }
    }
    let mut al = Aligner::new();
    let params = ChemParams { maxl: 2000, mutate, compat_deletion_skip: false, codon: None, translate_stop: false, qsearch: false };
    let (p, sw) = smol::bind_probability_rule(a, b, 0, 0.0, &mut al, &tab);
    let act_is_a = sw.s1 >= sw.s2;
    let (act_idx, pas_idx) = if act_is_a { (sw.s1, sw.s2) } else { (sw.s2, sw.s1) };
    let (act, pas) = if act_is_a { (a, b) } else { (b, a) };
    let mut ctx = Ctx { tab: &tab, al: &mut al, params: &params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
    let mut own = Strand::new(act, params.maxl);
    let mut partner = Strand::new(pas, params.maxl);
    let mut ptr = Pointers::at_bind(act_idx, pas_idx);
    let mut rng = Xoshiro::new(seed);
    let mut products: Vec<Vec<u8>> = Vec::new();

    let _ = write!(
        out,
        "{{\"pbind\":{:.6},\"score\":{:.4},\"align\":[{},{},{},{}],\"active\":\"{}\",\"seed\":{},\"mutate\":{},\"trace\":[",
        p, sw.score, sw.s1, sw.e1, sw.s2, sw.e2, if act_is_a { "A" } else { "B" }, seed, mutate
    );
    let mut last_own: Vec<u8> = Vec::new();
    let mut last_pas: Vec<u8> = Vec::new();
    let mut nprod_seen = 0;
    let mut steps = 0;
    let mut end = "ran out of steps";
    let traced = maxsteps.min(20_000);
    loop {
        // state before this step (or the final state when the loop ends)
        if steps <= traced {
            if steps > 0 {
                out.push(',');
            }
            let op = if ptr.side[0] == 1 { own.at(ptr.get(0)) } else { partner.at(ptr.get(0)) };
            let _ = write!(out, "{{\"t\":{},\"op\":{}", steps, js(&[if op == 0 { b'0' } else { op }]));
            out.push_str(",\"ptr\":[");
            for k in 0..4 {
                if k > 0 {
                    out.push(',');
                }
                let s = ptr.side[k] as usize;
                let _ = write!(out, "[{},{},{}]", ptr.side[k], ptr.pos[k][s], ptr.pos[k][1 - s]);
            }
            out.push(']');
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
            out.push('}');
        }
        if steps >= maxsteps {
            break;
        }
        ctx.cut_partner = 0;
        let o = exec_step(&mut ptr, &mut own, &mut partner, &mut ctx, &mut rng as &mut dyn Rng, &mut products);
        steps += 1;
        match o {
            Outcome::Continue => continue,
            Outcome::Ended => end = "unbound normally",
            Outcome::ActiveDestroyed => end = "active destroyed",
            Outcome::PassiveDestroyed => end = "passive destroyed",
        }
        // record the final state, then stop
        if steps <= traced {
            out.push(',');
            let _ = write!(out, "{{\"t\":{},\"op\":\"\",\"ptr\":[", steps);
            for k in 0..4 {
                if k > 0 {
                    out.push(',');
                }
                let s = ptr.side[k] as usize;
                let _ = write!(out, "[{},{},{}]", ptr.side[k], ptr.pos[k][s], ptr.pos[k][1 - s]);
            }
            out.push(']');
            let _ = write!(out, ",\"own\":{},\"pas\":{}", js(own.seq()), js(partner.seq()));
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
