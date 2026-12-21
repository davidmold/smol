//! Stringmol in the browser: smol's world simulator (the same `World` as the `smol` binary),
//! compiled to WebAssembly and run live in a Web Worker. One world per wasm instance. No
//! wasm-bindgen: the page calls plain exports.
//!
//!   ws_alloc(n) -> ptr          a buffer for input text
//!   ws_free(ptr, n)             releases a buffer
//!   ws_new(ptr, n) -> ptr       builds a world from a smol config (the text of a run.conf);
//!                               returns a reply (4-byte little-endian length, then JSON:
//!                               {"ok":true,"gx":..,"gy":..} or {"ok":false,"error":".."})
//!   ws_run(n) -> step           runs up to n steps (stops early when the world is empty)
//!   ws_frame() -> ptr           the grid, gx*gy u32 row-major: species id, bit 31 set when the
//!                               molecule is bound, 0 for an empty cell (a grid.snap frame)
//!   ws_info(k) -> ptr           reply JSON: step, molecules, bound, species alive, and the k
//!                               most abundant species (id, count, bound count, sequence)
//!   ws_cell(x, y) -> ptr        reply JSON: the molecule in a cell (sequence, species, bond)
//!
//! Every reply buffer is released with ws_free(ptr, 4 + length).
//! Output files (popdy, species, checkpoints) are not written; the run itself is the `smol`
//! binary's for the same config (PHASED 1 is thread-count independent, so one thread is exact).

use smol::config::Config;
use smol::world::{Bond, Observer, World};
use std::cell::RefCell;
use std::collections::HashMap;
use std::fmt::Write;

struct Nop;
impl Observer for Nop {
    fn new_species(&mut self, _: u32, _: u64, _: i64, _: i64, _: &[u8]) {}
    fn product(&mut self, _: u32, _: u32, _: u32, _: bool) {}
}

thread_local! {
    static WORLD: RefCell<Option<World>> = const { RefCell::new(None) };
    static FRAME: RefCell<Vec<u32>> = const { RefCell::new(Vec::new()) };
}

#[no_mangle]
pub extern "C" fn ws_alloc(n: usize) -> *mut u8 {
    let mut v = Vec::<u8>::with_capacity(n.max(1));
    let p = v.as_mut_ptr();
    std::mem::forget(v);
    p
}

/// # Safety
/// `p` and `n` must come from `ws_alloc` (or a reply, with its full size).
#[no_mangle]
pub unsafe extern "C" fn ws_free(p: *mut u8, n: usize) {
    drop(Vec::from_raw_parts(p, 0, n.max(1)));
}

fn reply(json: String) -> *mut u8 {
    let mut out = Vec::with_capacity(json.len() + 4);
    out.extend_from_slice(&(json.len() as u32).to_le_bytes());
    out.extend_from_slice(json.as_bytes());
    let ptr = out.as_mut_ptr();
    std::mem::forget(out);
    ptr
}

fn js(s: &[u8]) -> String {
    let mut o = String::from("\"");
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

/// Build a world from config text (as `smol run`).
pub fn new_world(text: &str) -> Result<World, String> {
    let cfg = Config::parse(text)?;
    if cfg.vesicles {
        return Err("VESICLES runs on the GPU only".into());
    }
    World::new(&cfg, &mut Nop)
}

/// # Safety
/// `p` must point to `n` readable bytes from `ws_alloc`.
#[no_mangle]
pub unsafe extern "C" fn ws_new(p: *const u8, n: usize) -> *mut u8 {
    let text = String::from_utf8_lossy(std::slice::from_raw_parts(p, n)).into_owned();
    match new_world(&text) {
        Ok(w) => {
            let (gx, gy) = (w.gx(), w.gy());
            WORLD.with(|c| *c.borrow_mut() = Some(w));
            reply(format!("{{\"ok\":true,\"gx\":{gx},\"gy\":{gy}}}"))
        }
        Err(e) => reply(format!("{{\"ok\":false,\"error\":{}}}", js(e.as_bytes()))),
    }
}

/// Run up to `n` steps; stops when the world is empty. Returns the step reached.
pub fn run(w: &mut World, n: u64) -> u64 {
    for _ in 0..n {
        if w.count() == 0 {
            break;
        }
        w.step(&mut Nop);
    }
    w.step
}

#[no_mangle]
pub extern "C" fn ws_run(n: u32) -> f64 {
    WORLD.with(|c| c.borrow_mut().as_mut().map_or(0.0, |w| run(w, n as u64) as f64))
}

/// A grid.snap frame of the world (output.rs frame_value).
pub fn frame(w: &World, out: &mut Vec<u32>) {
    out.clear();
    let mols = w.mols();
    out.extend(w.grid().iter().map(|&g| {
        if g == 0 {
            0
        } else {
            let m = &mols[(g - 1) as usize];
            m.species | if m.bond == Bond::Free { 0 } else { 0x8000_0000 }
        }
    }));
}

#[no_mangle]
pub extern "C" fn ws_frame() -> *const u32 {
    WORLD.with(|c| {
        FRAME.with(|f| {
            let mut f = f.borrow_mut();
            if let Some(w) = c.borrow().as_ref() {
                frame(w, &mut f);
            }
            f.as_ptr()
        })
    })
}

pub fn info(w: &World, k: usize) -> String {
    // species -> (count, bound, a representative molecule)
    let mut sp: HashMap<u32, (u32, u32, usize)> = HashMap::new();
    let (mut n, mut bound) = (0u32, 0u32);
    for (i, m) in w.mols().iter().enumerate() {
        if !m.alive {
            continue;
        }
        n += 1;
        let b = m.bond != Bond::Free;
        bound += b as u32;
        let e = sp.entry(m.species).or_insert((0, 0, i));
        e.0 += 1;
        e.1 += b as u32;
        // a bound molecule's strand can differ from its species' sequence mid-reaction, so the
        // sequence shown comes from a free molecule when there is one
        if !b && w.mols()[e.2].bond != Bond::Free {
            e.2 = i;
        }
    }
    let mut v: Vec<(u32, (u32, u32, usize))> = sp.iter().map(|(&s, &t)| (s, t)).collect();
    v.sort_unstable_by(|a, b| b.1 .0.cmp(&a.1 .0).then(a.0.cmp(&b.0)));
    let mut o = format!("{{\"step\":{},\"n\":{n},\"bound\":{bound},\"nspecies\":{},\"top\":[", w.step, v.len());
    for (j, (s, (c, b, i))) in v.iter().take(k).enumerate() {
        if j > 0 {
            o.push(',');
        }
        let _ = write!(o, "[{s},{c},{b},{}]", js(w.mols()[*i].strand.seq()));
    }
    o.push_str("]}");
    o
}

#[no_mangle]
pub extern "C" fn ws_info(k: u32) -> *mut u8 {
    WORLD.with(|c| reply(c.borrow().as_ref().map_or_else(|| "null".into(), |w| info(w, k as usize))))
}

pub fn cell(w: &World, x: usize, y: usize) -> String {
    if x >= w.gx() || y >= w.gy() {
        return "null".into();
    }
    let g = w.grid()[w.cell(x, y)];
    if g == 0 {
        return "null".into();
    }
    let m = &w.mols()[(g - 1) as usize];
    let (role, partner) = match &m.bond {
        Bond::Free => ("free", None),
        Bond::Active { partner, .. } => ("active", Some(*partner)),
        Bond::Passive { partner } => ("passive", Some(*partner)),
    };
    let mut o = format!("{{\"x\":{x},\"y\":{y},\"species\":{},\"seq\":{},\"bond\":\"{role}\"", m.species, js(m.strand.seq()));
    if let Some(p) = partner {
        let pm = &w.mols()[p];
        let _ = write!(o, ",\"partner\":{{\"x\":{},\"y\":{},\"species\":{},\"seq\":{}}}", pm.x, pm.y, pm.species, js(pm.strand.seq()));
    }
    o.push('}');
    o
}

#[no_mangle]
pub extern "C" fn ws_cell(x: u32, y: u32) -> *mut u8 {
    WORLD.with(|c| reply(c.borrow().as_ref().map_or_else(|| "null".into(), |w| cell(w, x as usize, y as usize))))
}
