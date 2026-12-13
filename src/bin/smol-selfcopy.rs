//! Self-copy probe: World::can_self_copy (the PARASITEFREE probe) for each sequence on stdin.
//!
//!   smol-selfcopy [--strict] CONF < sequences
//!
//! CONF supplies the chemistry (BINDLEN, MAXLEN and the rest; agents are ignored). Prints one
//! line per sequence: 1 (it copies itself) or 0, then the sequence.
//!
//! --strict: net gain (more than 2 copies among final active, final passive and released), the
//! PFSTRICT 1 probe. Without it the CONF's PFSTRICT decides (default 0: any released copy).

use smol::config::Config;
use smol::world::{Observer, World};
use std::io::{BufRead, Write};

struct Nop;
impl Observer for Nop {
    fn new_species(&mut self, _: u32, _: u64, _: i64, _: i64, _: &[u8]) {}
    fn product(&mut self, _: u32, _: u32, _: u32, _: bool) {}
}

fn main() {
    let mut args: Vec<String> = std::env::args().collect();
    let strict = args.iter().any(|a| a == "--strict");
    args.retain(|a| a != "--strict");
    if args.len() != 2 {
        eprintln!("usage: smol-selfcopy [--strict] CONF < sequences");
        std::process::exit(1);
    }
    let text = std::fs::read_to_string(&args[1]).unwrap_or_else(|e| panic!("{}: {e}", args[1]));
    let mut cfg = Config::parse(&text).unwrap_or_else(|e| panic!("{}: {e}", args[1]));
    // the probe needs only the chemistry: a plain empty grid
    cfg.agents.clear();
    cfg.vesicles = false;
    let mut w = World::new(&cfg, &mut Nop).unwrap_or_else(|e| panic!("{e}"));
    if strict {
        w.set_selfcopy_strict(true);
    }
    let out = std::io::stdout();
    let mut o = std::io::BufWriter::new(out.lock());
    for l in std::io::stdin().lock().lines() {
        let l = l.unwrap();
        let s = l.trim();
        if s.is_empty() {
            continue;
        }
        writeln!(o, "{}\t{s}", w.self_copies(s.as_bytes()) as u8).unwrap();
    }
}
