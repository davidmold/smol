//! Mechanism replay (exploratory analysis tool, Dec 2026; experiments/mechpilot/README.md).
//!
//!   smol-mech CONF [--seeds K] [--seed0 S] [--maxsteps N] < PAIRS
//!
//! CONF is the run's config (run.conf, or a checkpoint's header): the chemistry is set up as the
//! world sets it up (POINTERS, COMPAT_DELETION, LANG, EXACT_P1, ...), but with mutation off.
//! PAIRS lines: `tag actseq passeq`, the logged active and passive of a productive reaction
//! (copies.tsv). Each pair is replayed K times (generator Xoshiro seeded S, S+1, ...), with the
//! logged active as active: the order (act, pas) is tried as initiator first, then (pas, act),
//! as the world assigns roles by alignment start; if neither gives the logged active, the row
//! says `role=x` and the reaction is not run.
//!
//! One TSV row per (pair, seed):
//!   tag seed role steps end prods codes ipath modes ncopy passes toggles ops actmod pasmod
//! - prods: each product in order: A (equals the active's start string), P (the passive's), or
//!   nLEN (other); `-` if none
//! - codes: each product's exec.tsv letters (I R W cut), as EXECLOG computes them in the world
//! - ipath: the sides I ran on, collapsed (a = active's own string, p = passive's)
//! - modes: `=` executions that read a symbol, by (R side, W side), e.g. pa:46
//! - passes: backward jumps of I within a side (loop iterations)
//! - toggles: pointers whose side a `^` changed (IRWF letters), `-` if none
//! - ops: counts of executed opcodes `$?^>%=}` in that order, comma-separated
//! - actmod / pasmod: 1 if that string at the end differs from its start (or was destroyed)
//! Ends: done (unbound normally), actx (active destroyed), pasx (passive destroyed), max.

use smol::align::Aligner;
use smol::config::Config;
use smol::output::exec_letters;
use smol::reaction::{exec_bits, exec_code, exec_step, ChemParams, Ctx, Outcome, Pointers, Strand};
use smol::rng::Xoshiro;
use smol::symbols::Table;
use std::io::{BufRead, Write};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: smol-mech CONF [--seeds K] [--seed0 S] [--maxsteps N] < PAIRS");
        std::process::exit(1);
    }
    let opt = |name: &str, dflt: u64| -> u64 {
        args.iter().position(|a| a == name).map(|i| args[i + 1].parse().expect(name)).unwrap_or(dflt)
    };
    let seeds = opt("--seeds", 5);
    let seed0 = opt("--seed0", 1);
    let maxsteps = opt("--maxsteps", 20000) as usize;
    let text = std::fs::read_to_string(&args[1]).expect("config file");
    let cfg = Config::parse(&text).unwrap_or_else(|e| {
        eprintln!("{}: {e}", args[1]);
        std::process::exit(1);
    });
    if cfg.twosided || cfg.strandcopy || cfg.translate || cfg.cell_energy || cfg.lysis_mode != 0 || cfg.vesicles {
        eprintln!("smol-mech: TWOSIDED, STRANDCOPY, TRANSLATE, CELL_ENERGY, LYSIS and VESICLES are not implemented");
        std::process::exit(1);
    }
    let params = ChemParams {
        maxl: cfg.maxl,
        mutate: 0.0,
        compat_deletion_skip: cfg.compat_deletion,
        codon: None,
        translate_stop: cfg.translate_stop,
        qsearch: cfg.qsearch,
        exact_p1: cfg.exact_p1,
        pin: smol::reaction::pin_sides(cfg.pointers),
        pinned: cfg.pointers != smol::reaction::POINTERS_DEFAULT,
        wend: cfg.pointers_wend,
        fend: cfg.pointers_fend,
        lang: cfg.lang,
    };
    let tab = Table::for_lang(&cfg.lang);
    let mut al = Aligner::new();
    let stdin = std::io::stdin();
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    const OPS: &[u8] = b"$?^>%=}";

    for line in stdin.lock().lines() {
        let line = line.expect("stdin");
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() != 3 {
            continue;
        }
        let (tag, a, b) = (f[0], f[1].as_bytes(), f[2].as_bytes());
        // roles as in World::bind: the initiator is active if its alignment starts later (or ties)
        let (_, sw) = smol::bind_probability_rule(a, b, cfg.bindlen, cfg.bind_t, &mut al, &tab);
        let starts = if sw.s1 >= sw.s2 {
            Some((sw.s1, sw.s2))
        } else {
            let (_, sw2) = smol::bind_probability_rule(b, a, cfg.bindlen, cfg.bind_t, &mut al, &tab);
            if sw2.s1 < sw2.s2 { Some((sw2.s2, sw2.s1)) } else { None }
        };
        let Some((act_idx, pas_idx)) = starts else {
            for s in 0..seeds {
                writeln!(out, "{tag}\t{}\tx\t0\t-\t-\t-\t-\t-\t0\t0\t-\t-\t0\t0", seed0 + s).unwrap();
            }
            continue;
        };
        for s in 0..seeds {
            let mut rng = Xoshiro::new(seed0 + s);
            let mut own = Strand::new(a, params.maxl);
            let mut partner = Strand::new(b, params.maxl);
            let mut ptr = Pointers::at_bind_with(act_idx, pas_idx, &params, own.len(), partner.len());
            let mut ctx = Ctx { tab: &tab, al: &mut al, params: &params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
            let mut prods: Vec<Vec<u8>> = Vec::new();
            let mut kinds: Vec<String> = Vec::new();
            let mut codes: Vec<String> = Vec::new();
            let mut ipath = String::new();
            let mut modes = [0u32; 4]; // index 2 * Rside + Wside: pp, pa, ap, aa
            let mut passes = 0u32;
            let mut toggled = [false; 4];
            let mut ops = [0u32; 7];
            let mut xm = 0u8;
            let mut end = "max";
            let mut steps = 0;
            while steps < maxsteps {
                let side_s = |sd: u8| if sd == 1 { &own } else { &partner };
                let op = side_s(ptr.side[0]).at(ptr.get(0));
                let c = if ptr.side[0] == 1 { 'a' } else { 'p' };
                if !ipath.ends_with(c) {
                    ipath.push(c);
                }
                if let Some(k) = OPS.iter().position(|&o| o == op) {
                    ops[k] += 1;
                }
                if op == b'=' && side_s(ptr.side[1]).at(ptr.get(1)) != 0 {
                    modes[2 * ptr.side[1] as usize + ptr.side[2] as usize] += 1;
                }
                // EXECLOG, exactly as World::act_pair: side bits before the step, code from the
                // pointers before the step that made a product
                xm |= exec_bits(&ptr, &own, &partner);
                let before = ptr.clone();
                let n0 = prods.len();
                let o = exec_step(&mut ptr, &mut own, &mut partner, &mut ctx, &mut rng, &mut prods);
                steps += 1;
                if prods.len() > n0 {
                    let l = exec_letters(exec_code(xm, &before));
                    xm = 0;
                    for q in &prods[n0..] {
                        kinds.push(if &q[..] == a { "A".into() } else if &q[..] == b { "P".into() } else { format!("n{}", q.len()) });
                        codes.push(l.iter().collect());
                    }
                }
                if op == b'^' {
                    for k in 0..4 {
                        if ptr.side[k] != before.side[k] {
                            toggled[k] = true;
                        }
                    }
                }
                if ptr.side[0] == before.side[0] && ptr.get(0) < before.get(0) {
                    passes += 1;
                }
                match o {
                    Outcome::Continue => {}
                    Outcome::Ended => { end = "done"; break; }
                    Outcome::ActiveDestroyed => { end = "actx"; break; }
                    Outcome::PassiveDestroyed => { end = "pasx"; break; }
                }
            }
            let actmod = end == "actx" || own.seq() != a;
            let pasmod = end == "pasx" || partner.seq() != b;
            let modes_s: Vec<String> = ["pp", "pa", "ap", "aa"].iter().zip(modes).filter(|(_, n)| *n > 0).map(|(m, n)| format!("{m}:{n}")).collect();
            let tog: String = "IRWF".chars().zip(toggled).filter(|(_, t)| *t).map(|(c, _)| c).collect();
            let ops_s: Vec<String> = ops.iter().map(|n| n.to_string()).collect();
            let join = |v: &[String]| if v.is_empty() { "-".to_string() } else { v.join(",") };
            writeln!(
                out,
                "{tag}\t{}\tok\t{steps}\t{end}\t{}\t{}\t{ipath}\t{}\t{}\t{passes}\t{}\t{}\t{}\t{}",
                seed0 + s,
                join(&kinds),
                join(&codes),
                join(&modes_s),
                modes.iter().sum::<u32>(),
                if tog.is_empty() { "-".to_string() } else { tog },
                ops_s.join(","),
                actmod as u8,
                pasmod as u8
            )
            .unwrap();
        }
    }
}
