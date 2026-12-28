//! Mechanism replay (exploratory analysis tool, Dec 2026; experiments/mechpilot/README.md).
//!
//!   smol-mech CONF [--seeds K] [--seed0 S] [--maxsteps N] [--knockout] < PAIRS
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
//!   tag seed role steps end prods codes ipath modes ncopy passes toggles ops actmod pasmod [ko]
//! - prods: each product in order: A (equals the active's start string), P (the passive's), or
//!   nLEN (other); `-` if none
//! - codes: each product's exec.tsv letters (I R W cut), as EXECLOG computes them in the world
//! - ipath: the sides I ran on, collapsed (a = active's own string, p = passive's)
//! - modes: `=` executions that read a symbol, by (R side, W side), e.g. pa:46
//! - passes: backward jumps of I within a side (loop iterations)
//! - toggles: pointers whose side a `^` changed (IRWF letters), `-` if none
//! - ops: counts of executed opcodes `$?^>%=}` in that order, comma-separated
//! - actmod / pasmod: 1 if that string at the end differs from its start (or was destroyed)
//! - ko (only with --knockout): for each toggled pointer X, the same seed is run again with every
//!   `^` on X suppressed (X keeps its side; I advances as usual), and the entry is `X=same` if the
//!   products (sequences, in order) and the end are unchanged, `X=diff` if not; `-` if no toggles.
//!   `^` draws no random numbers, but a suppressed toggle can change later draws (a `$` search on
//!   the other strand), so `diff` can also mean "changed the draws"; see the README.
//! Ends: done (unbound normally), actx (active destroyed), pasx (passive destroyed), max.

use smol::align::Aligner;
use smol::config::Config;
use smol::output::exec_letters;
use smol::reaction::{exec_bits, exec_code, exec_step, ChemParams, Ctx, Outcome, Pointers, Strand};
use smol::rng::Xoshiro;
use smol::symbols::Table;
use std::io::{BufRead, Write};

const OPS: &[u8] = b"$?^>%=}";

struct Replay {
    steps: usize,
    end: &'static str,
    prods: Vec<Vec<u8>>,
    kinds: Vec<String>,
    codes: Vec<String>,
    ipath: String,
    modes: [u32; 4], // index 2 * Rside + Wside: pp, pa, ap, aa
    passes: u32,
    toggled: [bool; 4],
    ops: [u32; 7],
    actmod: bool,
    pasmod: bool,
}

/// One replay of (a active, b passive) bound at (act_idx, pas_idx) with generator seed `seed`.
/// `suppress[k]`: every `^` that would move pointer k to the other side leaves it where it was.
#[allow(clippy::too_many_arguments)]
fn replay(
    a: &[u8],
    b: &[u8],
    act_idx: usize,
    pas_idx: usize,
    seed: u64,
    suppress: [bool; 4],
    maxsteps: usize,
    params: &ChemParams,
    tab: &Table,
    al: &mut Aligner,
) -> Replay {
    let mut rng = Xoshiro::new(seed);
    let mut own = Strand::new(a, params.maxl);
    let mut partner = Strand::new(b, params.maxl);
    let mut ptr = Pointers::at_bind_with(act_idx, pas_idx, params, own.len(), partner.len());
    let mut ctx = Ctx { tab, al, params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
    let mut r = Replay {
        steps: 0,
        end: "max",
        prods: Vec::new(),
        kinds: Vec::new(),
        codes: Vec::new(),
        ipath: String::new(),
        modes: [0; 4],
        passes: 0,
        toggled: [false; 4],
        ops: [0; 7],
        actmod: false,
        pasmod: false,
    };
    let mut xm = 0u8;
    while r.steps < maxsteps {
        let side_s = |sd: u8| if sd == 1 { &own } else { &partner };
        let op = side_s(ptr.side[0]).at(ptr.get(0));
        let c = if ptr.side[0] == 1 { 'a' } else { 'p' };
        if !r.ipath.ends_with(c) {
            r.ipath.push(c);
        }
        if let Some(k) = OPS.iter().position(|&o| o == op) {
            r.ops[k] += 1;
        }
        if op == b'=' && side_s(ptr.side[1]).at(ptr.get(1)) != 0 {
            r.modes[2 * ptr.side[1] as usize + ptr.side[2] as usize] += 1;
        }
        // EXECLOG, exactly as World::act_pair: side bits before the step, code from the
        // pointers before the step that made a product
        xm |= exec_bits(&ptr, &own, &partner);
        let before = ptr.clone();
        let n0 = r.prods.len();
        let o = exec_step(&mut ptr, &mut own, &mut partner, &mut ctx, &mut rng, &mut r.prods);
        r.steps += 1;
        if op == b'^' {
            for k in 0..4 {
                if ptr.side[k] != before.side[k] {
                    if suppress[k] {
                        // knockout: `^` only changes a side (positions are kept per side)
                        ptr.side[k] = before.side[k];
                    } else {
                        r.toggled[k] = true;
                    }
                }
            }
        }
        if r.prods.len() > n0 {
            let l = exec_letters(exec_code(xm, &before));
            xm = 0;
            for q in &r.prods[n0..] {
                r.kinds.push(if &q[..] == a { "A".into() } else if &q[..] == b { "P".into() } else { format!("n{}", q.len()) });
                r.codes.push(l.iter().collect());
            }
        }
        if ptr.side[0] == before.side[0] && ptr.get(0) < before.get(0) {
            r.passes += 1;
        }
        match o {
            Outcome::Continue => {}
            Outcome::Ended => { r.end = "done"; break; }
            Outcome::ActiveDestroyed => { r.end = "actx"; break; }
            Outcome::PassiveDestroyed => { r.end = "pasx"; break; }
        }
    }
    r.actmod = r.end == "actx" || own.seq() != a;
    r.pasmod = r.end == "pasx" || partner.seq() != b;
    r
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: smol-mech CONF [--seeds K] [--seed0 S] [--maxsteps N] [--knockout] < PAIRS");
        std::process::exit(1);
    }
    let opt = |name: &str, dflt: u64| -> u64 {
        args.iter().position(|a| a == name).map(|i| args[i + 1].parse().expect(name)).unwrap_or(dflt)
    };
    let seeds = opt("--seeds", 5);
    let seed0 = opt("--seed0", 1);
    let maxsteps = opt("--maxsteps", 20000) as usize;
    let knockout = args.iter().any(|a| a == "--knockout");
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
        let kotail = if knockout { "\t-" } else { "" };
        let Some((act_idx, pas_idx)) = starts else {
            for s in 0..seeds {
                writeln!(out, "{tag}\t{}\tx\t0\t-\t-\t-\t-\t-\t0\t0\t-\t-\t0\t0{kotail}", seed0 + s).unwrap();
            }
            continue;
        };
        for s in 0..seeds {
            let seed = seed0 + s;
            let r = replay(a, b, act_idx, pas_idx, seed, [false; 4], maxsteps, &params, &tab, &mut al);
            let modes_s: Vec<String> = ["pp", "pa", "ap", "aa"].iter().zip(r.modes).filter(|(_, n)| *n > 0).map(|(m, n)| format!("{m}:{n}")).collect();
            let tog: String = "IRWF".chars().zip(r.toggled).filter(|(_, t)| *t).map(|(c, _)| c).collect();
            let ops_s: Vec<String> = r.ops.iter().map(|n| n.to_string()).collect();
            let join = |v: &[String]| if v.is_empty() { "-".to_string() } else { v.join(",") };
            write!(
                out,
                "{tag}\t{seed}\tok\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.steps,
                r.end,
                join(&r.kinds),
                join(&r.codes),
                r.ipath,
                join(&modes_s),
                r.modes.iter().sum::<u32>(),
                r.passes,
                if tog.is_empty() { "-".to_string() } else { tog },
                ops_s.join(","),
                r.actmod as u8,
                r.pasmod as u8
            )
            .unwrap();
            if knockout {
                let mut ko: Vec<String> = Vec::new();
                for (k, c) in "IRWF".chars().enumerate() {
                    if !r.toggled[k] {
                        continue;
                    }
                    let mut sup = [false; 4];
                    sup[k] = true;
                    let q = replay(a, b, act_idx, pas_idx, seed, sup, maxsteps, &params, &tab, &mut al);
                    let same = q.prods == r.prods && q.end == r.end;
                    ko.push(format!("{c}={}", if same { "same" } else { "diff" }));
                }
                write!(out, "\t{}", join(&ko)).unwrap();
            }
            writeln!(out).unwrap();
        }
    }
}
