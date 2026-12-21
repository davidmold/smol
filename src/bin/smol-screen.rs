//! Stage L1 of docs/language_search.md: the landscape screen (no evolution).
//!
//!   smol-screen REFS OUTDIR [--maxsteps N] [--walks N] [--steps N] [--cap N] [--doubles N]
//!                           [--threads N] [--only CODE,...] [--refs-only | --viability]
//!
//! --viability: only viability() per line (early stop), to OUTDIR/viability.tsv (lang, id, viable,
//! passes, len, executed); for many sequences (L2 readout (b)).
//!
//! REFS: lines "CODE NAME SEQ" (tools/langc.py --refs), the compiled references. For each line:
//! the reference's viability and copy time, then (if viable) single mutants, doubles and neutral
//! walks, all with the language's own mutation kernel. Writes OUTDIR/refs.tsv (every reference),
//! OUTDIR/screen.tsv (one line per viable language x reference) and OUTDIR/skeletons.tsv (the
//! distinct code skeletons each walk set reached). Deterministic: every random choice comes from
//! a generator seeded by (language, reference, job), so the output does not depend on threads.
//!
//! Viability (section 3): reacting with itself P(bind) > 0, and in at least 15 of 20 seeds the
//! reaction (mutation off) ends with an exact copy among its products and a net gain (exact copies
//! among the products plus the surviving active and passive >= 3); stop at 15 passes or 6 fails.

use rayon::prelude::*;
use smol::align::{bind_prob, Aligner};
use smol::reaction::{block, exec_step, ChemParams, Ctx, Outcome, Pointers, Strand};
use smol::rng::{Rng, Xoshiro};
use smol::symbols::{is_letter, neighbours, Lang, Table};
use std::collections::{BTreeSet, HashMap};
use std::fmt::Write as _;

const MAXL: usize = 2000;
const SEEDS: u64 = 20;
const NEED: u32 = 15;
const FAILS: u32 = 6;

struct Env {
    lang: Lang,
    tab: Table,
    maxsteps: usize,
}

#[derive(Clone, Default, Debug)]
struct Via {
    viable: bool,
    passes: u32,
    /// steps per exact self-copy, over the passing reactions (0 if none)
    spc: f64,
    /// the executed code of the first passing self-copy reaction (see `react`)
    exec: String,
    /// the executed code of the first seed's self-reaction, passing or not (empty if it cannot
    /// bind itself): the "all species" version of readout (b) (David, 11 Dec 2026)
    exec_any: String,
}

/// One reaction of `a` initiating with `b` (the active is the one whose alignment starts later),
/// mutation off, generator seed `seed`: (P(bind), ended within maxsteps, steps, products,
/// active, passive, active is a).
struct Rx {
    p: f32,
    ended: bool,
    steps: usize,
    prods: Vec<Vec<u8>>,
    own: Vec<u8>,
    partner: Vec<u8>,
    act_is_a: bool,
    /// executed code (decided after L1): every instruction site the active executed, in order of
    /// first execution, as a token (opcode; `^`/`>`/`+` with the argument resolved to I R W F;
    /// `$L`/`?L` for a labelled search or test); sites on the partner's string prefixed `p`.
    /// Loop iterations and letters executed as no-ops do not count.
    exec: String,
}

/// The token of the instruction at `i` of strand `st` (None: a letter or 0, a no-op or the end).
fn token(st: &Strand, i: usize, lang: &Lang) -> Option<String> {
    const NAME: [char; 4] = ['I', 'R', 'W', 'F'];
    let c = st.at(i);
    let m = st.at(i + 1);
    match c {
        0 => None,
        _ if is_letter(c) => None,
        // `$` with any label searches; `?` aligns a label only from 2 letters (with 0 or 1 it runs
        // the same end-of-template test, src/reaction.rs), so `?A` is the same instruction as `?`
        b'$' => Some(if is_letter(m) { "$L".to_string() } else { "$".to_string() }),
        b'?' => Some(if is_letter(m) && is_letter(st.at(i + 2)) { "?L".to_string() } else { "?".to_string() }),
        b'^' | b'>' | b'+' if c != b'+' || lang.copy == 2 => Some(format!("{}{}", c as char, NAME[target(c, m, lang)])),
        _ => Some((c as char).to_string()),
    }
}

/// The pointer an `^X`, `>X` or `+X` addresses in the language (0 I, 1 R, 2 W, 3 F).
fn target(c: u8, m: u8, lang: &Lang) -> usize {
    if lang.args == 1 {
        match block(m) {
            Some(t) if c == b'>' && t == 3 => 0,
            Some(t) => t,
            None => if c == b'>' { 0 } else { 3 },
        }
    } else if c == b'>' {
        match m { b'B' => 1, b'C' => 2, _ => 0 }
    } else {
        match m { b'A' => 0, b'B' => 1, b'C' => 2, _ => 3 }
    }
}

fn react(env: &Env, al: &mut Aligner, a: &[u8], b: &[u8], seed: u64, sw_cache: Option<&smol::align::Align>) -> Rx {
    let sw = match sw_cache {
        Some(s) => *s,
        None => {
            let mut comp = Vec::with_capacity(a.len());
            smol::bind_align(a, b, al, &env.tab, &mut comp)
        }
    };
    let p = bind_prob(&sw, 0);
    let (act_is_a, act_idx, pas_idx) = if sw.s1 >= sw.s2 { (true, sw.s1, sw.s2) } else { (false, sw.s2, sw.s1) };
    let params = ChemParams { maxl: MAXL, mutate: 0.0, compat_deletion_skip: false, codon: None, translate_stop: false, qsearch: false, exact_p1: false, pin: [None; 4], pinned: false, wend: false, fend: false, lang: env.lang };
    let mut own = Strand::new(if act_is_a { a } else { b }, MAXL);
    let mut partner = Strand::new(if act_is_a { b } else { a }, MAXL);
    let mut ptr = Pointers::at_bind(act_idx, pas_idx);
    let mut prods = Vec::new();
    let mut rng = Xoshiro::new(seed);
    let mut ctx = Ctx { tab: &env.tab, al, params: &params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
    let mut steps = 0;
    let mut ended = false;
    let mut own_alive = true;
    let mut pas_alive = true;
    let mut seen: std::collections::HashSet<(u8, usize)> = std::collections::HashSet::new();
    let mut exec = String::new();
    while steps < env.maxsteps {
        let (sd, ip) = (ptr.side[0], ptr.get(0));
        if seen.insert((sd, ip)) {
            if let Some(t) = token(if sd == 1 { &own } else { &partner }, ip, &env.lang) {
                if !exec.is_empty() {
                    exec.push(' ');
                }
                if sd == 0 {
                    exec.push('p');
                }
                exec += &t;
            }
        }
        let o = exec_step(&mut ptr, &mut own, &mut partner, &mut ctx, &mut rng, &mut prods);
        steps += 1;
        match o {
            Outcome::Continue => continue,
            Outcome::Ended => {}
            Outcome::ActiveDestroyed => own_alive = false,
            Outcome::PassiveDestroyed => pas_alive = false,
        }
        ended = true;
        break;
    }
    Rx {
        p,
        ended,
        steps,
        prods,
        own: if own_alive { own.seq().to_vec() } else { Vec::new() },
        partner: if pas_alive { partner.seq().to_vec() } else { Vec::new() },
        act_is_a,
        exec,
    }
}

fn viability(env: &Env, al: &mut Aligner, s: &[u8]) -> Via {
    let mut v = Via::default();
    if s.is_empty() {
        return v;
    }
    let mut comp = Vec::with_capacity(s.len());
    let sw = smol::bind_align(s, s, al, &env.tab, &mut comp);
    if bind_prob(&sw, 0) <= 0.0 {
        return v;
    }
    let (mut fails, mut steps, mut copies) = (0u32, 0usize, 0usize);
    for k in 0..SEEDS {
        let r = react(env, al, s, s, 1000 + k, Some(&sw));
        if k == 0 {
            v.exec_any = r.exec.clone();
        }
        let exact = r.prods.iter().filter(|q| &q[..] == s).count();
        let gain = exact + (r.own == s) as usize + (r.partner == s) as usize;
        if r.ended && exact > 0 && gain >= 3 {
            v.passes += 1;
            if v.passes == 1 {
                v.exec = r.exec;
            }
            steps += r.steps;
            copies += exact;
            if v.passes >= NEED {
                break;
            }
        } else {
            fails += 1;
            if fails >= FAILS {
                break;
            }
        }
    }
    v.viable = v.passes >= NEED;
    if copies > 0 {
        v.spc = steps as f64 / copies as f64;
    }
    v
}

/// Code positions: opcodes plus the argument symbol right after `^`, `>` and `+`.
fn code_positions(s: &[u8], lang: &Lang) -> Vec<bool> {
    let mut c = vec![false; s.len()];
    for i in 0..s.len() {
        let op = !is_letter(s[i]);
        if op {
            c[i] = true;
        }
        if (s[i] == b'^' || s[i] == b'>' || (s[i] == b'+' && lang.copy == 2)) && i + 1 < s.len() {
            c[i + 1] = true;
        }
    }
    c
}

/// The canonical code skeleton (section 3): opcodes in order, `^X`/`>X`/`+X` arguments resolved
/// to their target (I R W F) in the language, labels collapsed (`$L`, `?L`), other letters dropped.
fn skeleton(s: &[u8], lang: &Lang) -> String {
    const NAME: [char; 4] = ['I', 'R', 'W', 'F'];
    let mut out = String::new();
    let mut i = 0;
    while i < s.len() {
        let c = s[i];
        match c {
            b'$' | b'?' => {
                out.push(c as char);
                let mut n = 0;
                while i + 1 + n < s.len() && is_letter(s[i + 1 + n]) {
                    n += 1;
                }
                // as token(): `?` is a labelled test only from 2 letters
                if n > (c == b'?') as usize {
                    out.push('L');
                }
                i += 1 + n;
            }
            b'^' | b'>' | b'+' if c != b'+' || lang.copy == 2 => {
                let m = s.get(i + 1).copied().unwrap_or(0);
                let t = target(c, m, lang);
                out.push(c as char);
                out.push(NAME[t]);
                i += if is_letter(m) { 2 } else { 1 };
            }
            _ if is_letter(c) => i += 1,
            _ => {
                out.push(c as char);
                i += 1;
            }
        }
    }
    out
}

/// One mutation event of the kernel: (position it is attributed to, mutant, weight). Per
/// position: each of the two neighbour substitutions weight 1, insertion after it (each of the
/// n symbols) weight 1/n, deletion weight 1: substitution : insertion : deletion = 2 : 1 : 1.
fn singles(s: &[u8], tab: &Table) -> Vec<(usize, Vec<u8>, f64)> {
    let mut v = Vec::new();
    let n = tab.n as f64;
    for i in 0..s.len() {
        for nb in neighbours(s[i], tab) {
            let mut m = s.to_vec();
            m[i] = nb;
            v.push((i, m, 1.0));
        }
        for &x in tab.alphabet() {
            let mut m = s.to_vec();
            m.insert(i + 1, x);
            v.push((i, m, 1.0 / n));
        }
        let mut m = s.to_vec();
        m.remove(i);
        v.push((i, m, 1.0));
    }
    v
}

/// One mutation drawn from the kernel: position uniform, then substitution (1/2, a random
/// neighbour), insertion of a uniform symbol after it (1/4) or deletion (1/4).
fn draw<R: Rng>(s: &[u8], tab: &Table, rng: &mut R) -> Vec<u8> {
    let mut m = s.to_vec();
    if s.is_empty() {
        m.push(tab.key[rng.below(tab.n)]);
        return m;
    }
    let i = rng.below(s.len());
    let u = rng.next_f64();
    if u < 0.5 {
        m[i] = neighbours(s[i], tab)[rng.below(2)];
    } else if u < 0.75 {
        m.insert(i + 1, tab.key[rng.below(tab.n)]);
    } else {
        m.remove(i);
    }
    m
}

fn edit_distance(a: &[u8], b: &[u8]) -> usize {
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut cur = vec![0; b.len() + 1];
    for i in 1..=a.len() {
        cur[0] = i;
        for j in 1..=b.len() {
            let sub = prev[j - 1] + (a[i - 1] != b[j - 1]) as usize;
            cur[j] = sub.min(prev[j] + 1).min(cur[j - 1] + 1);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

fn job_seed(code: &str, name: &str, k: u64) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for b in code.bytes().chain([b'/']).chain(name.bytes()) {
        h = (h ^ b as u64).wrapping_mul(0x100000001b3);
    }
    h ^ k.wrapping_mul(0x9e3779b97f4a7c15)
}

/// A phenotype (section 3): copies the reference; copied by the reference; steps per self-copy
/// in bins of 10; length in bins of 5 (an accepted variant is viable, its product its own copy).
fn phenotype(env: &Env, al: &mut Aligner, s: &[u8], reference: &[u8], spc: f64) -> (bool, bool, u32, usize) {
    let (mut copies_ref, mut copied_by_ref) = (false, false);
    for (a, b) in [(s, reference), (reference, s)] {
        let r = react(env, al, a, b, 1, None);
        if r.p > 0.0 {
            copies_ref |= r.prods.iter().any(|q| &q[..] == reference) && ((r.act_is_a && a == s) || (!r.act_is_a && b == s));
            copied_by_ref |= r.prods.iter().any(|q| &q[..] == s) && ((r.act_is_a && a == reference) || (!r.act_is_a && b == reference));
        }
    }
    (copies_ref, copied_by_ref, (spc / 10.0) as u32, s.len() / 5)
}

struct Walk {
    proposals: usize,
    accepted: usize,
    /// edit distance from the reference after 50, 100, 200 accepted steps (or the last reached)
    dist: [usize; 3],
    /// skeletons and phenotypes of accepted variants by step (index: accepted step - 1)
    skel: Vec<String>,
    /// the executed code of each accepted variant's self-copy (Via::exec)
    exe: Vec<String>,
    phen: Vec<(bool, bool, u32, usize)>,
}

fn walk(env: &Env, reference: &[u8], seed: u64, steps: usize, cap: usize) -> Walk {
    let mut al = Aligner::new();
    let mut rng = Xoshiro::new(seed);
    let mut cur = reference.to_vec();
    let mut w = Walk { proposals: 0, accepted: 0, dist: [0; 3], skel: Vec::new(), exe: Vec::new(), phen: Vec::new() };
    let marks = [50, 100, 200];
    let mut cache: HashMap<Vec<u8>, Via> = HashMap::new();
    while w.accepted < steps && w.proposals < cap {
        let m = draw(&cur, &env.tab, &mut rng);
        w.proposals += 1;
        let v = cache.entry(m.clone()).or_insert_with(|| viability(env, &mut al, &m)).clone();
        if v.viable {
            cur = m;
            w.accepted += 1;
            w.skel.push(skeleton(&cur, &env.lang));
            w.exe.push(v.exec.clone());
            w.phen.push(phenotype(env, &mut al, &cur, reference, v.spc));
            for (k, &mk) in marks.iter().enumerate() {
                if w.accepted == mk {
                    w.dist[k] = edit_distance(&cur, reference);
                }
            }
        }
    }
    let d = edit_distance(&cur, reference);
    for (k, &mk) in marks.iter().enumerate() {
        if w.accepted < mk {
            w.dist[k] = d;
        }
    }
    w
}

fn arg<T: std::str::FromStr>(args: &[String], k: &str, d: T) -> T {
    args.iter().position(|a| a == k).map(|i| args[i + 1].parse().ok().unwrap_or_else(|| panic!("bad {k}"))).unwrap_or(d)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: smol-screen REFS OUTDIR [--maxsteps N] [--walks N] [--steps N] [--cap N] [--doubles N] [--threads N] [--only CODE,...]");
        std::process::exit(1);
    }
    let maxsteps: usize = arg(&args, "--maxsteps", 5000);
    let nwalks: u64 = arg(&args, "--walks", 100);
    let wsteps: usize = arg(&args, "--steps", 200);
    let cap: usize = arg(&args, "--cap", 20000);
    let ndoubles: u64 = arg(&args, "--doubles", 10000);
    let threads: usize = arg(&args, "--threads", 0);
    let only: Option<Vec<String>> = args.iter().position(|a| a == "--only").map(|i| args[i + 1].split(',').map(String::from).collect());
    if threads > 0 {
        rayon::ThreadPoolBuilder::new().num_threads(threads).build_global().unwrap();
    }
    let outdir = std::path::PathBuf::from(&args[2]);
    std::fs::create_dir_all(&outdir).unwrap();
    let text = std::fs::read_to_string(&args[1]).expect("REFS");
    let refs: Vec<(String, String, Vec<u8>)> = text
        .lines()
        .filter_map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            (f.len() == 3).then(|| (f[0].to_string(), f[1].to_string(), f[2].as_bytes().to_vec()))
        })
        .filter(|(c, _, _)| only.as_ref().is_none_or(|o| o.contains(c)))
        .collect();

    // --viability: one viability() per sequence (early stop at 15 passes / 6 fails), for many
    // sequences (L2 readout (b): A_w species, null lineages). No copy time, no screen.
    if args.iter().any(|a| a == "--viability") {
        let rows: Vec<String> = refs
            .par_iter()
            .map(|(code, name, seq)| {
                let lang = Lang::from_code(code).unwrap();
                let env = Env { lang, tab: Table::for_lang(&lang), maxsteps };
                let v = viability(&env, &mut Aligner::new(), seq);
                format!("{code}\t{name}\t{}\t{}\t{}\t{}\t{}\n", v.viable as u8, v.passes, seq.len(), v.exec, v.exec_any)
            })
            .collect();
        let mut t = String::from("lang\tid\tviable\tpasses\tlen\texecuted\texecuted_any\n");
        rows.iter().for_each(|r| t.push_str(r));
        std::fs::write(outdir.join("viability.tsv"), &t).unwrap();
        eprintln!("viability: {} of {} viable", rows.iter().filter(|r| r.split('\t').nth(2) == Some("1")).count(), rows.len());
        return;
    }

    // 1. the references: viability and copy time (all 20 seeds, for the copy time)
    let ref_rows: Vec<(String, String, Vec<u8>, Via, f64, usize)> = refs
        .par_iter()
        .map(|(code, name, seq)| {
            let env = Env { lang: Lang::from_code(code).unwrap(), tab: Table::for_lang(&Lang::from_code(code).unwrap()), maxsteps };
            let mut al = Aligner::new();
            let v = viability(&env, &mut al, seq);
            // copy time over all 20 seeds, and the longest reaction (to check MAXSTEPS)
            let (mut st, mut cp, mut longest) = (0usize, 0usize, 0usize);
            for k in 0..SEEDS {
                let r = react(&env, &mut al, seq, seq, 1000 + k, None);
                let exact = r.prods.iter().filter(|q| &q[..] == &seq[..]).count();
                longest = longest.max(r.steps);
                if exact > 0 && r.ended {
                    st += r.steps;
                    cp += exact;
                }
            }
            (code.clone(), name.clone(), seq.clone(), v, if cp > 0 { st as f64 / cp as f64 } else { f64::NAN }, longest)
        })
        .collect();
    let mut t = String::from("lang\tref\tviable\tpasses\tsteps_per_copy\tlongest_reaction\tlen\tseq\texecuted\n");
    for (code, name, seq, v, spc, longest) in &ref_rows {
        writeln!(t, "{code}\t{name}\t{}\t{}\t{spc:.2}\t{longest}\t{}\t{}\t{}", v.viable as u8, v.passes, seq.len(), String::from_utf8_lossy(seq), v.exec).unwrap();
    }
    std::fs::write(outdir.join("refs.tsv"), &t).unwrap();
    eprintln!("references: {} of {} viable", ref_rows.iter().filter(|r| r.3.viable).count(), ref_rows.len());
    if args.iter().any(|a| a == "--refs-only") {
        return;
    }

    // 2. the screen of each viable reference
    let viable: Vec<&(String, String, Vec<u8>, Via, f64, usize)> = ref_rows.iter().filter(|r| r.3.viable).collect();
    let mut header = String::from("lang\tref\tlen\tsteps_per_copy");
    header += "\tsingle_w\tsingle_u\tsingle_code_w\tsingle_letter_w\tn_single\tallsub_u\tdouble\taccept\twalk_steps_mean\twalks_complete";
    header += "\tdist50\tdist100\tdist200\tskel50\tskel100\tskel200\tskel_walk200\tphen50\tphen100\tphen200\texec50\texec100\texec200\texec_walk200\n";
    let mut out = header.clone();
    let mut skel_out = String::from("lang\tref\tskeleton\tfirst_step\twalks\n");
    let mut exec_out = String::from("lang\tref\texecuted\tfirst_step\twalks\n");
    for (code, name, seq, _, spc, _) in viable {
        let t0 = std::time::Instant::now();
        let lang = Lang::from_code(code).unwrap();
        let env = Env { lang, tab: Table::for_lang(&lang), maxsteps };
        // singles: distinct mutant sequences, each with its summed weight and position class
        let code_pos = code_positions(seq, &lang);
        let mut uniq: HashMap<Vec<u8>, (f64, f64, f64)> = HashMap::new(); // weight total, code w, letter w
        for (i, m, w) in singles(seq, &env.tab) {
            if &m == seq {
                continue; // an insertion that recreates the reference is no mutation
            }
            let e = uniq.entry(m).or_insert((0.0, 0.0, 0.0));
            e.0 += w;
            if code_pos[i] { e.1 += w } else { e.2 += w }
        }
        let mut list: Vec<(Vec<u8>, (f64, f64, f64))> = uniq.into_iter().collect();
        list.sort_by(|a, b| a.0.cmp(&b.0));
        let via: Vec<bool> = list.par_iter().map_init(Aligner::new, |al, (m, _)| viability(&env, al, m).viable).collect();
        let (mut w_all, mut w_ok, mut wc, mut wc_ok, mut wl, mut wl_ok) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for ((_, (w, c, l)), &ok) in list.iter().zip(&via) {
            w_all += w;
            wc += c;
            wl += l;
            if ok {
                w_ok += w;
                wc_ok += c;
                wl_ok += l;
            }
        }
        let single_u = via.iter().filter(|&&b| b).count() as f64 / via.len() as f64;
        // secondary: all-symbol substitutions, unweighted
        let mut allsub: Vec<Vec<u8>> = Vec::new();
        for i in 0..seq.len() {
            for &x in env.tab.alphabet() {
                if x != seq[i] {
                    let mut m = seq.clone();
                    m[i] = x;
                    allsub.push(m);
                }
            }
        }
        let allsub_ok = allsub.par_iter().map_init(Aligner::new, |al, m| viability(&env, al, m).viable as usize).sum::<usize>() as f64 / allsub.len() as f64;
        // doubles drawn from the kernel
        let dbl_ok = (0..ndoubles)
            .into_par_iter()
            .map_init(Aligner::new, |al, k| {
                let mut r = Xoshiro::new(job_seed(code, name, 1_000_000 + k));
                let m1 = draw(seq, &env.tab, &mut r);
                let m2 = draw(&m1, &env.tab, &mut r);
                viability(&env, al, &m2).viable as usize
            })
            .sum::<usize>() as f64
            / ndoubles as f64;
        // neutral walks
        let walks: Vec<Walk> = (0..nwalks).into_par_iter().map(|k| walk(&env, seq, job_seed(code, name, k), wsteps, cap)).collect();
        let props: usize = walks.iter().map(|w| w.proposals).sum();
        let acc: usize = walks.iter().map(|w| w.accepted).sum();
        let complete = walks.iter().filter(|w| w.accepted >= wsteps).count();
        let mean = |f: &dyn Fn(&Walk) -> f64| walks.iter().map(f).sum::<f64>() / walks.len() as f64;
        // distinct strings (skeletons or executed code) by 50, 100, 200 accepted steps, pooled over
        // walks; each one's first step and number of walks; mean distinct per walk
        type Tally<'a> = ([usize; 3], Vec<(&'a str, usize, usize)>, f64);
        let tally = |get: &dyn for<'w> Fn(&'w Walk) -> &'w Vec<String>| -> Tally {
            let mut counts = [0usize; 3];
            for (k, &mk) in [50usize, 100, 200].iter().enumerate() {
                counts[k] = walks.iter().flat_map(|w| get(w).iter().take(mk).map(|s| s.as_str())).collect::<BTreeSet<&str>>().len();
            }
            let mut first: HashMap<&str, (usize, usize)> = HashMap::new();
            for w in &walks {
                let mut seen: BTreeSet<&str> = BTreeSet::new();
                for (st, s) in get(w).iter().enumerate() {
                    let e = first.entry(s.as_str()).or_insert((usize::MAX, 0));
                    e.0 = e.0.min(st + 1);
                    if seen.insert(s.as_str()) {
                        e.1 += 1;
                    }
                }
            }
            let mut v: Vec<(&str, usize, usize)> = first.into_iter().map(|(s, (a, b))| (s, a, b)).collect();
            v.sort();
            (counts, v, mean(&|w: &Walk| get(w).iter().collect::<BTreeSet<_>>().len() as f64))
        };
        let (counts, sk, skel_walk) = tally(&|w: &Walk| &w.skel);
        let (ecounts, ek, exec_walk) = tally(&|w: &Walk| &w.exe);
        let mut pcounts = [0usize; 3];
        for (k, &mk) in [50usize, 100, 200].iter().enumerate() {
            pcounts[k] = walks.iter().flat_map(|w| w.phen.iter().take(mk)).collect::<BTreeSet<_>>().len();
        }
        writeln!(
            out,
            "{code}\t{name}\t{}\t{spc:.2}\t{:.4}\t{single_u:.4}\t{:.4}\t{:.4}\t{}\t{allsub_ok:.4}\t{dbl_ok:.4}\t{:.4}\t{:.1}\t{complete}\t{:.2}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{skel_walk:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{exec_walk:.2}",
            seq.len(),
            w_ok / w_all,
            if wc > 0.0 { wc_ok / wc } else { f64::NAN },
            if wl > 0.0 { wl_ok / wl } else { f64::NAN },
            list.len(),
            acc as f64 / props.max(1) as f64,
            mean(&|w: &Walk| w.accepted as f64),
            mean(&|w: &Walk| w.dist[0] as f64),
            mean(&|w: &Walk| w.dist[1] as f64),
            mean(&|w: &Walk| w.dist[2] as f64),
            counts[0],
            counts[1],
            counts[2],
            pcounts[0],
            pcounts[1],
            pcounts[2],
            ecounts[0],
            ecounts[1],
            ecounts[2],
        )
        .unwrap();
        for (s, st, nw) in sk {
            writeln!(skel_out, "{code}\t{name}\t{s}\t{st}\t{nw}").unwrap();
        }
        for (s, st, nw) in ek {
            writeln!(exec_out, "{code}\t{name}\t{s}\t{st}\t{nw}").unwrap();
        }
        std::fs::write(outdir.join("screen.tsv"), &out).unwrap();
        std::fs::write(outdir.join("skeletons.tsv"), &skel_out).unwrap();
        std::fs::write(outdir.join("executed.tsv"), &exec_out).unwrap();
        eprintln!("{code} {name}: single {:.3} accept {:.3} skel200 {} exec200 {} ({:.0} s)", w_ok / w_all, acc as f64 / props.max(1) as f64, counts[2], ecounts[2], t0.elapsed().as_secs_f64());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn skeletons() {
        let c = Lang::default();
        assert_eq!(skeleton(b"WWGE$BLUBO^B>C$=?>$$BLUBO%}OYHOB", &c), "$L^R>W$=?>I$$L%}");
        let b = Lang { args: 1, ..c };
        // synonymous spellings count once: ^J and ^K are both R in blocks
        assert_eq!(skeleton(b"$BL^J>P$=?>$", &b), skeleton(b"$BL^K>Q$=?>$", &b));
        assert_eq!(skeleton(b">V>$", &b), ">I>I$");
        let f = Lang { copy: 2, ..c };
        assert_eq!(skeleton(b"=+B+C?>$", &f), "=+R+W?>I$");
        // `?` with one letter is the plain end test; from two letters it is labelled; `$A` searches
        assert_eq!(skeleton(b"?A>$", &c), "?>I$");
        assert_eq!(skeleton(b"?AB>$A", &c), "?L>I$L");
    }
    #[test]
    fn question_tokens() {
        let c = Lang::default();
        let tok = |s: &[u8]| token(&Strand::new(s, MAXL), 0, &c);
        assert_eq!(tok(b"?>"), Some("?".into()));
        assert_eq!(tok(b"?A>"), Some("?".into()));
        assert_eq!(tok(b"?AB>"), Some("?L".into()));
        assert_eq!(tok(b"$A"), Some("$L".into()));
        assert_eq!(tok(b"$>"), Some("$".into()));
    }
    #[test]
    fn executed_code() {
        let seed = b"WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB";
        let env = Env { lang: Lang::default(), tab: Table::new(), maxsteps: 5000 };
        let v = viability(&env, &mut Aligner::new(), seed);
        assert!(v.viable);
        // loop iterations fold into one; letters and the inert tail do not count
        assert_eq!(v.exec, "$L ^R >W $ = ? >I $ $L % }");
        assert_eq!(v.exec_any, v.exec); // the first seed passes
        // an opcode inserted in the inert prefix changes the skeleton but not the executed code
        let mut m = seed.to_vec();
        m.insert(3, b'%');
        let vm = viability(&env, &mut Aligner::new(), &m);
        assert!(vm.viable);
        assert_eq!(vm.exec, v.exec);
        assert_ne!(skeleton(&m, &env.lang), skeleton(seed, &env.lang));
    }
    #[test]
    fn kernel_weights() {
        let t = Table::new();
        let v = singles(b"AB", &t);
        let w: f64 = v.iter().map(|x| x.2).sum();
        // per position: substitutions 2, insertions 1, deletion 1
        assert!((w - 8.0).abs() < 1e-9);
        assert_eq!(edit_distance(b"kitten", b"sitting"), 3);
    }
}
