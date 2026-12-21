//! Reaction probe: react every listed molecule with every other (and itself), each taking a
//! turn as initiator, mutation off, and report who copied whom and what was produced.
//! Output format matches the old `sm-react`, so the two can be diffed.
//!
//!   smol-react PAIRS [MAXSTEPS] [--compat] [--skip N] [--seed N]
//!
//! --lang CAKO selects a language of docs/language_search.md (default 1010, classic).
//! PAIRS lines: "R name seq" or "P name seq". --compat uses the old generator (MT19937,
//! default seed 4357) and the old deletion quirk, for draw-for-draw comparison; --skip N
//! discards N draws first, to line up with draws the old code spent while loading.
//! --pointers abcd [--wend] [--fend]: POINTERS (digits: 0 partner, 1 own, 2 toggleable; default
//! 2222) / POINTERS_WEND / POINTERS_FEND
//! (docs/two_to_tango.md section 2).
//! --exact-p1: `$` and `?` tests with P = 1 always succeed. Without it about 1 in 2^25 of them
//! fails, as in the C++ code (the draw is rounded to f32); the draws taken are the same.
//! --align: print the binding alignment; --at A,P: force the binding start positions (the first
//! molecule active, its pointers at A on its own strand and P on the partner), for designing.

use smol::align::Aligner;
use smol::reaction::{clamp_ptrs, exec_step, ChemParams, Ctx, Outcome, Pointers, Strand};
use smol::rng::{Mt19937, Rng, Xoshiro};
use smol::symbols::Table;
use std::io::Write;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: smol-react PAIRS [MAXSTEPS] [--compat] [--skip N]");
        std::process::exit(1);
    }
    let compat = args.iter().any(|a| a == "--compat");
    let skip: usize = args
        .iter()
        .position(|a| a == "--skip")
        .map(|i| args[i + 1].parse().unwrap())
        .unwrap_or(0);
    let maxsteps: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(20000);
    let mutate: f32 = args
        .iter()
        .position(|a| a == "--mutate")
        .map(|i| args[i + 1].parse().unwrap())
        .unwrap_or(0.0);
    let bind_t: f64 = args.iter().position(|a| a == "--bind-t").map(|i| args[i + 1].parse().unwrap()).unwrap_or(0.0);
    let twosided = args.iter().any(|a| a == "--twosided");
    let trace = args.iter().any(|a| a == "--trace");
    // --final: after each reaction, print the surviving active and passive strings ("-" if destroyed)
    // --steptrace: per-step state in the format of the C++ spatial probe (spreact), for diffing
    let steptrace = args.iter().any(|a| a == "--steptrace");
    let strand = args.iter().any(|a| a == "--strand");
    let showfinal = args.iter().any(|a| a == "--final");
    // --lysis: a `%` that cuts the partner dissolves the piece (Part B, LYSIS) instead of
    // releasing it; the count of dissolved symbols is printed per reaction (energy not modelled)
    let lysis = args.iter().any(|a| a == "--lysis" || a == "--lysis2");
    // --lysis2: LYSIS 2 (dissolve a partner cut only if nothing was written onto the partner
    // beyond what remains of its original string; otherwise release it as a product)
    let lysis2 = args.iter().any(|a| a == "--lysis2");
    // --self: react each molecule only with itself (screening many species)
    let self_only = args.iter().any(|a| a == "--self");
    // --hub: react the first molecule with each of the others (it initiates), and each other
    // molecule with itself (for screening many mutants of one replicator)
    let hub = args.iter().any(|a| a == "--hub");
    let text = std::fs::read_to_string(&args[1]).expect("pairs file");
    let mols: Vec<(String, Vec<u8>)> = text
        .split_whitespace()
        .collect::<Vec<_>>()
        .chunks(3)
        .filter(|c| c.len() == 3)
        .map(|c| (c[1].to_string(), c[2].as_bytes().to_vec()))
        .collect();

    // --seed N: generator seed (default 4357 with --compat, 1 otherwise), for repeated trials
    let seed: Option<u64> = args.iter().position(|a| a == "--seed").map(|i| args[i + 1].parse().unwrap());
    let mt_seed = seed.unwrap_or(4357) as u32;
    let mut rng: Box<dyn Rng> = if compat { Box::new(Mt19937::new(mt_seed)) } else { Box::new(Xoshiro::new(seed.unwrap_or(1))) };
    for _ in 0..skip {
        rng.next_f64();
    }
    // --lang CAKO: a language of docs/language_search.md (four digits L_COPY L_ARGS L_LABEL L_ORDER)
    let lang = args.iter().position(|a| a == "--lang").map(|i| smol::symbols::Lang::from_code(&args[i + 1]).unwrap_or_else(|e| panic!("{e}"))).unwrap_or_default();
    let tab = Table::for_lang(&lang);
    let mut al = Aligner::new();
    let codon = args.iter().position(|a| a == "--translate").map(|i| {
        let seed = args.get(i + 1).and_then(|v| v.parse().ok()).unwrap_or(1);
        smol::symbols::codon_table(seed)
    });
    let translate_stop = args.iter().any(|a| a == "--stop");
    let qsearch = args.iter().any(|a| a == "--qsearch");
    // --exact-p1: `$` and `?` tests with P = 1 always succeed (EXACT_P1; the draw is still taken)
    let exact_p1 = args.iter().any(|a| a == "--exact-p1");
    // --pointers abcd [--wend] [--fend]: POINTERS (digits 0 partner, 1 own, 2 toggleable) / WEND / FEND
    let pointers: [u8; 4] = match args.iter().position(|a| a == "--pointers") {
        None => smol::reaction::POINTERS_DEFAULT,
        Some(i) => smol::reaction::parse_pointers(args.get(i + 1).map(|v| v.as_str()).unwrap_or("")).unwrap_or_else(|e| {
            eprintln!("--pointers: {e}");
            std::process::exit(1);
        }),
    };
    // --at A,P (design probe): ignore the alignment's start positions; the first molecule of each
    // pair is active, its pointers start at A on its own strand and P on the partner's
    let force_at: Option<(usize, usize)> = args.iter().position(|a| a == "--at").map(|i| {
        let v: Vec<usize> = args[i + 1].split(',').map(|t| t.parse().expect("--at A,P")).collect();
        (v[0], v[1])
    });
    // --align: print each pair's binding alignment (DP indexes, as in src/align.rs)
    let show_align = args.iter().any(|a| a == "--align");
    let wend = args.iter().any(|a| a == "--wend");
    let fend = args.iter().any(|a| a == "--fend");
    if (pointers != smol::reaction::POINTERS_DEFAULT || wend || fend) && (twosided || strand || codon.is_some()) {
        eprintln!("--pointers / --wend / --fend are not implemented with --twosided, --strand or --translate");
        std::process::exit(1);
    }
    let params = ChemParams {
        maxl: 2000,
        mutate,
        compat_deletion_skip: compat,
        codon,
        translate_stop,
        qsearch,
        exact_p1,
        pin: smol::reaction::pin_sides(pointers),
        pinned: pointers != smol::reaction::POINTERS_DEFAULT,
        wend,
        fend,
        lang,
    };
    let mut ctx = Ctx { tab: &tab, al: &mut al, params: &params, label: Vec::new(), other: Vec::new(), nascent: None, cut_partner: 0 };
    let out = std::io::stdout();
    let mut out = out.lock();

    let ident = |s: &[u8]| -> String {
        mols.iter()
            .find(|m| m.1 == s)
            .map(|m| m.0.clone())
            .unwrap_or_else(|| format!("new({})", s.len()))
    };

    for x in &mols {
        for y in &mols {
            if self_only && !std::ptr::eq(x, y) {
                continue;
            }
            if hub && !std::ptr::eq(x, y) && !std::ptr::eq(x, &mols[0]) {
                continue;
            }
            let (p, sw) = smol::bind_probability_rule(&x.1, &y.1, 0, bind_t, ctx.al, &tab);
            // old set_exec: the molecule whose alignment starts later is active
            let (act_is_x, act_idx, pas_idx) = match force_at {
                Some((a, b)) => (true, a, b),
                None if sw.s1 >= sw.s2 => (true, sw.s1, sw.s2),
                None => (false, sw.s2, sw.s1),
            };
            if show_align {
                writeln!(out, "  align {} {}: s1={} e1={} s2={} e2={} score={:.3} matches={}", x.0, y.0, sw.s1, sw.e1, sw.s2, sw.e2, sw.score, sw.matches).unwrap();
            }
            let (an, pn) = if act_is_x { (&x.0, &y.0) } else { (&y.0, &x.0) };
            let mut own = Strand::new(if act_is_x { &x.1 } else { &y.1 }, params.maxl);
            let mut partner = Strand::new(if act_is_x { &y.1 } else { &x.1 }, params.maxl);
            let mut ptr = Pointers::at_bind_with(act_idx, pas_idx, &params, own.len(), partner.len());
            let mut pptr = Pointers::at_bind(pas_idx, act_idx);
            let mut products = Vec::new();
            let mut pprods: Vec<Vec<u8>> = Vec::new();
            let (mut nas, mut pnas): (Vec<u8>, Vec<u8>) = (Vec::new(), Vec::new());
            let mut steps = 0;
            let mut end = "ran out of steps";
            let mut end_by_pas = false;
            if steptrace {
                if compat { rng = Box::new(Mt19937::new(mt_seed)); }
                writeln!(out, "PAIR {} {} p={:.6} act={}", x.0, y.0, p, an).unwrap();
            }
            let mut nprod = 0;
            let mut lysed = 0usize;
            let mut orig = [own.len(), partner.len()];
            while steps < maxsteps {
                if steptrace {
                    let side_str = |sd: u8| if sd == 1 { &own } else { &partner };
                    let op = side_str(ptr.side[0]).at(ptr.get(0));
                    writeln!(out, "T {} {} {} {} {} {} {} {} {} {} {} {}", steps, if op == 0 { '0' } else { op as char },
                        ptr.side[0], ptr.get(0), ptr.side[1], ptr.get(1),
                        ptr.side[2], ptr.get(2), ptr.side[3], ptr.get(3),
                        own.len(), partner.len()).unwrap();
                }
                if strand { ctx.nascent = Some(std::mem::take(&mut nas)); }
                ctx.cut_partner = 0;
                let mut o = exec_step(&mut ptr, &mut own, &mut partner, &mut ctx, rng.as_mut(), &mut products);
                if let Some(n) = ctx.nascent.take() { nas = n; }
                if lysis && ctx.cut_partner > 0 && (!lysis2 || partner.len() + ctx.cut_partner == orig[1]) { products.pop(); lysed += ctx.cut_partner; }
                orig = [orig[0].min(own.len()), orig[1].min(partner.len())];
                if twosided && o == Outcome::Continue {
                    clamp_ptrs(&mut pptr, partner.len(), own.len());
                    if strand { ctx.nascent = Some(std::mem::take(&mut pnas)); }
                    ctx.cut_partner = 0;
                    let po = exec_step(&mut pptr, &mut partner, &mut own, &mut ctx, rng.as_mut(), &mut pprods);
                    if let Some(n) = ctx.nascent.take() { pnas = n; }
                    if lysis && ctx.cut_partner > 0 && (!lysis2 || own.len() + ctx.cut_partner == orig[0]) { pprods.pop(); lysed += ctx.cut_partner; }
                    orig = [orig[0].min(own.len()), orig[1].min(partner.len())];
                    o = match po {
                        Outcome::Ended => { end_by_pas = true; Outcome::Ended }
                        Outcome::ActiveDestroyed => Outcome::PassiveDestroyed,
                        Outcome::PassiveDestroyed => Outcome::ActiveDestroyed,
                        c => c,
                    };
                    clamp_ptrs(&mut ptr, own.len(), partner.len());
                }
                steps += 1;
                if steptrace {
                    while nprod < products.len() {
                        writeln!(out, "PROD {} {}", ident(&products[nprod]), String::from_utf8_lossy(&products[nprod])).unwrap();
                        nprod += 1;
                    }
                }
                if trace && (steps <= 400 && steps % 20 == 0 || steps % 1000 == 0) {
                    eprintln!("  t={steps} act len {} I{:?} R{:?} W{:?} | pas len {} I{:?} R{:?} W{:?}", own.len(),
                        (ptr.side[0], ptr.get(0)), (ptr.side[1], ptr.get(1)), (ptr.side[2], ptr.get(2)),
                        partner.len(), (pptr.side[0], pptr.get(0)), (pptr.side[1], pptr.get(1)), (pptr.side[2], pptr.get(2)));
                }
                match o {
                    Outcome::Continue => {}
                    Outcome::Ended => {
                        end = "unbound normally";
                        break;
                    }
                    Outcome::ActiveDestroyed => {
                        end = "active destroyed";
                        break;
                    }
                    Outcome::PassiveDestroyed => {
                        end = "passive destroyed";
                        break;
                    }
                }
            }
            if steptrace {
                let a_s = if end == "active destroyed" { "-".to_string() } else { String::from_utf8_lossy(own.seq()).into_owned() };
                let p_s = if end == "passive destroyed" { "-".to_string() } else { String::from_utf8_lossy(partner.seq()).into_owned() };
                writeln!(out, "END steps={} {} act={} pas={}", steps, end, a_s, p_s).unwrap();
                continue;
            }
            writeln!(
                out,
                "{:<8} initiates with {:<8} P(bind)={:.3}  copier={:<8} copied={:<8} steps={:<5} {}",
                x.0, y.0, p, an, pn, steps, end
            )
            .unwrap();
            let unfinished = (nas.len(), pnas.len());
            if !nas.is_empty() { products.push(std::mem::take(&mut nas)); }
            if !pnas.is_empty() { pprods.push(std::mem::take(&mut pnas)); }
            if strand && (unfinished.0 > 0 || unfinished.1 > 0) {
                writeln!(out, "      (unfinished strands released: active {} passive {})", unfinished.0, unfinished.1).unwrap();
            }
            if end_by_pas {
                writeln!(out, "      (ended by the passive)").unwrap();
            }
            for s in &products {
                writeln!(out, "      -> product {:<10} {}", ident(s), String::from_utf8_lossy(s)).unwrap();
            }
            for s in &pprods {
                writeln!(out, "      -> passive made {:<10} {}", ident(s), String::from_utf8_lossy(s)).unwrap();
            }
            if products.is_empty() && pprods.is_empty() {
                writeln!(out, "      -> no product").unwrap();
            }
            if lysis {
                writeln!(out, "      lysed {}", lysed).unwrap();
            }
            if showfinal {
                let a_s = if end == "active destroyed" { "-".to_string() } else { String::from_utf8_lossy(own.seq()).into_owned() };
                let p_s = if end == "passive destroyed" { "-".to_string() } else { String::from_utf8_lossy(partner.seq()).into_owned() };
                writeln!(out, "      final act={} pas={}", a_s, p_s).unwrap();
            }
        }
    }
}
