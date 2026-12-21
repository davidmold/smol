//! Config files, in the old Stringmol format: `KEY value` lines, `%` or `#` comments,
//! `AGENT seq [count] ...` followed by `GRIDPOS x y` lines.

use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct Config {
    pub gridx: usize,
    pub gridy: usize,
    pub decay: f64,
    /// DAMAGE: chance per symbol per step that a symbol is replaced by a random one, in any
    /// molecule, free or bound (an environmental hazard, like UV).
    pub damage: f64,
    /// DAMAGE_SHIELD_BOUND: molecules in a reaction are shielded from damage.
    pub damage_shield_bound: bool,
    /// RATE_MIN / RATE_MAX: reaction-rate field across x. A molecule's turn (binding attempt or
    /// one instruction) happens with probability rate(x); decay is unaffected. The field runs
    /// from RATE_MIN at x = 0 to RATE_MAX at the middle column and back (smooth on the torus).
    pub rate_min: f64,
    pub rate_max: f64,
    /// VERTICAL: a side-on world. y = gy-1 is the ground, y = 0 the top; no wrap in y. A product
    /// may only be placed on the ground or on top of an occupied cell (support); when a molecule
    /// is removed, the column above it falls by one. RATE_MIN /
    /// RATE_MAX run from the ground up (light) instead of across x.
    pub vertical: bool,
    /// DEPTH n > 1: n slices of GRIDX x GRIDY side by side (a thin 3D slab; no wrap between
    /// slices). GRIDPOS takes an optional slice number z. Neighbours are the 3x3x3 block.
    pub depth: usize,
    /// SHADE s > 0 (VERTICAL): a molecule's reaction rate is multiplied by s for every molecule
    /// stacked above it in its column (on top of any RATE_MIN/RATE_MAX light-by-height field).
    pub shade: f64,
    /// DECAY_CHEM S > 0: each symbol gets a stability weight S^u (u uniform in -1..1, table from
    /// DECAY_CHEM_SEED), scaled so the alphabet's mean weight is 1; a molecule's decay chance is
    /// DECAY times the mean weight of its symbols.
    pub decay_chem: f64,
    pub decay_chem_seed: u64,
    pub mutate: f32,
    pub maxl: usize,
    pub seed: u64,
    pub nsteps: u64,
    pub popdy_every: u64,
    pub snap_every: u64,
    pub copy_every: u64,
    pub ckpt_every: u64,
    pub keep_ckpt: usize,
    /// LIVEEVERY: write live.grid and live.json (latest state, overwritten) every N steps; 0 = off
    pub live_every: u64,
    pub bindlen: usize,
    /// > 0: absolute-score binding rule with this scale (see align::bind_prob_rule)
    pub bind_t: f64,
    /// Old partner choice: always the first free neighbour in scan order (quirk 1).
    pub compat_partner: bool,
    /// Decay in pairs. Default (as the old code): one roll per pair, both die.
    /// DECAY_INDEPENDENT 1: each member rolls; a decaying molecule dies, its partner is freed.
    pub decay_independent: bool,
    /// A failed encounter also uses up the partner's turn (old rule; default 0 = it does not).
    pub encounter_turn: bool,
    /// COMPAT_DELETION: a copy-deletion also skips the next instruction, as the C++ code does
    pub compat_deletion: bool,
    /// POINTERS abcd (docs/two_to_tango.md section 2): per pointer, in the order I R W F, the
    /// code's side numbers: 0 = fixed on the partner's strand (side 0), 1 = fixed on the executing
    /// molecule's own strand (side 1), 2 = toggleable. Default 2222 (the standard chemistry,
    /// exactly the old code path). `LOCK_TOGGLE letters` is another way of writing it: the listed
    /// pointers 1, the others 2.
    pub pointers: [u8; 4],
    /// POINTERS_WEND 1: at binding, a fixed W starts at the end of its strand (default 0)
    pub pointers_wend: bool,
    /// POINTERS_FEND 1: at binding, a fixed F starts at the end of its strand (default 0)
    pub pointers_fend: bool,
    /// QSEARCH: `?` label tests search the whole partner strand
    pub qsearch: bool,
    /// EXACT_P1: `$` and `?` tests with P = 1 always succeed (off: about 1 in 2^25 fails, as in
    /// the C++ code, because the draw is rounded to f32)
    pub exact_p1: bool,
    /// PARASITEFREE: a product is placed only if it can copy itself (probe: bound to a copy of
    /// itself, mutation off, it makes an exact copy). Everything else is discarded.
    pub parasite_free: u8,
    /// PFPROB: with PARASITEFREE 2, the probability that a blocked exact copy is blocked (default 1)
    pub pf_prob: f64,
    /// PFSTRICT: the self-copy probe counts net gain (more than 2 copies of the sequence among
    /// the final active, final passive and released products), as Rstringmol's SelfReplicator
    /// does; default 0 = any released exact copy passes (docs/switches.md).
    pub pf_strict: bool,
    /// Strand displacement (design note): a free molecule may break into a reaction.
    pub displace: bool,
    /// Copy instructions after which a reaction can no longer be broken into.
    pub displace_k: f64,
    /// Overall scale on the displacement probability.
    pub displace_rate: f64,
    /// On displacement, undo the abandoned reaction's writes to both strands.
    pub displace_restore: bool,
    /// Two-sided reactions: the passive also runs its own code, one instruction after the
    /// active's each step.
    pub twosided: bool,
    /// Copies are built on a separate nascent strand (see reaction::copy_nascent).
    pub strandcopy: bool,
    /// OFFSPRINGLOG: copies.tsv gains a column of placed products (the count column is all
    /// attempts, as before), and lives.tsv records, per species and window, the molecules that
    /// died: how long they lived, how many placed products they made, and how many placed exact
    /// copies of them were made (their successful offspring).
    pub offspring_log: bool,
    /// EXECLOG 1 (docs: TANGO_PLAN, after the v3 review): exec.tsv records, per product, the
    /// strands that the `=` instructions building it used: whose code I was executing, which
    /// strand R read and which W wrote (active, passive or mixed), and which strand `%` cut.
    /// Off by default; on, it changes no other output.
    pub exec_log: bool,
    /// SPECIESFORGET 1: at each checkpoint forget species absent from the world (memory)
    pub species_forget: bool,
    /// DISTURB_*: every DISTURB_EVERY steps (0 = off) up to DISTURB_UNTIL (0 = no end), remove
    /// every molecule in DISTURB_SIZE^2 cells: one random square patch (DISTURB_MODE 1) or that
    /// many random cells across the world (DISTURB_MODE 2). Cells come from DISTURB_SEED and the step.
    pub disturb_every: u64,
    pub disturb_until: u64,
    pub disturb_size: usize,
    pub disturb_mode: u32,
    pub disturb_seed: u64,
    /// GZIPLOGS: popdy001.dat, species.tsv, copies.tsv and lives.tsv are written gzipped (.gz),
    /// one gzip member per checkpoint interval. Doesn't change the run.
    pub gziplogs: bool,
    /// CKPTKEEPEVERY n > 0: checkpoints at multiples of n are kept permanently.
    pub ckpt_keep_every: u64,
    /// TRANSLATE: `^C` switches `=` to translating letter pairs through a codon table.
    pub translate: bool,
    pub translate_seed: u64,
    pub translate_stop: bool,
    /// CELL_ENERGY (Part B candidate B1): copying costs conserved energy. Each cell holds energy
    /// (E_INIT at the start, capped at E_MAX) and gains E_INFLUX per step, diffusing to its four
    /// neighbours at rate E_DIFFUSE. Each molecule has a private tank (capped at E_MOL_MAX,
    /// overflow to its cell). A copy instruction (`=`) is paid from the executor's tank, then its
    /// cell: the charge is max(1, growth in total string length), so insertions pay for both
    /// symbols; it needs 2 units on hand, else it stalls (no pointer moves). A removed molecule
    /// returns E_RETURN per symbol plus its tank to its cell; so does a product with no room.
    pub cell_energy: bool,
    pub e_init: f64,
    pub e_max: f64,
    pub e_influx: f64,
    pub e_diffuse: f64,
    pub e_return: f64,
    pub e_mol_max: f64,
    /// LYSIS (with CELL_ENERGY): a `%` that cuts the executor's *partner* dissolves the cut piece
    /// instead of releasing it as a product: the executor's tank gains E_LYSIS per symbol (and,
    /// if the partner is emptied, E_LYSIS times the partner's tank).
    /// LYSIS 1: every partner cut is dissolved. LYSIS 2: only original partner material is: a
    /// cut dissolves only if nothing has been written onto the partner beyond what remains of
    /// the string it had when the bond formed; otherwise the piece is released as a product.
    pub lysis_mode: u8,
    pub e_lysis: f64,
    /// E_STEP (with CELL_ENERGY): every executed instruction costs this much, dissipated, paid
    /// from the executor's tank then its cell; an instruction that cannot be paid stalls.
    /// A length-independent running cost on top of the per-symbol copy cost.
    pub e_step: f64,
    /// PHASED 1: the grid is swept in phases, one cell colour at a time, so that molecules
    /// acting in the same phase cannot touch the same cells (see phased.rs, docs/phased_update.md).
    pub phased: bool,
    /// THREADS n: threads for the phases under PHASED 1 (0 = all cores). Output does not depend
    /// on it.
    pub threads: usize,
    /// VESICLES 1 (Part B candidate B2a, docs/b2_vesicles.md; smol-gpu only, `smol` rejects it):
    /// molecules live in well-mixed bags of at most V_CAP, one per slot of a VGRIDX x VGRIDY
    /// torus of vesicles; a full vesicle divides into a Moore neighbour slot, an occupied one dies
    /// whole with probability V_DECAY per step; V_SHUFFLE N > 0 reassigns every molecule at random
    /// every N steps (control). Seeds: V_SEED_N copies of the AGENT sequence in each of V_SEED
    /// vesicles at the centre. V_DEBUG 1: per-step membership and event logs (gate V3).
    /// Section 7's controls (one at a time): V_BREAK N releases every bond every N steps;
    /// V_MIGRATE N swaps each unit (a free molecule or a bound pair) with probability
    /// V_MIGRATE_FRAC with a same-size unit of another vesicle every N steps. V_MEMBERS_EVERY N:
    /// vesmembers.tsv.gz also every N steps (0: checkpoint steps only). V_DIVLOG 1: divlog.tsv.gz,
    /// every vesicle death and division (B2_PLAN.md's knockout lineages).
    pub vesicles: bool,
    pub vgridx: usize,
    pub vgridy: usize,
    pub v_cap: usize,
    pub v_decay: f64,
    pub v_shuffle: u64,
    pub v_break: u64,
    pub v_migrate: u64,
    pub v_migrate_frac: f64,
    pub v_members_every: u64,
    pub v_divlog: bool,
    /// B2b (docs/b2b_durability.md): V_DECAY_CHEM S > 0 makes a vesicle's death probability
    /// V_DECAY x w_v / w_seed, w_v the mean of its molecules' weights (a molecule's weight: the
    /// mean DECAY_CHEM-style symbol weight of its strand, table symbols::decay_weights(S,
    /// V_DECAY_CHEM_SEED), or its filler override), w_seed the first AGENT's weight.
    /// V_DECAY_CHEM_DECOUPLE 1: each vesicle uses a random other occupied vesicle's w_v.
    pub v_decay_chem: f64,
    pub v_decay_chem_seed: u64,
    pub v_decay_chem_decouple: bool,
    pub v_seed: usize,
    pub v_seed_n: usize,
    pub v_debug: bool,
    /// The language (docs/language_search.md): L_COPY, L_ARGS, L_LABEL, L_ORDER. Classic by default.
    pub lang: crate::symbols::Lang,
    /// the AGENT sequences, in file order (VESICLES seeds from these; GRIDPOS is not used)
    pub agent_seqs: Vec<Vec<u8>>,
    /// (sequence, x, y)
    pub agents: Vec<(Vec<u8>, usize, usize)>,
    /// Every key/value as read, for run.json.
    pub raw: Vec<(String, String)>,
}

fn strip(line: &str) -> &str {
    let l = line.trim();
    if l.starts_with('%') || l.starts_with('#') {
        ""
    } else {
        l
    }
}

impl Config {
    pub fn parse(text: &str) -> Result<Config, String> {
        let mut kv: HashMap<String, String> = HashMap::new();
        let mut raw = Vec::new();
        let mut agents = Vec::new();
        let mut agent_seqs = Vec::new();
        let mut agent_z: Vec<usize> = Vec::new();
        let mut cur: Option<Vec<u8>> = None;
        for line in text.lines() {
            let l = strip(line);
            if l.is_empty() {
                continue;
            }
            let mut it = l.split_whitespace();
            let key = it.next().unwrap().to_string();
            let rest: Vec<&str> = it.collect();
            match key.as_str() {
                "AGENT" => {
                    let seq = rest.first().ok_or("AGENT without a sequence")?;
                    cur = Some(seq.as_bytes().to_vec());
                    agent_seqs.push(seq.as_bytes().to_vec());
                }
                "GRIDPOS" => {
                    let seq = cur.clone().ok_or("GRIDPOS before any AGENT")?;
                    let x: usize = rest.first().and_then(|v| v.parse().ok()).ok_or("bad GRIDPOS")?;
                    let y: usize = rest.get(1).and_then(|v| v.parse().ok()).ok_or("bad GRIDPOS")?;
                    let z: usize = rest.get(2).and_then(|v| v.parse().ok()).unwrap_or(0);
                    agents.push((seq, x, y));
                    agent_z.push(z);
                }
                _ => {
                    if let Some(v) = rest.first() {
                        kv.insert(key.clone(), v.to_string());
                        raw.push((key, v.to_string()));
                    }
                }
            }
        }
        let get = |k: &str| kv.get(k).cloned();
        let num = |k: &str, d: f64| -> Result<f64, String> {
            match get(k) {
                Some(v) => v.parse::<f64>().map_err(|_| format!("bad value for {k}: {v}")),
                None => Ok(d),
            }
        };
        // seeds: integers exactly (an f64 would merge seeds above 2^53); other forms as before
        let int = |k: &str, d: u64| -> Result<u64, String> {
            match get(k) {
                Some(v) => match v.trim().parse::<u64>() {
                    Ok(n) => Ok(n),
                    Err(_) => v.parse::<f64>().map(|f| f as u64).map_err(|_| format!("bad value for {k}: {v}")),
                },
                None => Ok(d),
            }
        };
        // output intervals are step divisors: 0 (or anything below 1) would panic mid-run
        for k in ["POPDYEVERY", "SNAPEVERY", "COPYEVERY", "CKPTEVERY"] {
            if num(k, 1.0)? as u64 == 0 {
                return Err(format!("{k} must be at least 1"));
            }
        }
        let mutate = match get("MUTATE") {
            Some(v) => v.parse::<f32>().map_err(|_| format!("bad MUTATE {v}"))?,
            None => return Err("MUTATE is required (spec: Copying and mutation)".into()),
        };
        let gridx = num("GRIDX", 125.0)? as usize;
        let gridy = num("GRIDY", 100.0)? as usize;
        let depth = (num("DEPTH", 1.0)? as usize).max(1);
        for (i, (_, x, y)) in agents.iter_mut().enumerate() {
            if *x >= gridx || *y >= gridy || agent_z[i] >= depth {
                return Err(format!("GRIDPOS {x} {y} {} is outside the {gridx}x{gridy}x{depth} grid", agent_z[i]));
            }
            *x += agent_z[i] * gridx; // slices sit side by side in storage
        }
        let cell_energy = num("CELL_ENERGY", 0.0)? != 0.0;
        let lysis_mode = num("LYSIS", 0.0)? as u8;
        let lysis = lysis_mode > 0;
        if lysis_mode > 2 {
            return Err("LYSIS is 0, 1 or 2".into());
        }
        let (e_diffuse, e_return, e_lysis) = (num("E_DIFFUSE", 0.05)?, num("E_RETURN", 0.85)?, num("E_LYSIS", 0.85)?);
        if !(0.0..=0.25).contains(&e_diffuse) || !(0.0..=1.0).contains(&e_return) || !(0.0..=1.0).contains(&e_lysis) {
            return Err("need 0 <= E_DIFFUSE <= 0.25, 0 <= E_RETURN <= 1, 0 <= E_LYSIS <= 1".into());
        }
        if lysis && !cell_energy {
            return Err("LYSIS needs CELL_ENERGY 1".into());
        }
        if cell_energy {
            let bad = [("STRANDCOPY", "STRANDCOPY"), ("DISPLACE", "DISPLACE"), ("VERTICAL", "VERTICAL")];
            for (k, name) in bad {
                if num(k, 0.0)? != 0.0 {
                    return Err(format!("CELL_ENERGY is not implemented with {name}"));
                }
            }
            if depth > 1 {
                return Err("CELL_ENERGY is not implemented with DEPTH > 1".into());
            }
        }
        // POINTERS (docs/two_to_tango.md section 2): four digits, each 1, 2 or 3
        // LOCK_TOGGLE letters (Simon's narrowing, status notes 3.3 item 2): another way of
        // writing POINTERS with digits 1 and 2 only: each listed pointer (I R W F, any order) is
        // locked on string 1 (the executing molecule's own strand, side 1), the others toggleable.
        // `LOCK_TOGGLE -` (or no letters) = none locked.
        let lock = match get("LOCK_TOGGLE") {
            None => None,
            Some(v) => {
                if get("POINTERS").is_some() {
                    return Err("give POINTERS or LOCK_TOGGLE, not both".into());
                }
                let mut d = crate::reaction::POINTERS_DEFAULT;
                if v != "-" {
                    for c in v.bytes() {
                        let k = match c {
                            b'I' => 0,
                            b'R' => 1,
                            b'W' => 2,
                            b'F' => 3,
                            _ => return Err(format!("LOCK_TOGGLE takes letters from IRWF, not {v}")),
                        };
                        if d[k] == 1 {
                            return Err(format!("LOCK_TOGGLE {v}: {} given twice", c as char));
                        }
                        d[k] = 1;
                    }
                }
                Some(d)
            }
        };
        let pointers = match get("POINTERS") {
            None => lock.unwrap_or(crate::reaction::POINTERS_DEFAULT),
            Some(v) => crate::reaction::parse_pointers(&v)?,
        };
        let pointers_wend = num("POINTERS_WEND", 0.0)? != 0.0;
        let pointers_fend = num("POINTERS_FEND", 0.0)? != 0.0;
        if pointers != crate::reaction::POINTERS_DEFAULT || pointers_wend || pointers_fend {
            // section 2: one experiment at a time
            for k in ["VESICLES", "STRANDCOPY", "TRANSLATE", "TWOSIDED", "DISPLACE"] {
                if num(k, 0.0)? != 0.0 {
                    return Err(format!("POINTERS / POINTERS_WEND / POINTERS_FEND are not implemented with {k}"));
                }
            }
        }
        let phased = num("PHASED", 0.0)? != 0.0;
        if phased {
            // TWOSIDED (products beside the passive) and DISPLACE (breaking into a neighbour's
            // pair) reach beyond an action's radius-1 footprint; VERTICAL moves molecules and
            // DEPTH changes the neighbourhood; TRACESEQ is not implemented in the phased path
            for k in ["TWOSIDED", "DISPLACE", "VERTICAL"] {
                if num(k, 0.0)? != 0.0 {
                    return Err(format!("PHASED is not implemented with {k}"));
                }
            }
            if depth > 1 {
                return Err("PHASED is not implemented with DEPTH > 1".into());
            }
            if kv.contains_key("TRACESEQ") {
                return Err("PHASED is not implemented with TRACESEQ".into());
            }
        }
        let vesicles = num("VESICLES", 0.0)? != 0.0;
        let (vgridx, vgridy, v_cap) = (num("VGRIDX", 20.0)? as usize, num("VGRIDY", 20.0)? as usize, num("V_CAP", 40.0)? as usize);
        let (v_seed, v_seed_n) = (num("V_SEED", 9.0)? as usize, num("V_SEED_N", 20.0)? as usize);
        let v_decay = num("V_DECAY", 0.0002)?;
        let (v_shuffle, v_break, v_migrate) = (num("V_SHUFFLE", 0.0)? as u64, num("V_BREAK", 0.0)? as u64, num("V_MIGRATE", 0.0)? as u64);
        let (v_migrate_frac, v_members_every) = (num("V_MIGRATE_FRAC", 1.0)?, num("V_MEMBERS_EVERY", 0.0)? as u64);
        let v_divlog = num("V_DIVLOG", 0.0)? != 0.0;
        let v_decay_chem = num("V_DECAY_CHEM", 0.0)?;
        let v_decay_chem_seed = int("V_DECAY_CHEM_SEED", 1)?;
        let v_decay_chem_decouple = num("V_DECAY_CHEM_DECOUPLE", 0.0)? != 0.0;
        if !vesicles && (v_shuffle + v_break + v_migrate + v_members_every > 0 || v_divlog || v_decay_chem != 0.0 || v_decay_chem_decouple) {
            return Err("V_SHUFFLE, V_BREAK, V_MIGRATE, V_MEMBERS_EVERY, V_DIVLOG and V_DECAY_CHEM need VESICLES 1".into());
        }
        if v_decay_chem != 0.0 && v_decay_chem < 1.0 {
            return Err("V_DECAY_CHEM must be 0 (off) or a spread S >= 1".into());
        }
        if v_decay_chem_decouple && v_decay_chem == 0.0 {
            return Err("V_DECAY_CHEM_DECOUPLE needs V_DECAY_CHEM > 0".into());
        }
        if vesicles {
            // docs/b2_vesicles.md section 7: one mixing control at a time
            if [v_shuffle, v_break, v_migrate].iter().filter(|&&n| n > 0).count() > 1 {
                return Err("VESICLES: V_SHUFFLE, V_BREAK and V_MIGRATE are mutually exclusive".into());
            }
            if !(0.0..=1.0).contains(&v_migrate_frac) {
                return Err("VESICLES: V_MIGRATE_FRAC must be in 0..1".into());
            }
            if v_shuffle.max(v_break).max(v_migrate) > u32::MAX as u64 {
                return Err("VESICLES: V_SHUFFLE, V_BREAK and V_MIGRATE must be below 2^32".into());
            }
        }
        if vesicles {
            // docs/b2_vesicles.md section 2: options that do not apply to bags of molecules
            let on = |k: &str, off: f64| -> Result<bool, String> { Ok(kv.contains_key(k) && num(k, off)? != off) };
            let mut bad: Vec<&str> = Vec::new();
            for k in ["CELL_ENERGY", "PHASED", "STRANDCOPY", "TRANSLATE", "TWOSIDED", "DISPLACE", "VERTICAL", "PARASITEFREE", "COMPAT_PARTNER", "ENCOUNTER_TURN", "DAMAGE", "DISTURB_EVERY"] {
                if on(k, 0.0)? {
                    bad.push(k);
                }
            }
            for k in ["RATE_MIN", "RATE_MAX"] {
                if on(k, 1.0)? {
                    bad.push(k);
                }
            }
            if depth > 1 {
                bad.push("DEPTH > 1");
            }
            if kv.contains_key("TRACESEQ") {
                bad.push("TRACESEQ");
            }
            if !bad.is_empty() {
                return Err(format!("VESICLES 1 does not go with {}", bad.join(", ")));
            }
            if vgridx < 3 || vgridy < 3 {
                return Err("VESICLES: VGRIDX and VGRIDY must be at least 3".into());
            }
            if !(2..=64).contains(&v_cap) {
                return Err("VESICLES: V_CAP must be 2 to 64".into());
            }
            if !(0.0..=1.0).contains(&v_decay) {
                return Err("VESICLES: V_DECAY must be in 0..1".into());
            }
            if v_seed == 0 || v_seed > vgridx * vgridy || v_seed_n == 0 || v_seed_n > v_cap {
                return Err("VESICLES: need 1 <= V_SEED <= VGRIDX * VGRIDY and 1 <= V_SEED_N <= V_CAP".into());
            }
            if agent_seqs.is_empty() {
                return Err("VESICLES: no AGENT sequence to seed with".into());
            }
        }
        let lang = crate::symbols::Lang {
            copy: num("L_COPY", 1.0)? as u8,
            args: num("L_ARGS", 0.0)? as u8,
            label: num("L_LABEL", 1.0)? as u8,
            order: num("L_ORDER", 0.0)? as u8,
        };
        for (k, v, max) in [("L_COPY", num("L_COPY", 1.0)?, 2.0), ("L_ARGS", num("L_ARGS", 0.0)?, 1.0), ("L_LABEL", num("L_LABEL", 1.0)?, 2.0), ("L_ORDER", num("L_ORDER", 0.0)?, 1.0)] {
            if v.fract() != 0.0 || !(0.0..=max).contains(&v) {
                return Err(format!("{k} must be an integer from 0 to {max}"));
            }
        }
        if !lang.is_classic() {
            // docs/language_search.md section 1: the classic grid only (CPU default and PHASED)
            let on = |k: &str| -> Result<bool, String> { Ok(num(k, 0.0)? != 0.0) };
            let mut bad: Vec<&str> = Vec::new();
            for k in ["VESICLES", "STRANDCOPY", "TRANSLATE", "TWOSIDED", "DISPLACE", "QSEARCH"] {
                if on(k)? {
                    bad.push(k);
                }
            }
            // a coarse `=` copies a whole template in one instruction, which CELL_ENERGY's
            // per-instruction charge (2 units on hand) does not cover
            if lang.copy == 0 && on("CELL_ENERGY")? {
                bad.push("CELL_ENERGY (with L_COPY 0)");
            }
            if !bad.is_empty() {
                return Err(format!("L_COPY/L_ARGS/L_LABEL/L_ORDER other than classic do not go with {}", bad.join(", ")));
            }
        }
        let exec_log = num("EXECLOG", 0.0)? != 0.0;
        if exec_log {
            // products made outside the active's `%` (the passive's program, a nascent strand,
            // a lysed partner) or in vesicles are not logged
            for k in ["TWOSIDED", "STRANDCOPY", "LYSIS", "VESICLES"] {
                if num(k, 0.0)? != 0.0 {
                    return Err(format!("EXECLOG is not implemented with {k}"));
                }
            }
        }
        if lang.copy != 2 && agent_seqs.iter().any(|s| s.contains(&b'+')) {
            return Err("AGENT: `+` is a symbol only with L_COPY 2".into());
        }
        Ok(Config {
            lang,
            vesicles,
            vgridx,
            vgridy,
            v_cap,
            v_decay,
            v_shuffle,
            v_break,
            v_migrate,
            v_migrate_frac,
            v_members_every,
            v_divlog,
            v_decay_chem,
            v_decay_chem_seed,
            v_decay_chem_decouple,
            v_seed,
            v_seed_n,
            v_debug: num("V_DEBUG", 0.0)? != 0.0,
            agent_seqs,
            gridx,
            gridy,
            decay: num("DECAY", 0.0005)?,
            damage: num("DAMAGE", 0.0)?,
            damage_shield_bound: num("DAMAGE_SHIELD_BOUND", 0.0)? != 0.0,
            rate_min: num("RATE_MIN", 1.0)?,
            rate_max: num("RATE_MAX", 1.0)?,
            vertical: num("VERTICAL", 0.0)? != 0.0,
            depth,
            shade: num("SHADE", 0.0)?,
            decay_chem: num("DECAY_CHEM", 0.0)?,
            decay_chem_seed: int("DECAY_CHEM_SEED", 1)?,
            mutate,
            maxl: num("MAXLEN", 2000.0)? as usize,
            seed: int("RANDSEED", 1)?,
            nsteps: num("NSTEPS", 1_000_000.0)? as u64,
            popdy_every: num("POPDYEVERY", 100.0)? as u64,
            snap_every: num("SNAPEVERY", 500.0)? as u64,
            copy_every: num("COPYEVERY", 1000.0)? as u64,
            ckpt_every: num("CKPTEVERY", 50_000.0)? as u64,
            keep_ckpt: num("KEEPCKPT", 3.0)? as usize,
            live_every: num("LIVEEVERY", 0.0)? as u64,
            bindlen: num("BINDLEN", 0.0)? as usize,
            bind_t: num("BIND_T", 0.0)?,
            compat_partner: num("COMPAT_PARTNER", 0.0)? != 0.0,
            decay_independent: num("DECAY_INDEPENDENT", 0.0)? != 0.0,
            encounter_turn: num("ENCOUNTER_TURN", 0.0)? != 0.0,
            compat_deletion: num("COMPAT_DELETION", 0.0)? != 0.0,
            pointers,
            pointers_wend,
            pointers_fend,
            qsearch: num("QSEARCH", 0.0)? != 0.0,
            exact_p1: num("EXACT_P1", 0.0)? != 0.0,
            parasite_free: num("PARASITEFREE", 0.0)? as u8,
            pf_prob: num("PFPROB", 1.0)?,
            pf_strict: num("PFSTRICT", 0.0)? != 0.0,
            displace: num("DISPLACE", 0.0)? != 0.0,
            displace_k: num("DISPLACE_K", 10.0)?,
            displace_rate: num("DISPLACE_RATE", 1.0)?,
            displace_restore: num("DISPLACE_RESTORE", 0.0)? != 0.0,
            twosided: num("TWOSIDED", 0.0)? != 0.0,
            strandcopy: num("STRANDCOPY", 0.0)? != 0.0,
            offspring_log: num("OFFSPRINGLOG", 0.0)? != 0.0,
            exec_log,
            species_forget: num("SPECIESFORGET", 0.0)? != 0.0,
            disturb_every: num("DISTURB_EVERY", 0.0)? as u64,
            disturb_until: num("DISTURB_UNTIL", 0.0)? as u64,
            disturb_size: num("DISTURB_SIZE", 7.0)? as usize,
            disturb_mode: num("DISTURB_MODE", 1.0)? as u32,
            disturb_seed: int("DISTURB_SEED", 1)?,
            gziplogs: num("GZIPLOGS", 0.0)? != 0.0,
            ckpt_keep_every: num("CKPTKEEPEVERY", 0.0)? as u64,
            translate: num("TRANSLATE", 0.0)? != 0.0,
            translate_seed: int("TRANSLATE_SEED", 1)?,
            translate_stop: num("TRANSLATE_STOP", 0.0)? != 0.0,
            cell_energy,
            e_init: num("E_INIT", 80.0)?,
            e_max: num("E_MAX", 80.0)?,
            e_influx: num("E_INFLUX", 0.005)?,
            e_diffuse,
            e_return,
            e_mol_max: num("E_MOL_MAX", 80.0)?,
            lysis_mode,
            e_lysis,
            e_step: num("E_STEP", 0.0)?,
            phased,
            threads: num("THREADS", 1.0)? as usize,
            agents,
            raw,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const BASE: &str = "MUTATE 0.0002\nAGENT ABC$=?>\nGRIDPOS 1 1\n";

    /// Code review 19 Dec 2026 items 4 and 5: seeds are exact integers; zero intervals rejected.
    #[test]
    fn seeds_exact_and_zero_intervals_rejected() {
        let seed = |v: &str| Config::parse(&format!("{BASE}RANDSEED {v}\n")).unwrap().seed;
        assert_eq!(seed("9007199254740992"), 9007199254740992);
        assert_eq!(seed("9007199254740993"), 9007199254740993);
        assert_eq!(seed("18018"), 18018);
        assert_eq!(seed("18018.0"), 18018); // non-integer forms as before
        assert_eq!(Config::parse(BASE).unwrap().seed, 1);
        assert!(Config::parse(&format!("{BASE}RANDSEED x\n")).is_err());
        for k in ["POPDYEVERY", "SNAPEVERY", "COPYEVERY", "CKPTEVERY"] {
            for v in ["0", "0.5", "-1"] {
                assert!(Config::parse(&format!("{BASE}{k} {v}\n")).is_err(), "{k} {v} accepted");
            }
            assert!(Config::parse(&format!("{BASE}{k} 1\n")).is_ok());
        }
        assert!(Config::parse(&format!("{BASE}LIVEEVERY 0\n")).is_ok());
    }

    /// docs/language_search.md section 1 / gate "Rejections".
    #[test]
    fn language_switches_rejected_where_they_do_not_apply() {
        for l in ["L_COPY 0", "L_COPY 2", "L_ARGS 1", "L_LABEL 0", "L_LABEL 2", "L_ORDER 1"] {
            assert!(Config::parse(&format!("{BASE}{l}\n")).is_ok(), "{l}");
            assert!(Config::parse(&format!("{BASE}{l}\nPHASED 1\n")).is_ok(), "{l} PHASED");
            for other in ["VESICLES 1", "STRANDCOPY 1", "TRANSLATE 1\nSTRANDCOPY 1", "TWOSIDED 1", "DISPLACE 1", "QSEARCH 1"] {
                let e = Config::parse(&format!("{BASE}{l}\n{other}\n"));
                assert!(e.is_err(), "{l} with {other} accepted");
            }
            // the classic values of the switches are allowed with everything
            assert!(Config::parse(&format!("{BASE}L_COPY 1\nL_ARGS 0\nL_LABEL 1\nL_ORDER 0\nQSEARCH 1\n")).is_ok());
        }
        assert!(Config::parse(&format!("{BASE}L_COPY 0\nCELL_ENERGY 1\n")).is_err());
        assert!(Config::parse(&format!("{BASE}L_COPY 2\nCELL_ENERGY 1\n")).is_ok());
        for bad in ["L_COPY 3", "L_ARGS 2", "L_LABEL 3", "L_ORDER 2", "L_COPY 1.5", "L_ARGS -1"] {
            assert!(Config::parse(&format!("{BASE}{bad}\n")).is_err(), "{bad}");
        }
        // `+` is a symbol only in L_COPY 2
        assert!(Config::parse("MUTATE 0\nAGENT A=+B+C\nGRIDPOS 1 1\n").is_err());
        assert!(Config::parse("MUTATE 0\nL_COPY 2\nAGENT A=+B+C\nGRIDPOS 1 1\n").is_ok());
        let c = Config::parse(&format!("{BASE}L_COPY 2\nL_ARGS 1\nL_LABEL 0\nL_ORDER 1\n")).unwrap();
        assert_eq!(c.lang.code(), "2101");
        assert!(Config::parse(BASE).unwrap().lang.is_classic());
    }
}
