//! smol-gpu: PHASED on CUDA (docs/gpu_phased_spike.md, docs/gpu_buildout.md).
//!
//! smol-gpu resume [OPTIONS] CKPT...   continue checkpoints (each in its own run directory)
//! smol-gpu run [OPTIONS] CONF...      start runs (each in the directory of its config)
//!
//! Each run writes what `smol run/resume ... --set PHASED=1` writes in its directory, byte for
//! byte: popdy001.dat, species.tsv, copies.tsv, grid.snap, live.grid/live.json, checkpoints (with
//! KEEPCKPT, CKPTKEEPEVERY, GZIPLOGS, SPECIESFORGET) and the progress lines smol prints (all but
//! the steps/s figure identical). Species ids come from species.tsv(.gz) in the run's directory,
//! as in smol. Supported: the classic chemistry and the B1 chemistry (CELL_ENERGY, LYSIS 1/2,
//! E_STEP, the E_* parameters, OFFSPRINGLOG: energy.tsv, energy_sp.tsv, lives.tsv and the placed
//! column of copies.tsv); see `supported`. The f64 sums behind energy.tsv are done on the host in
//! the CPU's order (`ledger`), from logs the kernels keep in that order.
//!
//! Options: --nsteps N (run to step N, as smol), --steps S (run S steps), --set KEY=VALUE and
//! --reseed S (as smol resume), --log NAME (each run's progress lines go to NAME in its
//! directory, appended; default: stdout for one run, log.txt for a batch), --check (compare every
//! step with the CPU PHASED world), --stats (counters), --profile (time the kernels separately;
//! adds a sync per kernel), --device D, --drain D (at most D steps between species-stream drains;
//! default and maximum: the smallest output interval; drains happen at every output step, and
//! each batch's outputs are written while the GPU runs the next), --coop C (alignments of more than C cells use the
//! whole warp), --bcache N (binding cache entries, a power of two; 0 = none), --species-table N
//! (known-species table entries per world, a power of two; 0 = none), --align queue|warp
//! (large alignments: queued and computed by thread blocks, or by the warp inside the act kernel;
//! default: warp for one world, queue for a batch).
//!
//! A drain also comes early, before D steps, when one of the per-drain logs (species stream,
//! sequence arena, kin pairs, energy records, field log, deaths) might not take another step:
//! the run goes on as before, with the same results. --test-early-drain N forces one after every
//! N steps of a batch as well (a test of that path).
//!
//! Several inputs run as one batch (same grid and chemistry, same number of steps). smol-gpu's
//! own messages go to stderr.

use cudarc::driver::{CudaContext, CudaSlice, CudaStream, DevicePtr, DeviceRepr, LaunchConfig, PushKernelArg};
use cudarc::nvrtc::Ptx;
use smol::config::Config;
use smol::output::{checkpoint_text, forget_line, progress_line, prune_checkpoints, read_species, write_checkpoint, write_checkpoint_raw, Output};
use smol::rng::{Rng, Xoshiro};
use smol::world::{Bond, EnergyStats, LifeAgg, Observer, Stats, World};
use std::collections::{HashMap, HashSet};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

mod ves;

const MAXB: usize = 2048;
/// u32 words per Cell (see phased.cu): 0 slot, 1 species, 2 len | hi << 16, 3 dirty | side << 8
/// | xm << 16 (EXECLOG),
/// 4 partner, 5..9 pointer positions (word 5 + k: pointer k, side 0 | side 1 << 16), 9 sp_act,
/// 10 sp_pas, 11 p0, 12 copied, 13 orig (active's | passive's << 16), 14 made, 15 copied
/// (OFFSPRINGLOG's, the molecule's)
const CW: usize = 16;
/// u64 words per Ev
const EW: usize = 14;
/// u64 words per ED (an action's energy flows)
const EDW: usize = 10;
/// cells per block of field_kernel (phased.cu FB)
const FB: usize = 256;
/// u64 words per stream record (Rec)
const RW: usize = 5;
const NSTATS: usize = 17;
/// queues of large alignments (phased.cu NQ)
const NQ: usize = 4;
/// per-world counters (phased.cu C_*; 12.. VESICLES's)
const NCTR: usize = 21;
/// threads per block of the act kernel
const ACT_BLOCK: u32 = 128;
const HANDLE: u32 = 0x8000_0000;
const EMPTY: u8 = 0;
const FREE: u8 = 1;
const ACTIVE: u8 = 2;
const PASSIVE: u8 = 3;
// stream record kinds (phased.cu SK_*)
const SK_PLACED: u8 = 1;
const SK_LOST: u8 = 2;
/// flag: the species id is known (in `off`); no sequence
const SK_ID: u8 = 4;

fn die(msg: &str) -> ! {
    eprintln!("smol-gpu: {msg}");
    std::process::exit(1)
}

/// `die` with a path and an error (as `unwrap_or_else(|e| bail(path, e))`).
fn bail<T>(what: &Path, e: impl std::fmt::Display) -> T {
    die(&format!("{}: {e}", what.display()))
}

// ---- sequence keys (phased.cu seq_key) ----

fn mix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn gpu_key(p: &[u8]) -> u128 {
    let n = p.len() as u64;
    let mut h1 = 0x243f_6a88_85a3_08d3u64 ^ n;
    let mut h2 = 0x1319_8a2e_0370_7344u64.wrapping_add(n);
    for ch in p.chunks(8) {
        let mut w = 0u64;
        for (b, &c) in ch.iter().enumerate() {
            w |= (c as u64) << (8 * b);
        }
        h1 = mix64(h1 ^ w);
        h2 = mix64(h2.rotate_left(29) ^ w.wrapping_mul(0xd6e8_feb8_6659_fd93));
    }
    let lo = mix64(h1 ^ (h2 >> 7));
    let hi = mix64(h2 ^ (h1 << 3));
    ((hi as u128) << 64) | lo as u128
}

// ---- inputs ----

struct Nop;
impl Observer for Nop {
    fn new_species(&mut self, _: u32, _: u64, _: i64, _: i64, _: &[u8]) {}
    fn product(&mut self, _: u32, _: u32, _: u32, _: bool) {}
}

/// One run: its directory, config, the world as loaded, its outputs and the host's species state.
struct Run {
    dir: PathBuf,
    cfg: Config,
    cfg_text: String,
    /// checkpoint text (resume) or None (run)
    text: Option<String>,
    world: World,
    /// species known at the start: (id, sequence), as smol registers them (for --check)
    known: Vec<(u32, Vec<u8>)>,
    // host species state: GPU key -> id (World::species), next id, SPECIESFORGET's cutoff
    map: smol::FastMap<u128, u32>,
    next_species: u32,
    forget_cutoff: u32,
    rng: Xoshiro,
    step: u64,
    /// step at which the world died out (the run stops there, as smol's does)
    extinct: Option<u64>,
    out: Output,
    /// where smol's stdout lines go
    log: Box<dyn Write + Send>,
    /// checkpoints written, oldest first (KEEPCKPT)
    ckpts: Vec<String>,
    /// the progress line's counters since the last line
    stats: Stats,
    /// CELL_ENERGY: the energy.tsv window's flows (World::e_stats); OFFSPRINGLOG: the lives.tsv
    /// window's totals (World::lives)
    e_stats: EnergyStats,
    lives: smol::FastMap<u32, LifeAgg>,
    /// --check: the ledger's total at the start of the current energy.tsv window
    ledger0: f64,
    start: Instant,
    /// VESICLES: the vesicles.tsv window's counters; V_DEBUG's log
    vstats: ves::VStats,
    vdebug: Option<ves::Debug>,
}

fn read_gz(path: &Path) -> String {
    let f = std::fs::File::open(path).unwrap_or_else(|e| die(&format!("{}: {e}", path.display())));
    let mut t = String::new();
    flate2::read::GzDecoder::new(f).read_to_string(&mut t).unwrap_or_else(|e| die(&format!("{}: {e}", path.display())));
    t
}

fn open_log(dir: &Path, name: Option<&str>) -> Box<dyn Write + Send> {
    match name {
        None => Box::new(std::io::stdout()),
        Some(n) => {
            let f = std::fs::OpenOptions::new().create(true).append(true).open(dir.join(n)).unwrap_or_else(|e| die(&format!("{}: {e}", dir.join(n).display())));
            Box::new(std::io::LineWriter::new(f))
        }
    }
}

/// `f` for every run, on up to as many threads as cores (each run's state is its own: species
/// map, outputs, log), in batches of consecutive runs; returns the results in run order.
fn par_runs<T: Send>(runs: &mut [Run], f: impl Fn(usize, &mut Run) -> T + Sync) -> Vec<T> {
    let nt = std::thread::available_parallelism().map_or(1, |n| n.get()).min(runs.len());
    if nt <= 1 {
        return runs.iter_mut().enumerate().map(|(w, r)| f(w, r)).collect();
    }
    let per = runs.len().div_ceil(nt);
    let f = &f;
    std::thread::scope(|sc| {
        let hs: Vec<_> = runs
            .chunks_mut(per)
            .enumerate()
            .map(|(i, ch)| sc.spawn(move || ch.iter_mut().enumerate().map(|(j, r)| f(i * per + j, r)).collect::<Vec<T>>()))
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    })
}

/// As smol run / smol resume up to the start of the step loop.
fn load(path: &Path, resume: bool, sets: &[String], reseed: Option<u64>, log: Option<&str>) -> Run {
    let dir = path.parent().map(|d| if d.as_os_str().is_empty() { Path::new(".") } else { d }).unwrap_or(Path::new(".")).to_path_buf();
    let (cfg, cfg_text, text, world, known, out) = if resume {
        let text = read_gz(path);
        let lines: Vec<&str> = text.lines().collect();
        let ci = lines.iter().position(|l| l.starts_with("CONFIG ")).unwrap_or_else(|| die("no CONFIG in checkpoint"));
        let n: usize = lines[ci][7..].trim().parse().unwrap();
        let mut cfg_text = lines[ci + 1..ci + 1 + n].join("\n");
        for kv in sets {
            let (k, v) = kv.split_once('=').unwrap_or_else(|| die("--set needs KEY=VALUE"));
            cfg_text = format!("{cfg_text}\n{k} {v}");
        }
        let cfg = vworld(Config::parse(&cfg_text).unwrap_or_else(|e| bail(path, e)));
        supported(&cfg).unwrap_or_else(|e| bail(path, e));
        let mut world = World::restore(&cfg, &text).unwrap_or_else(|e| bail(path, e));
        if let Some(s) = reseed {
            world.rng = Xoshiro::new(s);
        }
        // with SPECIESFORGET only those the run's registry held, as smol resume
        let keep = world.resume_keep();
        let known = read_species(&dir, world.next_species, keep.as_deref()).unwrap_or_else(|e| die(&e));
        let out = Output::new(&dir, cfg.gziplogs).unwrap_or_else(|e| bail(path, e));
        (cfg, cfg_text, Some(text), world, known, out)
    } else {
        if !sets.is_empty() || reseed.is_some() {
            die("--set and --reseed are for resume");
        }
        let cfg_text = std::fs::read_to_string(path).unwrap_or_else(|e| bail(path, e));
        let cfg = vworld(Config::parse(&cfg_text).unwrap_or_else(|e| bail(path, e)));
        supported(&cfg).unwrap_or_else(|e| bail(path, e));
        for f in ["popdy001.dat", "species.tsv", "copies.tsv", "grid.snap"] {
            if dir.join(f).exists() {
                die(&format!("{}: {f} already exists there; run in an empty directory", dir.display()));
            }
        }
        let mut out = Output::new(&dir, cfg.gziplogs).unwrap_or_else(|e| bail(path, e));
        let world = World::new(&cfg, &mut out).unwrap_or_else(|e| bail(path, e));
        if cfg.vesicles {
            let mut cells = vec![None; cfg.gridx * cfg.gridy];
            for m in world.mols().iter().filter(|m| m.alive) {
                cells[m.y * cfg.gridx + m.x] = Some((m.species, false));
            }
            out.snapshot_frame(0, cfg.vgridx, cfg.vgridy, &ves::frame(&cells, cfg.v_cap)).unwrap_or_else(|e| bail(path, e));
        } else {
            out.snapshot(&world).unwrap_or_else(|e| bail(path, e));
        }
        // the seed molecules' species (World::new registered exactly these)
        let known = world.mols().iter().filter(|m| m.alive).map(|m| (m.species, m.strand.seq().to_vec())).collect();
        (cfg, cfg_text, None, world, known, out)
    };
    let mut map = smol::FastMap::default();
    for (id, seq) in &known {
        map.insert(gpu_key(seq), *id);
    }
    let mut out = out;
    if cfg.exec_log {
        out.enable_exec(&dir).unwrap_or_else(|e| bail(path, e));
    }
    if cfg.offspring_log {
        out.enable_offspring(&dir).unwrap_or_else(|e| bail(path, e));
    }
    let vdebug = if cfg.vesicles && cfg.v_debug { Some(ves::Debug::open(&dir).unwrap_or_else(|e| bail(path, e))) } else { None };
    if let Some(wt) = world.vweights() {
        // B2b V_DECAY_CHEM: the symbol weights (as smol writes DECAY_CHEM's), and the seed's weight
        let mut t = String::from("symbol\tweight\n");
        for &c in smol::symbols::KEY.iter() {
            t += &format!("{}\t{:.17e}\n", c as char, wt[c as usize]);
        }
        t += &format!("# w_seed\t{:.17e}\n", World::seq_weight(wt, &cfg.agent_seqs[0]));
        std::fs::write(dir.join("decay_weights.tsv"), t).unwrap_or_else(|e| bail(path, e));
    }
    Run {
        vstats: ves::VStats::default(),
        vdebug,
        e_stats: EnergyStats::default(),
        lives: smol::FastMap::default(),
        ledger0: world.total_energy(),
        log: open_log(&dir, log),
        dir,
        cfg,
        cfg_text,
        text,
        rng: world.rng.clone(),
        step: world.step,
        next_species: world.next_species,
        // SPECIESFORGET: the checkpoint's cutoff (NEXTSPECIES for an old one); a fresh world 1
        forget_cutoff: world.forget_cutoff,
        world,
        known,
        map,
        extinct: None,
        out,
        ckpts: Vec::new(),
        stats: Stats::default(),
        start: Instant::now(),
    }
}

/// A CPU world in the same state as the run's start (for --check), with THREADS 1.
fn cpu_world(r: &Run) -> World {
    let mut cfg = r.cfg.clone();
    cfg.threads = 1;
    match &r.text {
        Some(t) => {
            let mut w = World::restore(&cfg, t).unwrap();
            w.rng = r.world.rng.clone();
            for (id, seq) in &r.known {
                w.known_species(*id, seq);
            }
            w.forget_kept = None; // the registry is loaded; the cutoff is the checkpoint's
            w
        }
        None => World::new(&cfg, &mut Nop).unwrap(),
    }
}

/// VESICLES: the World it is stored as (ves.rs); other configs as they are.
fn vworld(c: Config) -> Config {
    if c.vesicles { ves::world_cfg(&c) } else { c }
}

/// The options implemented: the classic chemistry and the B1 chemistry (CELL_ENERGY, LYSIS,
/// E_STEP, OFFSPRINGLOG) under PHASED 1; VESICLES 1 (B2a, classic chemistry, OFFSPRINGLOG).
fn supported(c: &Config) -> Result<(), String> {
    let env = |k: &str| std::env::var_os(k).is_some();
    let off = [
        (!c.phased && !c.vesicles, "PHASED 0 (the GPU runs PHASED 1 only; add --set PHASED=1)"),
        (env("SMOL_CUTLOG") || env("SMOL_LYSISLOG"), "SMOL_CUTLOG / SMOL_LYSISLOG"),
        (c.parasite_free != 0, "PARASITEFREE"),
        (c.strandcopy, "STRANDCOPY"),
        (c.translate, "TRANSLATE"),
        (c.decay_chem > 0.0, "DECAY_CHEM"),
        (c.decay_independent, "DECAY_INDEPENDENT"),
        (!(c.rate_min >= 1.0 && c.rate_max >= 1.0), "RATE_MIN/RATE_MAX other than 1"),
        (c.vesicles && old_rules(c) != 0, "COMPAT_PARTNER/ENCOUNTER_TURN/COMPAT_DELETION with VESICLES"),
        (c.qsearch, "QSEARCH"),
        (c.exact_p1, "EXACT_P1"),
        (c.bindlen != 0, "BINDLEN"),
        (c.bind_t != 0.0, "BIND_T"),
        (c.disturb_every > 0, "DISTURB"),
        (c.damage > 0.0, "DAMAGE"),
        (c.twosided || c.displace || c.vertical || c.depth > 1, "TWOSIDED/DISPLACE/VERTICAL/DEPTH"),
        (c.maxl + 1 > MAXB, "MAXLEN > 2047"),
        (c.gridx < 3 || c.gridy < 3, "a grid smaller than 3x3"),
        (c.raw.iter().any(|(k, _)| k == "TRACESEQ"), "TRACESEQ"),
    ];
    match off.iter().find(|(b, _)| *b) {
        Some((_, what)) => Err(format!("not implemented on the GPU: {what}")),
        None => Ok(()),
    }
}

/// Steps from `step` to the next step at which smol writes something (or prints a line).
fn to_next_output(c: &Config, step: u64) -> u64 {
    let mut ks = vec![c.popdy_every, c.snap_every, c.copy_every, c.ckpt_every, 1000];
    if c.live_every > 0 {
        ks.push(c.live_every);
    }
    if c.vesicles && c.v_members_every > 0 {
        ks.push(c.v_members_every);
    }
    ks.iter().map(|&k| k - step % k).min().unwrap()
}

/// PHASED's colouring (world/phased.rs Colouring): cells of each colour in increasing order.
fn colouring(gx: usize, gy: usize) -> Vec<Vec<u32>> {
    const S: usize = 3;
    let axis = |n: usize| -> (Vec<usize>, usize) {
        let full = S * (n / S);
        if full == 0 {
            return ((0..n).collect(), n);
        }
        ((0..n).map(|i| if i < full { i % S } else { S + (i - full) }).collect(), S + (n - full))
    };
    let (cx, nx) = axis(gx);
    let (cy, ny) = axis(gy);
    let mut cells = vec![Vec::new(); nx * ny];
    for y in 0..gy {
        for x in 0..gx {
            cells[cx[x] * ny + cy[y]].push((y * gx + x) as u32);
        }
    }
    cells
}

// ---- device state ----

/// Mirrors DevWorld in phased.cu.
#[repr(C)]
#[derive(Clone, Copy)]
struct DevWorld {
    st: u64,
    turn: u64,
    cell: u64,
    strand: u64,
    ev: u64,
    evmask: u64,
    evsorted: u64,
    evoff: u64,
    ops: u64,
    freel: u64,
    nfree: u64,
    nslots: u64,
    stream: u64,
    nstream: u64,
    arena: u64,
    alen: u64,
    scr: u64,
    ctr: u64,
    kin: u64,
    nkin: u64,
    keys: u64,
    order: u64,
    colcells: u64,
    colstart: u64,
    collen: u64,
    step0: u64,
    extinct: u64,
    score: u64,
    index: u64,
    err: u64,
    stats: u64,
    skey: u64,
    bcache: u64,
    bcount: u64,
    bmask: u32,
    queue: u32,
    gx: u32,
    gy: u32,
    ncells: u32,
    nworlds: u32,
    maxcol: u32,
    ncol: u32,
    maxl: u32,
    fcap: u32,
    scap: u32,
    nthreads: u32,
    acap: u32,
    kcap: u32,
    srow: u32,
    pad0: u32,
    spc: u64,
    spmask: u32,
    pad1: u32,
    mutate: f32,
    coop: u32,
    decay: f64,
    req: u64,
    res: u64,
    nreq: u64,
    ce: u64,
    ce2: u64,
    tank: u64,
    born: u64,
    ed: u64,
    erec: u64,
    nerec: u64,
    erec_end: u64,
    fhdr: u64,
    fval: u64,
    nfv: u64,
    deaths: u64,
    ndeath: u64,
    e_max: f64,
    e_influx: f64,
    e_diffuse: f64,
    e_return: f64,
    e_mol_max: f64,
    e_lysis: f64,
    e_step: f64,
    energy: u32,
    lysis: u32,
    offlog: u32,
    nblk: u32,
    drain: u32,
    ecap: u32,
    fvcap: u32,
    dcap: u32,
    halt: u64,
    halt_test: u32,
    execlog: u32,
    // VESICLES (vesicles.cu; zeros when off)
    vcap: u32,
    nves: u32,
    vgx: u32,
    vgy: u32,
    vncol: u32,
    vdebug: u32,
    vshuffle: u32,
    dbgcap: u32,
    v_decay: f64,
    vmark: u64,
    vcnt: u64,
    vev: u64,
    skeys: u64,
    vrank: u64,
    vperm: u64,
    vcell2: u64,
    vstrand2: u64,
    vskey2: u64,
    vborn2: u64,
    vturn2: u64,
    dbg: u64,
    ndbg: u64,
    phist: u64,
    vbreak: u32,
    vmigrate: u32,
    v_mfrac: f64,
    vmig: u64,
    vdivlog: u32,
    divcap: u32,
    divlog: u64,
    ndiv: u64,
    vdchem: u32,
    vdecouple: u32,
    w_seed: f64,
    wtab: u64,
    vw: u64,
    vlist: u64,
    oldr: u64,
    ptrc: u64,
    lkey: u64,
    lnbr: u64,
    nsym: u32,
    lcopy: u32,
    largs: u32,
    llabel: u32,
}
unsafe impl DeviceRepr for DevWorld {}

/// The 2021 paper's rules as phased.cu's OLD_* bits (docs/gpu_paper.md).
fn old_rules(c: &Config) -> u32 {
    c.compat_partner as u32 | (c.encounter_turn as u32) << 1 | (c.compat_deletion as u32) << 2
}

/// POINTERS / POINTERS_WEND as phased.cu's PC_* bits (docs/two_to_tango.md section 2): bit k,
/// pointer k (I R W F) is fixed; bit 4 + k, its side (1 own strand, 0 partner's); 0x100, WEND;
/// 0x200, FEND.
fn ptr_rules(c: &Config) -> u32 {
    let mut v = 0u32;
    for (k, &d) in c.pointers.iter().enumerate() {
        if d != 2 {
            // 0 partner (side 0), 1 own (side 1), 2 toggleable
            v |= 1 << k | (d as u32) << (4 + k);
        }
    }
    v | (c.pointers_wend as u32) << 8 | (c.pointers_fend as u32) << 9
}

/// The drain's small per-world values, in one device buffer (one download): offsets in u32
/// words of each block of nw values (the binding cache count is one value, at H_BCOUNT * nw).
/// H_NSTREAM ..= H_NDEATH are emptied at every drain.
const H_ERR: usize = 0;
const H_NSTREAM: usize = 1;
const H_ALEN: usize = 2;
const H_NKIN: usize = 3;
const H_NEREC: usize = 4;
const H_NFV: usize = 5;
const H_NDEATH: usize = 6;
const H_EXTINCT: usize = 7;
const H_BCOUNT: usize = 8;
/// after the binding cache count: the batch's early-drain step count (DevWorld::halt; 0: none)
const H_HALT: usize = 1;

/// One world's energy and OFFSPRINGLOG data from one drain, for the host to add up in the CPU's
/// order (`ledger`): per step, the field log (field_kernel) and the end of its energy records;
/// the records; the deaths; the drain's species ids (handles in records and deaths).
struct EData {
    steps: usize,
    ids: Vec<u32>,
    fhdr: Vec<u64>,
    fval: Vec<u64>,
    rec: Vec<u64>,
    rend: Vec<u32>,
    deaths: Vec<u64>,
}

struct Dev {
    bcache: CudaSlice<u32>,
    bcache_size: usize,
    /// err, nstream, alen, nkin, extinct (nw each), then the binding cache count
    hdr: CudaSlice<u32>,
    stream: Arc<CudaStream>,
    st: CudaSlice<u8>,
    cell: CudaSlice<u32>,
    strand: CudaSlice<u8>,
    freel: CudaSlice<u32>,
    nfree: CudaSlice<u32>,
    nslots: CudaSlice<u32>,
    stream_buf: CudaSlice<u64>,
    arena: CudaSlice<u8>,
    ctr: CudaSlice<u64>,
    kin: CudaSlice<u64>,
    /// this drain's ids (all worlds) and each world's first, for resolve_kernel
    ids: CudaSlice<u32>,
    idsoff: CudaSlice<u32>,
    /// per cell: species (0 if empty), slot label, length (resolve_kernel)
    gat: CudaSlice<u32>,
    keys: CudaSlice<u64>,
    order: CudaSlice<u32>,
    stats: Option<CudaSlice<u64>>,
    /// everything else the kernels use, kept alive here
    _keep: Vec<Box<dyn std::any::Any>>,
    dw: DevWorld,
    nw: usize,
    ncells: usize,
    fcap: usize,
    scap: usize,
    acap: usize,
    kcap: usize,
    /// the known-species tables (phased.cu SpC, 24 bytes = 3 u64 each), per world spsize entries,
    /// and the host's record of which slots are used (and how many)
    spc: CudaSlice<u64>,
    spsize: usize,
    spused: Vec<Vec<bool>>,
    spcount: Vec<usize>,
    /// --profile: seconds in the drain's downloads and in its host work
    t_dl: f64,
    t_host: f64,
    /// stage 2: cell energies, tanks, energy records and their step ends, field logs, deaths (see
    /// DevWorld); capacities per world
    ce: CudaSlice<f64>,
    tank: CudaSlice<f64>,
    erec: CudaSlice<u64>,
    erec_end: CudaSlice<u32>,
    fhdr: CudaSlice<u64>,
    fval: CudaSlice<u64>,
    deaths: CudaSlice<u64>,
    energy: bool,
    offlog: bool,
    drain: usize,
    nblk: usize,
    ecap: usize,
    fvcap: usize,
    dcap: usize,
    /// VESICLES: the shuffle seeds (per step of the batch, per world); V_DEBUG: the records, their
    /// counts, the partner-choice counts, and each cell's state and record after the reactions
    ves: bool,
    skeys: CudaSlice<u64>,
    dbg: CudaSlice<u32>,
    ndbg: CudaSlice<u32>,
    dbgcap: usize,
    phist: CudaSlice<u64>,
    st1: CudaSlice<u8>,
    cell1: CudaSlice<u32>,
    /// V_DIVLOG: the vesicle death and division records (4 u32 each, divcap per world) and counts
    divlog: CudaSlice<u32>,
    ndiv: CudaSlice<u32>,
    divcap: usize,
    /// B2b V_DECAY_CHEM: each vesicle's weight at the last death roll (-1: empty), and (V_DEBUG)
    /// every strand after the reactions
    vdchem: bool,
    vw: CudaSlice<f64>,
    strand1: CudaSlice<u8>,
}

fn ptr<T>(s: &CudaSlice<T>, st: &CudaStream) -> u64 {
    let (p, _g) = s.device_ptr(st);
    p
}

/// The per-cell host image of the runs' worlds (st, turn, cells, strands, free lists).
struct Image {
    st: Vec<u8>,
    turn: Vec<u32>,
    cell: Vec<u32>,
    strand: Vec<u8>,
    freel: Vec<u32>,
    nfree: Vec<u32>,
    nslots: Vec<u32>,
    /// CELL_ENERGY: per cell, its energy and its molecule's tank; OFFSPRINGLOG: birth steps
    ce: Vec<f64>,
    tank: Vec<f64>,
    born: Vec<u32>,
}

fn image(runs: &[Run], ncells: usize, fcap: usize) -> Image {
    let nw = runs.len();
    let mut im = Image {
        st: vec![EMPTY; nw * ncells],
        turn: vec![0; nw * ncells],
        cell: vec![0; nw * ncells * CW],
        strand: vec![0; nw * ncells * MAXB],
        freel: vec![0; nw * fcap],
        nfree: vec![0; nw],
        nslots: vec![0; nw],
        ce: vec![0.0; nw * ncells],
        tank: vec![0.0; nw * ncells],
        born: vec![0; nw * ncells],
    };
    for (w, r) in runs.iter().enumerate() {
        let wd = &r.world;
        let gx = wd.gx();
        let base = w * ncells;
        if wd.energy_on() {
            im.ce[base..base + ncells].copy_from_slice(wd.cell_energy());
        }
        let cell_of = |i: usize| -> usize { base + wd.mols()[i].y * gx + wd.mols()[i].x };
        // seed molecules have had step 1's turn (World::new); a restored world's turns are 0
        let turn0 = if r.text.is_none() { r.step as u32 + 1 } else { 0 };
        for (i, m) in wd.mols().iter().enumerate().filter(|(_, m)| m.alive) {
            let g = cell_of(i);
            assert!(m.species < HANDLE, "species id too large");
            let c = &mut im.cell[g * CW..(g + 1) * CW];
            let raw = m.strand.raw();
            c[0] = i as u32;
            c[1] = m.species;
            c[2] = m.strand.len() as u32 | (raw.len() as u32) << 16;
            im.strand[g * MAXB..g * MAXB + raw.len()].copy_from_slice(raw);
            im.turn[g] = turn0;
            im.tank[g] = m.energy;
            im.born[g] = u32::try_from(m.born).expect("birth step past u32");
            c[14] = m.made;
            c[15] = m.copied;
            if let Some(wv) = m.wover {
                // B2b knockout filler: its weight override in `orig` (free molecules only; orig is
                // CELL_ENERGY's, which VESICLES rejects)
                assert!(matches!(m.bond, Bond::Free) && !wd.energy_on() && wv > 0.0, "weight override on a bound molecule or with CELL_ENERGY");
                c[13] = wv.to_bits();
            }
            match &m.bond {
                Bond::Free => im.st[g] = FREE,
                Bond::Passive { partner } => {
                    im.st[g] = PASSIVE;
                    c[4] = cell_of(*partner) as u32;
                }
                Bond::Active { partner, ptr, sp_act, sp_pas, p0, copied, orig, xm, .. } => {
                    assert!(orig[0] <= 0xffff && orig[1] <= 0xffff, "orig too large");
                    c[13] = orig[0] | orig[1] << 16;
                    im.st[g] = ACTIVE;
                    let side = (0..4).fold(0u32, |a, k| a | (ptr.side[k] as u32) << k);
                    c[3] = 1 | side << 8 | (*xm as u32) << 16;
                    c[4] = cell_of(*partner) as u32;
                    for k in 0..4 {
                        assert!(ptr.pos[k][0] <= 0xffff && ptr.pos[k][1] <= 0xffff, "pointer position too large");
                        c[5 + k] = ptr.pos[k][0] | ptr.pos[k][1] << 16;
                    }
                    assert!(*sp_act < HANDLE && *sp_pas < HANDLE);
                    c[9] = *sp_act;
                    c[10] = *sp_pas;
                    c[11] = p0.to_bits();
                    c[12] = *copied;
                }
            }
            if !matches!(m.bond, Bond::Active { .. }) {
                c[3] = 1; // dirty (as Strand::from_raw; irrelevant until the next bind clears it)
            }
        }
        let fl = wd.free_slots();
        for (k, &f) in fl.iter().enumerate() {
            im.freel[w * fcap + k] = f as u32;
        }
        im.nfree[w] = fl.len() as u32;
        im.nslots[w] = wd.mols().len() as u32;
    }
    im
}

/// The per-cell state the outputs read (after a drain): each cell's state and (gat) species,
/// slot label and length.
struct View {
    st: Vec<u8>,
    gat: Vec<u32>,
}

impl Dev {
    #[allow(clippy::too_many_arguments)]
    #[allow(clippy::too_many_arguments)]
    fn new(ctx: &Arc<CudaContext>, runs: &[Run], cols: &[Vec<u32>], drain: usize, stats: bool, coop: u32, bcache_size: usize, queue: bool, spsize: usize, halt_test: u32) -> Dev {
        assert!(spsize == 0 || spsize.is_power_of_two());
        assert!(bcache_size == 0 || bcache_size.is_power_of_two());
        let stream = ctx.new_stream().unwrap();
        let s = &stream;
        let c0 = &runs[0].cfg;
        let (gx, gy) = (c0.gridx, c0.gridy);
        let ncells = gx * gy;
        let nw = runs.len();
        let ncol = cols.len();
        let maxcol = cols.iter().map(|c| c.len()).max().unwrap();
        // VESICLES: the events are laid out per vesicle ("phase" v) and action (anchor k < V_CAP),
        // so merge_kernel takes them in vesicle, then action order; `cols` colour the vesicles
        // for the divisions
        let ves = c0.vesicles;
        let nves = c0.vgridx * c0.vgridy;
        let (encol, emaxcol) = if ves { (nves, c0.v_cap) } else { (ncol, maxcol) };
        let fcap = runs.iter().map(|r| r.world.mols().len()).max().unwrap().max(ncells);
        // room for 0.1 lookups per cell per step between drains (seen: about 0.003), with 32
        // bytes of sequence each on average, and as many kin pairs; and for at least two steps
        // at the most a step can log (3 lookups per cell): merge_kernel drains early before a
        // log could overflow (an overflow would stop the run with an error)
        let scap = (ncells * drain / 10).max(65536).max(2 * if ves { 4 } else { 3 } * ncells);
        let acap = (scap * 32).min(u32::MAX as usize);
        let kcap = scap;
        let nthreads = nw * emaxcol;
        // threads with scratch rows: the act kernel's (VESICLES: one per vesicle)
        let sthreads = nthreads.max(if ves { nw * nves } else { 0 });
        let im = image(runs, ncells, fcap);
        let up = |v: &[u8]| s.clone_htod(v).unwrap();
        let st = up(&im.st);
        let turn = s.clone_htod(&im.turn).unwrap();
        let cell = s.clone_htod(&im.cell).unwrap();
        let strand = up(&im.strand);
        let freel = s.clone_htod(&im.freel).unwrap();
        let nfree = s.clone_htod(&im.nfree).unwrap();
        let nslots = s.clone_htod(&im.nslots).unwrap();
        let stream_buf = s.alloc_zeros::<u64>(nw * scap * RW).unwrap();
        let arena = s.alloc_zeros::<u8>(nw * acap).unwrap();
        let ctr = s.alloc_zeros::<u64>(nw * NCTR).unwrap();
        let kin = s.alloc_zeros::<u64>(nw * kcap).unwrap();
        let hdr = s.alloc_zeros::<u32>(H_BCOUNT * nw + 1 + H_HALT).unwrap();
        let h = |k: usize| ptr(&hdr, s) + (4 * k * nw) as u64;
        let ids = s.alloc_zeros::<u32>(nw * scap).unwrap();
        let idsoff = s.alloc_zeros::<u32>(nw).unwrap();
        let gat = s.alloc_zeros::<u32>(3 * nw * ncells).unwrap();
        let ev = s.alloc_zeros::<u64>(encol * nthreads * EW).unwrap();
        let evmask = s.alloc_zeros::<u32>(encol * nw * emaxcol.div_ceil(32)).unwrap();
        let evsorted = s.alloc_zeros::<u32>(nw * ncells).unwrap();
        let evoff = s.alloc_zeros::<u64>(nw * ncells).unwrap();
        let ops = s.alloc_zeros::<u32>(3 * nw * ncells).unwrap();
        assert!((ves || ncol <= 64) && nw * ncells < 1 << 30, "grid too large for the merge kernel");
        // alignment rows (DP: 8 bytes) per thread, for every thread launched (lanes past the last
        // anchor help with the warp's alignments too): `align` runs only when la * lb <= coop
        // (so lb <= coop), coop_align on at most ceil(MAXB / 32) columns per lane
        let srow = (coop as usize).max(MAXB.div_ceil(32)).min(MAXB) + 1;
        let scr = s.alloc_zeros::<u32>(2 * srow * sthreads.next_multiple_of(ACT_BLOCK as usize)).unwrap();
        let keys = s.alloc_zeros::<u64>(drain * nw).unwrap();
        let order = s.alloc_zeros::<u32>(drain * nw * ncol).unwrap();
        let flat: Vec<u32> = cols.iter().flatten().copied().collect();
        let mut start = Vec::new();
        let mut acc = 0u32;
        for c in cols {
            start.push(acc);
            acc += c.len() as u32;
        }
        let len: Vec<u32> = cols.iter().map(|c| c.len() as u32).collect();
        let colcells = s.clone_htod(&flat).unwrap();
        let colstart = s.clone_htod(&start).unwrap();
        let collen = s.clone_htod(&len).unwrap();
        let step0: Vec<u64> = runs.iter().map(|r| r.step).collect();
        let step0 = s.clone_htod(&step0).unwrap();
        // the language's table (docs/language_search.md): 35 x 34 scores, alphabet, neighbours
        let tab = smol::symbols::Table::for_lang(&c0.lang);
        let score: Vec<f32> = tab.score.iter().flatten().copied().collect();
        // the kernels use one gap score (Shared::gap)
        let gaps = &tab.score[smol::symbols::MAXSYM][..tab.n];
        assert!(gaps.iter().all(|&g| g.to_bits() == gaps[0].to_bits()), "the gap scores differ by symbol");
        let lkey = s.clone_htod(&tab.key[..]).unwrap();
        let nbr: Vec<u8> = tab.nbr.iter().flatten().copied().collect();
        let lnbr = s.clone_htod(&nbr).unwrap();
        let score = s.clone_htod(&score).unwrap();
        let index: Vec<u8> = tab.index.iter().map(|&i| i as u8).collect();
        let index = up(&index);
        let stats = if stats { Some(s.alloc_zeros::<u64>(nw * NSTATS).unwrap()) } else { None };
        // per cell: the strand's key (for the binding cache; correct for every free molecule)
        let mut sk = vec![0u64; 2 * nw * ncells];
        for (w, r) in runs.iter().enumerate() {
            for m in r.world.mols().iter().filter(|m| m.alive) {
                let g = w * ncells + m.y * gx + m.x;
                let k = gpu_key(m.strand.seq());
                sk[2 * g] = k as u64;
                sk[2 * g + 1] = (k >> 64) as u64;
            }
        }
        let skey = s.clone_htod(&sk).unwrap();
        let spc = s.alloc_zeros::<u64>(3 * nw * spsize.max(1)).unwrap();
        // binding cache: 12 u32 words (48 bytes, struct BC) per entry
        let bcache = s.alloc_zeros::<u32>(12 * bcache_size.max(1)).unwrap();
        // queued large alignments (queue mode): at most one per thread per phase; Req is 32 bytes,
        // Al 20; four queues (see qclass in phased.cu)
        let req = s.alloc_zeros::<u64>(NQ * 4 * nthreads).unwrap();
        let res = s.alloc_zeros::<u32>(NQ * 5 * nthreads).unwrap();
        let nreq = s.alloc_zeros::<u32>(NQ * encol).unwrap();
        // stage 2 (one-element buffers when off). Room per world between drains: energy records
        // for 0.25 words per cell per step (big_b1: about 0.13), field values for 1/16, deaths
        // for 1/100 (big_b1: about 1/1000); and each for two steps at the most a step can log
        // (9, 3 and 2 per cell; see scap)
        let (energy, offlog) = (c0.cell_energy, c0.offspring_log);
        let nblk = ncells.div_ceil(FB);
        let on = |b: bool, n: usize| if b { n } else { 1 };
        let ecap = on(energy, (ncells * drain / 4).max(1 << 20).max(2 * 9 * ncells));
        let fvcap = on(energy, (ncells * drain / 16).max(1 << 16).max(2 * 3 * ncells));
        let dcap = on(offlog, (ncells * drain / 100).max(1 << 16).max(2 * if ves { 3 } else { 2 } * ncells));
        assert!(ecap < u32::MAX as usize && fvcap < u32::MAX as usize, "--drain too large for the energy logs");
        let ce = s.clone_htod(if energy { &im.ce[..] } else { &[0.0][..] }).unwrap();
        let ce2 = s.alloc_zeros::<f64>(on(energy, nw * ncells)).unwrap();
        let tank = s.clone_htod(if energy { &im.tank[..] } else { &[0.0][..] }).unwrap();
        let born = s.clone_htod(if offlog { &im.born[..] } else { &[0][..] }).unwrap();
        let ed = s.alloc_zeros::<u64>(on(energy, encol * nthreads * EDW)).unwrap();
        let erec = s.alloc_zeros::<u64>(on(energy, nw * ecap)).unwrap();
        let erec_end = s.alloc_zeros::<u32>(on(energy, nw * drain)).unwrap();
        let fhdr = s.alloc_zeros::<u64>(on(energy, nw * drain * nblk)).unwrap();
        let fval = s.alloc_zeros::<u64>(on(energy, nw * fvcap)).unwrap();
        let deaths = s.alloc_zeros::<u64>(on(offlog, nw * dcap * 2)).unwrap();
        // VESICLES (on(.., n): one element when not needed): per vesicle its mark, record counts
        // and records (VEv, 5 u64, 3 * V_CAP each); the shuffle's scratch (V_SHUFFLE, V_MIGRATE;
        // and V_MIGRATE's units, vesicles.cu vmigrate); V_DEBUG's
        // records (16 u32; at most about 5 per cell in a step, and drain is 1), partner-choice
        // counts and the cells after the reactions
        let (shuf, dbgon) = (ves && (c0.v_shuffle > 0 || c0.v_migrate > 0), ves && c0.v_debug);
        let mig = ves && c0.v_migrate > 0;
        let vmig = s.alloc_zeros::<u32>(on(mig, nw * (8 * ncells + 4 * nves))).unwrap();
        // V_DIVLOG: room for 64 deaths or divisions per vesicle per drain (an early drain when
        // a step might not fit)
        let divon = ves && c0.v_divlog;
        let divcap = 64 * nves + 1024;
        let divlog = s.alloc_zeros::<u32>(on(divon, nw * divcap * 4)).unwrap();
        let ndiv = s.alloc_zeros::<u32>(nw).unwrap();
        let vmark = s.alloc_zeros::<u32>(on(ves, nw * nves)).unwrap();
        let vcnt = s.alloc_zeros::<u32>(on(ves, 2 * nw * nves)).unwrap();
        let vev = s.alloc_zeros::<u64>(on(ves, nw * nves * 3 * c0.v_cap * 5)).unwrap();
        let skeys = s.alloc_zeros::<u64>(on(ves, drain * nw)).unwrap();
        let sc32 = || s.alloc_zeros::<u32>(on(shuf, nw * ncells)).unwrap();
        let (vrank, vperm, vborn2, vturn2) = (sc32(), sc32(), sc32(), sc32());
        let vcell2 = s.alloc_zeros::<u32>(on(shuf, nw * ncells * CW)).unwrap();
        let vstrand2 = s.alloc_zeros::<u8>(on(shuf, nw * ncells * MAXB)).unwrap();
        let vskey2 = s.alloc_zeros::<u64>(on(shuf, 2 * nw * ncells)).unwrap();
        let dbgcap = 6 * ncells + 1024;
        let dbg = s.alloc_zeros::<u32>(on(dbgon, nw * dbgcap * 16)).unwrap();
        let ndbg = s.alloc_zeros::<u32>(nw).unwrap();
        let phist = s.alloc_zeros::<u64>(on(dbgon, nw * 64 * 64)).unwrap();
        let st1 = s.alloc_zeros::<u8>(on(dbgon, nw * ncells)).unwrap();
        // B2b V_DECAY_CHEM: the symbol weights, the seed's weight, per-vesicle weights and lists
        let vdchem = ves && c0.v_decay_chem > 0.0;
        let wt = if vdchem { smol::symbols::decay_weights(c0.v_decay_chem, c0.v_decay_chem_seed) } else { [1.0f64; 256] };
        let w_seed = if vdchem { World::seq_weight(&wt, &c0.agent_seqs[0]) } else { 1.0 };
        let wtab = s.clone_htod(&wt[..]).unwrap();
        // the old rules, per world (null when no world of the batch uses them)
        let oldv: Vec<u32> = runs.iter().map(|r| old_rules(&r.cfg)).collect();
        let oldr = if oldv.iter().any(|&o| o != 0) { Some(s.clone_htod(&oldv[..]).unwrap()) } else { None };
        // POINTERS, per world (null when every world has the default)
        let pcv: Vec<u32> = runs.iter().map(|r| ptr_rules(&r.cfg)).collect();
        let ptrc = if pcv.iter().any(|&o| o != 0) { Some(s.clone_htod(&pcv[..]).unwrap()) } else { None };
        let vw = s.alloc_zeros::<f64>(on(vdchem, nw * nves)).unwrap();
        let vlist = s.alloc_zeros::<u32>(on(vdchem, 2 * nw * nves)).unwrap();
        let strand1 = s.alloc_zeros::<u8>(on(vdchem && dbgon, nw * ncells * MAXB)).unwrap();
        let cell1 = s.alloc_zeros::<u32>(on(dbgon, nw * ncells * CW)).unwrap();
        if energy {
            // the scans in merge_kernel pack per-world counts in 21 and 22 bits
            assert!(3 * ncells < 1 << 21 && 9 * ncells < 1 << 22, "grid too large for the merge kernel's energy records");
        }
        let dw = DevWorld {
            st: ptr(&st, s),
            turn: ptr(&turn, s),
            cell: ptr(&cell, s),
            strand: ptr(&strand, s),
            ev: ptr(&ev, s),
            evmask: ptr(&evmask, s),
            evsorted: ptr(&evsorted, s),
            evoff: ptr(&evoff, s),
            ops: ptr(&ops, s),
            freel: ptr(&freel, s),
            nfree: ptr(&nfree, s),
            nslots: ptr(&nslots, s),
            stream: ptr(&stream_buf, s),
            nstream: h(H_NSTREAM),
            arena: ptr(&arena, s),
            alen: h(H_ALEN),
            scr: ptr(&scr, s),
            ctr: ptr(&ctr, s),
            kin: ptr(&kin, s),
            nkin: h(H_NKIN),
            keys: ptr(&keys, s),
            order: ptr(&order, s),
            colcells: ptr(&colcells, s),
            colstart: ptr(&colstart, s),
            collen: ptr(&collen, s),
            step0: ptr(&step0, s),
            extinct: h(H_EXTINCT),
            score: ptr(&score, s),
            index: ptr(&index, s),
            err: h(H_ERR),
            stats: stats.as_ref().map_or(0, |v| ptr(v, s)),
            skey: ptr(&skey, s),
            bcache: ptr(&bcache, s),
            bcount: h(H_BCOUNT),
            bmask: if bcache_size > 0 { bcache_size as u32 - 1 } else { 0 },
            queue: queue as u32,
            gx: gx as u32,
            gy: gy as u32,
            ncells: ncells as u32,
            nworlds: nw as u32,
            maxcol: emaxcol as u32,
            ncol: encol as u32,
            maxl: c0.maxl as u32,
            fcap: fcap as u32,
            scap: scap as u32,
            nthreads: nthreads as u32,
            acap: acap as u32,
            kcap: kcap as u32,
            srow: srow as u32,
            pad0: 0,
            spc: ptr(&spc, s),
            spmask: if spsize > 0 { spsize as u32 - 1 } else { 0 },
            pad1: 0,
            mutate: c0.mutate,
            coop,
            decay: c0.decay,
            req: ptr(&req, s),
            res: ptr(&res, s),
            nreq: ptr(&nreq, s),
            ce: ptr(&ce, s),
            ce2: ptr(&ce2, s),
            tank: ptr(&tank, s),
            born: ptr(&born, s),
            ed: ptr(&ed, s),
            erec: ptr(&erec, s),
            nerec: h(H_NEREC),
            erec_end: ptr(&erec_end, s),
            fhdr: ptr(&fhdr, s),
            fval: ptr(&fval, s),
            nfv: h(H_NFV),
            deaths: ptr(&deaths, s),
            ndeath: h(H_NDEATH),
            e_max: c0.e_max,
            e_influx: c0.e_influx,
            e_diffuse: c0.e_diffuse,
            e_return: c0.e_return,
            e_mol_max: c0.e_mol_max,
            e_lysis: c0.e_lysis,
            e_step: c0.e_step,
            energy: energy as u32,
            lysis: c0.lysis_mode as u32,
            offlog: offlog as u32,
            nblk: nblk as u32,
            drain: drain as u32,
            ecap: ecap as u32,
            fvcap: fvcap as u32,
            dcap: dcap as u32,
            halt: ptr(&hdr, s) + (4 * (H_BCOUNT * nw + 1)) as u64,
            halt_test,
            execlog: c0.exec_log as u32,
            vcap: if ves { c0.v_cap as u32 } else { 0 },
            nves: if ves { nves as u32 } else { 0 },
            vgx: c0.vgridx as u32,
            vgy: c0.vgridy as u32,
            vncol: ncol as u32,
            vdebug: dbgon as u32,
            vshuffle: if ves { c0.v_shuffle as u32 } else { 0 },
            dbgcap: dbgcap as u32,
            v_decay: c0.v_decay,
            vmark: ptr(&vmark, s),
            vcnt: ptr(&vcnt, s),
            vev: ptr(&vev, s),
            skeys: ptr(&skeys, s),
            vrank: ptr(&vrank, s),
            vperm: ptr(&vperm, s),
            vcell2: ptr(&vcell2, s),
            vstrand2: ptr(&vstrand2, s),
            vskey2: ptr(&vskey2, s),
            vborn2: ptr(&vborn2, s),
            vturn2: ptr(&vturn2, s),
            dbg: ptr(&dbg, s),
            ndbg: ptr(&ndbg, s),
            phist: ptr(&phist, s),
            vbreak: if ves { c0.v_break as u32 } else { 0 },
            vmigrate: if ves { c0.v_migrate as u32 } else { 0 },
            v_mfrac: c0.v_migrate_frac,
            vmig: ptr(&vmig, s),
            vdivlog: divon as u32,
            divcap: divcap as u32,
            divlog: ptr(&divlog, s),
            ndiv: ptr(&ndiv, s),
            vdchem: vdchem as u32,
            vdecouple: (vdchem && c0.v_decay_chem_decouple) as u32,
            w_seed,
            wtab: ptr(&wtab, s),
            vw: ptr(&vw, s),
            vlist: ptr(&vlist, s),
            oldr: oldr.as_ref().map_or(0, |v| ptr(v, s)),
            ptrc: ptrc.as_ref().map_or(0, |v| ptr(v, s)),
            lkey: ptr(&lkey, s),
            lnbr: ptr(&lnbr, s),
            nsym: tab.n as u32,
            lcopy: c0.lang.copy as u32,
            largs: c0.lang.args as u32,
            llabel: c0.lang.label as u32,
        };
        let keep: Vec<Box<dyn std::any::Any>> = vec![
            Box::new(turn), Box::new(ev), Box::new(evmask), Box::new(evsorted), Box::new(evoff), Box::new(ops), Box::new(scr),
            Box::new(colcells), Box::new(colstart), Box::new(collen), Box::new(step0), Box::new(score), Box::new(index), Box::new(skey), Box::new(req), Box::new(res), Box::new(nreq),
            Box::new(born), Box::new(ed), Box::new(ce2),
            Box::new(vmark), Box::new(vcnt), Box::new(vev), Box::new(vrank), Box::new(vperm), Box::new(vborn2), Box::new(vturn2),
            Box::new(vcell2), Box::new(vstrand2), Box::new(vskey2), Box::new(vmig), Box::new(wtab), Box::new(vlist), Box::new(lkey), Box::new(lnbr),
            Box::new(oldr),
            Box::new(ptrc),
        ];
        Dev {
            bcache, bcache_size, hdr, stream, st, cell, strand, freel, nfree, nslots, stream_buf, arena, ctr, kin, ids, idsoff, gat,
            keys, order, stats, _keep: keep, dw, nw, ncells, fcap, scap, acap, kcap, t_dl: 0.0, t_host: 0.0,
            spc, spsize, spused: vec![vec![false; spsize]; nw], spcount: vec![0; nw],
            ce, tank, erec, erec_end, fhdr, fval, deaths, energy, offlog, drain, nblk, ecap, fvcap, dcap,
            ves, skeys, dbg, ndbg, dbgcap, phist, st1, cell1, divlog, ndiv, divcap, vdchem, vw, strand1,
        }
    }

    /// Read the species stream back and resolve it in order (World::commit's species_of_keyed
    /// calls): new species and products go to each run's Output; kin binds of different handles
    /// are counted; with `counters`, the counters are added to each run's (they accumulate on the
    /// device until read). Then every handle on the device becomes its id (resolve_kernel). Runs
    /// that have stopped have nothing in the stream. `steps`: the batch's steps. Returns each
    /// world's extinction step (0: none) and (CELL_ENERGY, OFFSPRINGLOG) its energy and death
    /// logs, for `ledger` (`steps` still to be cut at an extinction); and the steps the batch ran
    /// (fewer than `steps` after an early drain: the kernels of the later steps did nothing).
    fn drain(&mut self, runs: &mut [Run], resolve_f: &cudarc::driver::CudaFunction, put_f: &cudarc::driver::CudaFunction, counters: bool, steps: usize) -> (Vec<u32>, Vec<Option<EData>>, usize) {
        let s = self.stream.clone();
        let s = &s;
        let nw = self.nw;
        let hdr = s.clone_dtoh(&self.hdr).unwrap();
        let halt = hdr[H_BCOUNT * nw + 1] as usize;
        let steps = if halt == 0 { steps } else { steps.min(halt) };
        let part = |k: usize| &hdr[k * nw..(k + 1) * nw];
        let (err, ns, al, nk) = (part(H_ERR), part(H_NSTREAM), part(H_ALEN), part(H_NKIN));
        let (ne, nf, nd) = (part(H_NEREC), part(H_NFV), part(H_NDEATH));
        for (w, &e) in err.iter().enumerate() {
            if e != 0 {
                die(&format!(
                    "{}: device error flags {e:#x} (1: species stream full, 4: sequence arena full, 8: kin log full, 32: energy records full, 64: field log full, 128: death log full: lower --drain; 256: V_DEBUG records full; 512: V_DIVLOG records full; 2: replay mismatch; 16: pointer position past 65535)",
                    runs[w].dir.display()
                ));
            }
        }
        let ctr = if counters { s.clone_dtoh(&self.ctr).unwrap() } else { Vec::new() };
        // V_DIVLOG: this drain's vesicle deaths and divisions, to each run's divlog.tsv.gz
        if self.dw.vdivlog != 0 {
            let nd = s.clone_dtoh(&self.ndiv).unwrap();
            for (w, r) in runs.iter().enumerate() {
                let k = nd[w] as usize;
                if k > 0 {
                    let recs = s.clone_dtoh(&self.divlog.slice(w * self.divcap * 4..(w * self.divcap + k) * 4)).unwrap();
                    ves::divlog(&r.dir, &recs).unwrap_or_else(|e| die(&format!("{}: {e}", r.dir.display())));
                }
            }
            s.memset_zeros(&mut self.ndiv).unwrap();
        }
        // this drain's records, sequences and kin pairs, per world
        let t0 = Instant::now();
        let data: Vec<(Vec<u64>, Vec<u8>, Vec<u64>)> = (0..nw)
            .map(|w| {
                let n = ns[w] as usize;
                let recs = if n > 0 { s.clone_dtoh(&self.stream_buf.slice(w * self.scap * RW..(w * self.scap + n) * RW)).unwrap() } else { Vec::new() };
                let arena = if al[w] > 0 { s.clone_dtoh(&self.arena.slice(w * self.acap..w * self.acap + al[w] as usize)).unwrap() } else { Vec::new() };
                let kin = if nk[w] > 0 { s.clone_dtoh(&self.kin.slice(w * self.kcap..w * self.kcap + nk[w] as usize)).unwrap() } else { Vec::new() };
                (recs, arena, kin)
            })
            .collect();
        // the energy and death logs (whole, for every world: the host cuts them at extinctions)
        let dl64 = |b: &CudaSlice<u64>, lo: usize, n: usize| if n > 0 { s.clone_dtoh(&b.slice(lo..lo + n)).unwrap() } else { Vec::new() };
        let mut edata: Vec<Option<EData>> = (0..nw)
            .map(|w| {
                if !self.energy && !self.offlog {
                    return None;
                }
                let (dr, nb) = (self.drain, self.nblk);
                let e = self.energy;
                Some(EData {
                    steps,
                    ids: Vec::new(),
                    fhdr: if e { dl64(&self.fhdr, w * dr * nb, steps * nb) } else { Vec::new() },
                    fval: if e { dl64(&self.fval, w * self.fvcap, nf[w] as usize) } else { Vec::new() },
                    rec: if e { dl64(&self.erec, w * self.ecap, ne[w] as usize) } else { Vec::new() },
                    rend: if e { s.clone_dtoh(&self.erec_end.slice(w * dr..w * dr + steps)).unwrap() } else { Vec::new() },
                    deaths: if self.offlog { dl64(&self.deaths, w * self.dcap * 2, nd[w] as usize * 2) } else { Vec::new() },
                })
            })
            .collect();
        let t1 = Instant::now();
        self.t_dl += (t1 - t0).as_secs_f64();
        // each world's lookups in order -> its ids (a handle is the index of an earlier lookup
        // of this drain in the same world)
        let per: Vec<(Vec<u32>, Vec<(usize, u128, u32)>)> = par_runs(runs, |w, r| {
            let (recs, arena, kin) = &data[w];
            let mut ids: Vec<u32> = Vec::with_capacity(recs.len() / RW);
            let mut born: Vec<(usize, u128, u32)> = Vec::new();
            let id_of = |h: u32, ids: &[u32]| -> u32 {
                if h & HANDLE == 0 {
                    return h;
                }
                let i = (h & !HANDLE) as usize;
                assert!(i < ids.len(), "world {w}: species handle {h:#x} not yet resolved");
                ids[i]
            };
            for e in recs.chunks(RW) {
                let key = ((e[1] as u128) << 64) | e[0] as u128;
                let (pa, pp) = (id_of(e[2] as u32, &ids), id_of((e[2] >> 32) as u32, &ids));
                let now = (e[3] as u32) as u64;
                let len = ((e[3] >> 32) & 0xffff) as usize;
                let kind = (e[3] >> 48) as u8;
                let off = e[4] as usize;
                let id = if kind & SK_ID != 0 {
                    // the device's known-species table: always the host map's id
                    debug_assert_eq!(r.map.get(&key), Some(&(off as u32)));
                    off as u32
                } else {
                    match r.map.get(&key) {
                        Some(&id) => id,
                        None => {
                            let id = r.next_species;
                            r.next_species += 1;
                            r.map.insert(key, id);
                            r.out.new_species(id, now, pa as i64, pp as i64, &arena[off..off + len]);
                            born.push((w, key, id));
                            id
                        }
                    }
                };
                let kind = kind & !SK_ID;
                if kind == SK_PLACED || kind == SK_LOST {
                    r.out.product(pa, pp, id, kind == SK_PLACED);
                    if r.cfg.exec_log {
                        // EXECLOG: the product's code, in the record's spare byte
                        let xc = (e[3] >> 56) as u8;
                        assert!(xc & 0x80 != 0, "world {w}: a product without its EXECLOG code");
                        r.out.exec_product(pa, pp, id, kind == SK_PLACED, xc);
                    }
                }
                ids.push(id);
            }
            for &p in kin {
                if id_of(p as u32, &ids) == id_of((p >> 32) as u32, &ids) {
                    r.stats.kin_binds += 1;
                }
            }
            if counters {
                let c = &ctr[w * NCTR..(w + 1) * NCTR];
                r.stats.encounters += c[0];
                r.stats.binds += c[1];
                r.stats.kin_binds += c[2];
                r.stats.ended += c[3];
                r.stats.products += c[4];
                r.stats.pair_decays += c[5];
                r.stats.instr += c[6];
                let e = &mut r.e_stats;
                e.copies_paid += c[7];
                e.stalls += c[8];
                e.lysis_events += c[9];
                e.lysis_released += c[10];
                e.lysed_syms += c[11];
                let v = &mut r.vstats;
                v.divisions += c[12];
                v.deaths += c[13];
                v.overwrites += c[14];
                v.lost += c[15];
                v.shuffles += c[16];
                v.breaks += c[17];
                v.migrations += c[18];
                v.swaps += c[19];
                v.skips += c[20];
            }
            (ids, born)
        });
        self.t_host += t1.elapsed().as_secs_f64();
        let mut flat: Vec<u32> = Vec::new();
        let mut offs: Vec<u32> = Vec::with_capacity(nw);
        let mut born = Vec::new();
        for (w, (ids, b)) in per.into_iter().enumerate() {
            offs.push(flat.len() as u32);
            flat.extend_from_slice(&ids);
            if let Some(e) = &mut edata[w] {
                e.ids = ids;
            }
            born.extend(b);
        }
        assert!(flat.iter().all(|&id| id < HANDLE), "species id too large");
        if !flat.is_empty() {
            s.memcpy_htod(&flat, &mut self.ids.slice_mut(0..flat.len())).unwrap();
        }
        s.memcpy_htod(&offs, &mut self.idsoff).unwrap();
        // nstream, alen, nkin, nerec, nfv and ndeath are contiguous
        s.memset_zeros(&mut self.hdr.slice_mut(H_NSTREAM * nw..(H_NDEATH + 1) * nw)).unwrap();
        s.memset_zeros(&mut self.hdr.slice_mut(H_BCOUNT * nw + 1..H_BCOUNT * nw + 1 + H_HALT)).unwrap();
        if counters {
            s.memset_zeros(&mut self.ctr).unwrap();
        }
        let n = (self.nw * self.ncells) as u32;
        let cfg = LaunchConfig { grid_dim: (n.div_ceil(256).min(4096), 1, 1), block_dim: (256, 1, 1), shared_mem_bytes: 0 };
        let mut b = s.launch_builder(resolve_f);
        b.arg(&self.dw).arg(&self.ids).arg(&self.idsoff).arg(&mut self.gat);
        unsafe { b.launch(cfg) }.unwrap();
        // empty the binding cache when it is half full (as World empties its cache at 2M entries)
        let nb = hdr[H_BCOUNT * nw] as usize;
        if self.bcache_size > 0 && 2 * nb > self.bcache_size {
            s.memset_zeros(&mut self.bcache).unwrap();
            s.memset_zeros(&mut self.hdr.slice_mut(H_BCOUNT * nw..H_BCOUNT * nw + 1)).unwrap();
        }
        // the new species, for the device's known-species tables
        self.spc_add(&born, true, put_f);
        (part(H_EXTINCT).to_vec(), edata, steps)
    }

    /// Empty world w's known-species table (SPECIESFORGET).
    fn spc_clear(&mut self, w: usize) {
        if self.spsize == 0 {
            return;
        }
        let n = 3 * self.spsize;
        self.stream.memset_zeros(&mut self.spc.slice_mut(w * n..(w + 1) * n)).unwrap();
        self.spused[w].fill(false);
        self.spcount[w] = 0;
    }

    /// Add (world, key, id) entries of the host's species map to the known-species tables. A
    /// table half full is emptied first (`refresh`; otherwise the entry is skipped); an entry
    /// that finds no free slot in SPC_PROBES is skipped (a miss only costs speed).
    fn spc_add(&mut self, entries: &[(usize, u128, u32)], refresh: bool, put_f: &cudarc::driver::CudaFunction) {
        if self.spsize == 0 || entries.is_empty() {
            return;
        }
        let mut up: Vec<u64> = Vec::new();
        for &(w, key, id) in entries {
            if 2 * self.spcount[w] >= self.spsize {
                if !refresh {
                    continue;
                }
                self.spc_clear(w);
                // entries already queued for this world went with it
                let mut kept = Vec::with_capacity(up.len());
                for e in up.chunks(4) {
                    if (e[0] >> 32) as usize != w {
                        kept.extend_from_slice(e);
                    }
                }
                up = kept;
            }
            let h = key as u64 as u32;
            for q in 0..8u32 {
                let slot = (h.wrapping_add(q) as usize) & (self.spsize - 1);
                if !self.spused[w][slot] {
                    self.spused[w][slot] = true;
                    self.spcount[w] += 1;
                    up.extend_from_slice(&[slot as u64 | (w as u64) << 32, key as u64, (key >> 64) as u64, id as u64]);
                    break;
                }
            }
        }
        let n = up.len() / 4;
        if n == 0 {
            return;
        }
        let s = self.stream.clone();
        let buf = s.clone_htod(&up).unwrap();
        let cfg = LaunchConfig { grid_dim: ((n as u32).div_ceil(256).min(1024), 1, 1), block_dim: (256, 1, 1), shared_mem_bytes: 0 };
        let n32 = n as u32;
        let mut b = s.launch_builder(put_f);
        b.arg(&self.dw).arg(&buf).arg(&n32);
        unsafe { b.launch(cfg) }.unwrap();
        s.synchronize().unwrap(); // `buf` is freed on return
    }

    /// The cells' state for the outputs (after a drain).
    fn view(&self) -> View {
        View { st: self.stream.clone_dtoh(&self.st).unwrap(), gat: self.stream.clone_dtoh(&self.gat).unwrap() }
    }

    /// The strand of global cell `g`, `len` bytes.
    fn seq(&self, g: usize, len: usize) -> Vec<u8> {
        if len == 0 {
            return Vec::new();
        }
        self.stream.clone_dtoh(&self.strand.slice(g * MAXB..g * MAXB + len)).unwrap()
    }

    /// Checkpoint texts of every world (after a drain), in smol's format.
    fn texts(&self, runs: &[Run]) -> Vec<String> {
        let s = &self.stream;
        let st = s.clone_dtoh(&self.st).unwrap();
        let cell = s.clone_dtoh(&self.cell).unwrap();
        let strand = s.clone_dtoh(&self.strand).unwrap();
        let freel = s.clone_dtoh(&self.freel).unwrap();
        let nfree = s.clone_dtoh(&self.nfree).unwrap();
        let nslots = s.clone_dtoh(&self.nslots).unwrap();
        let (ce, tank) = if self.energy { self.energies() } else { (Vec::new(), Vec::new()) };
        let n = self.ncells;
        let mut out = Vec::new();
        for (w, r) in runs.iter().enumerate() {
            let gx = r.cfg.gridx;
            // every handle has been resolved by the drain
            let sp = |h: u32| {
                assert!(h & HANDLE == 0, "unresolved species handle");
                h
            };
            let mut by_slot: Vec<Option<usize>> = vec![None; nslots[w] as usize];
            for c in 0..n {
                let g = w * n + c;
                if st[g] != EMPTY {
                    let slot = cell[g * CW] as usize;
                    assert!(by_slot[slot].is_none(), "world {w}: slot {slot} on two cells");
                    by_slot[slot] = Some(c);
                }
            }
            let slot_of = |g: u32| cell[g as usize * CW];
            let mut t = String::new();
            use std::fmt::Write;
            writeln!(t, "SMOLCKPT 1").unwrap();
            writeln!(t, "STEP {}", r.step).unwrap();
            writeln!(t, "RNG {} {} {} {}", r.rng.s[0], r.rng.s[1], r.rng.s[2], r.rng.s[3]).unwrap();
            writeln!(t, "NEXTSPECIES {}", r.next_species).unwrap();
            writeln!(t, "CONFIG {}", r.cfg_text.lines().count()).unwrap();
            for l in r.cfg_text.lines() {
                writeln!(t, "{l}").unwrap();
            }
            writeln!(t, "SLOTS {}", nslots[w]).unwrap();
            write!(t, "FREE {}", nfree[w]).unwrap();
            for f in &freel[w * self.fcap..w * self.fcap + nfree[w] as usize] {
                write!(t, " {f}").unwrap();
            }
            writeln!(t).unwrap();
            writeln!(t, "MOLS {}", by_slot.iter().filter(|c| c.is_some()).count()).unwrap();
            for (i, c) in by_slot.iter().enumerate() {
                let Some(c) = *c else { continue };
                let g = w * n + c;
                let cw = &cell[g * CW..(g + 1) * CW];
                let hi = (cw[2] >> 16) as usize;
                let raw = &strand[g * MAXB..g * MAXB + hi];
                let last = raw.iter().rposition(|&b| b != 0).map(|p| p + 1).unwrap_or(0);
                let seq: String = raw[..last].iter().map(|&b| if b == 0 { '.' } else { b as char }).collect();
                let bond = match st[g] {
                    FREE => "F".to_string(),
                    PASSIVE => format!("P {}", slot_of(cw[4])),
                    ACTIVE => {
                        let side = (cw[3] >> 8) & 0xf;
                        let p0 = f32::from_bits(cw[11]);
                        let (lo, hi) = (|k: usize| cw[5 + k] & 0xffff, |k: usize| cw[5 + k] >> 16);
                        format!(
                            "A {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {p0:e} {}",
                            slot_of(cw[4]), sp(cw[9]), sp(cw[10]),
                            lo(0), hi(0), lo(1), hi(1), lo(2), hi(2), lo(3), hi(3),
                            side & 1, (side >> 1) & 1, (side >> 2) & 1, (side >> 3) & 1, cw[12]
                        ) + &if r.cfg.exec_log { format!(" x={:02x}", (cw[3] >> 16) & 0xff) } else { String::new() }
                    }
                    x => panic!("bad cell state {x}"),
                };
                if self.energy {
                    // CELL_ENERGY: the tank's bits, and an active's orig
                    let o = if st[g] == ACTIVE { format!(" o={},{}", cw[13] & 0xffff, cw[13] >> 16) } else { String::new() };
                    writeln!(t, "{i} {} {} {} {seq} {bond} e={:x}{o}", c % gx, c / gx, sp(cw[1]), tank[g].to_bits()).unwrap();
                } else if r.cfg.vesicles && cw[13] != 0 {
                    // B2b knockout filler: its weight override (f32 bits, as output.rs)
                    writeln!(t, "{i} {} {} {} {seq} {bond} w={:08x}", c % gx, c / gx, sp(cw[1]), cw[13]).unwrap();
                } else {
                    writeln!(t, "{i} {} {} {} {seq} {bond}", c % gx, c / gx, sp(cw[1])).unwrap();
                }
            }
            if self.energy {
                writeln!(t, "ENERGY {n}").unwrap();
                for row in ce[w * n..(w + 1) * n].chunks(gx) {
                    let r: Vec<String> = row.iter().map(|e| format!("{:x}", e.to_bits())).collect();
                    writeln!(t, "{}", r.join(" ")).unwrap();
                }
            }
            out.push(t);
        }
        out
    }

    /// V_DEBUG (drain 1): the step's cells after the reactions and at the end, and its records
    /// (the count is reset).
    fn debug_data(&mut self) -> DbgData {
        let s = self.stream.clone();
        let n = s.clone_dtoh(&self.ndbg).unwrap();
        let recs = (0..self.nw)
            .map(|w| {
                let k = (n[w] as usize).min(self.dbgcap);
                if k == 0 { Vec::new() } else { s.clone_dtoh(&self.dbg.slice(w * self.dbgcap * 16..(w * self.dbgcap + k) * 16)).unwrap() }
            })
            .collect();
        s.memset_zeros(&mut self.ndbg).unwrap();
        DbgData {
            st1: s.clone_dtoh(&self.st1).unwrap(),
            cell1: s.clone_dtoh(&self.cell1).unwrap(),
            strand1: if self.vdchem { s.clone_dtoh(&self.strand1).unwrap() } else { Vec::new() },
            st: s.clone_dtoh(&self.st).unwrap(),
            cell: s.clone_dtoh(&self.cell).unwrap(),
            strand: s.clone_dtoh(&self.strand).unwrap(),
            recs,
        }
    }

    /// Every cell's energy and tank (all worlds).
    fn energies(&self) -> (Vec<f64>, Vec<f64>) {
        (self.stream.clone_dtoh(&self.ce).unwrap(), self.stream.clone_dtoh(&self.tank).unwrap())
    }
}

/// Add one drain's energy and death logs to the run's windows, in the CPU's order: per step,
/// World::energy_influx's sums (influx, then the cap excess when diffusing), then the step's
/// actions' flows in commit order (EDelta::apply); the deaths (record_death; integer totals, so
/// in any order). Species handles are this drain's lookups.
fn ledger(r: &mut Run, e: &EData, nblk: usize) {
    let id_of = |h: u32| if h & HANDLE == 0 { h } else { e.ids[(h & !HANDLE) as usize] };
    let c = &r.cfg;
    if c.cell_energy {
        let (inf, diffuse) = (c.e_influx, c.e_diffuse > 0.0);
        let st = &mut r.e_stats;
        let mut ri = 0usize;
        for s in 0..e.steps {
            let hs = &e.fhdr[s * nblk..(s + 1) * nblk];
            let mut added = 0.0;
            for &h in hs {
                let (ni, nx, base) = ((h & 0x1ff) as usize, ((h >> 9) & 0x1ff) as usize, (h >> 32) as usize);
                let mut k = 0;
                for x in 0..nx {
                    let before = e.fval[base + 2 * x] as usize;
                    while k < before {
                        added += inf;
                        k += 1;
                    }
                    added += f64::from_bits(e.fval[base + 2 * x + 1]);
                }
                while k < ni {
                    added += inf;
                    k += 1;
                }
            }
            st.influx += added;
            if diffuse {
                let mut over = 0.0;
                for &h in hs {
                    let (nx, no, base) = (((h >> 9) & 0x1ff) as usize, ((h >> 18) & 0x1ff) as usize, (h >> 32) as usize);
                    for &v in &e.fval[base + 2 * nx..base + 2 * nx + no] {
                        over += f64::from_bits(v);
                    }
                }
                st.heat_cap += over;
            }
            let end = e.rend[s] as usize;
            while ri < end {
                let h = e.rec[ri];
                let m = (h & 0xff) as u32;
                let mut f = [0.0f64; 8];
                let mut j = ri + 1;
                for (k, v) in f.iter_mut().enumerate() {
                    if m >> k & 1 == 1 {
                        *v = f64::from_bits(e.rec[j]);
                        j += 1;
                    }
                }
                ri = j;
                // a zero adds nothing (the sums are never -0)
                let fields = [&mut st.heat_decay, &mut st.heat_lost, &mut st.heat_lysis, &mut st.heat_copy, &mut st.heat_cap, &mut st.heat_step, &mut st.spent_mol, &mut st.spent_cell];
                for (k, acc) in fields.into_iter().enumerate() {
                    if m >> k & 1 == 1 {
                        *acc += f[k];
                    }
                }
                if h >> 8 & 1 == 1 {
                    let sp = st.sp.entry(id_of((h >> 32) as u32)).or_insert((0.0, 0.0, 0));
                    sp.0 += f[6];
                    sp.1 += f[7];
                    sp.2 += (h >> 16) & 0xffff;
                }
            }
        }
    }
    for d in e.deaths.chunks(2) {
        let (sp, life, made, copied) = (id_of(d[0] as u32), d[0] >> 32, d[1] & 0xffff_ffff, d[1] >> 32);
        let a = r.lives.entry(sp).or_default();
        a.died += 1;
        a.life_sum += life;
        a.made_any += (made > 0) as u64;
        a.made_sum += made;
        a.copied_any += (copied > 0) as u64;
        a.copied_sum += copied;
    }
}

/// SPECIESFORGET's checkpoint line from the run's registry now (smol's write_checkpoint).
fn forget_of(r: &Run) -> Option<String> {
    let c = r.forget_cutoff;
    r.cfg.species_forget.then(|| forget_line(c, r.map.values().copied().filter(|&id| id < c)))
}

/// A checkpoint text from the device -> World::restore (validates it) -> the checkpoint file,
/// with `forget` (SPECIESFORGET's line, taken from the registry just after the step's sweep).
fn checkpoint(r: &Run, text: &str, forget: Option<&str>) -> String {
    let w = World::restore(&r.cfg, text).unwrap_or_else(|e| die(&format!("{}: GPU state does not restore: {e}", r.dir.display())));
    if checkpoint_text(&w, &r.cfg_text) != text {
        die(&format!("{}: GPU checkpoint text does not round-trip", r.dir.display()));
    }
    let text = format!("{text}{}", forget.unwrap_or(""));
    write_checkpoint_raw(&r.dir, w.step, &text).unwrap_or_else(|e| die(&format!("{}: {e}", r.dir.display())))
}

/// What one batch's outputs need from the device, read right after its drain (so the host can
/// write them while the GPU runs the next batch): the cells' state, and per world with outputs
/// due, its step, checkpoint text and the live view's pick and strands.
struct Pending {
    view: Option<View>,
    /// V_DEBUG: the step's cells after the reactions and at the end, and its records
    dbg: Option<DbgData>,
    /// every cell's energy and tank, when an energy.tsv row is due
    energy: Option<(Vec<f64>, Vec<f64>)>,
    /// B2b V_DECAY_CHEM: every vesicle's weight at the last death roll, when a vesicles.tsv row is due
    vw: Option<Vec<f64>>,
    /// per world: the batch's energy and death logs (added to the run's windows first)
    edata: Vec<Option<EData>>,
    due: Vec<Due>,
}

struct DbgData {
    st1: Vec<u8>,
    cell1: Vec<u32>,
    /// B2b: every strand after the reactions (V_DECAY_CHEM only)
    strand1: Vec<u8>,
    st: Vec<u8>,
    cell: Vec<u32>,
    /// every cell's strand buffer (MAXB bytes each)
    strand: Vec<u8>,
    /// per world
    recs: Vec<Vec<u32>>,
}

struct Due {
    w: usize,
    t: u64,
    text: Option<String>,
    /// SPECIESFORGET at this checkpoint: (forgotten, kept)
    forget: Option<(usize, usize)>,
    /// SPECIESFORGET: the checkpoint's FORGET line (the registry after the sweep)
    fline: Option<String>,
    live: Option<(smol::output::LivePick, HashMap<usize, Vec<u8>>)>,
}

/// The live molecules of world `w` (global cells), and as (species, bound, slot).
fn live_mols(v: &View, w: usize, nc: usize) -> (Vec<usize>, Vec<(u32, bool, usize)>) {
    let cells: Vec<usize> = (w * nc..(w + 1) * nc).filter(|&g| v.st[g] != EMPTY).collect();
    let mols = cells.iter().map(|&g| (v.gat[3 * g], v.st[g] != FREE, v.gat[3 * g + 1] as usize)).collect();
    (cells, mols)
}

/// Which outputs smol's step loop makes after step `t` of a run (bin/smol.rs).
fn view_due(r: &Run, t: u64) -> bool {
    let c = &r.cfg;
    t % c.popdy_every == 0 || t % c.snap_every == 0 || (c.live_every > 0 && t % c.live_every == 0) || t % c.ckpt_every == 0 || t % 1000 == 0 || r.extinct == Some(t) || energy_due(r, t)
        || (c.vesicles && (c.v_debug || t % c.copy_every == 0 || members_due(c, t)))
}

/// A vesmembers.tsv.gz block after step t: at checkpoints, and every V_MEMBERS_EVERY steps.
fn members_due(c: &Config, t: u64) -> bool {
    t % c.ckpt_every == 0 || (c.v_members_every > 0 && t % c.v_members_every == 0)
}

/// An energy.tsv row after step t (bin/smol.rs).
fn energy_due(r: &Run, t: u64) -> bool {
    r.cfg.cell_energy && t % r.cfg.copy_every == 0
}

/// After a drain: read what the batch's outputs need from the device (`due`: the worlds that
/// reached their batch end or died out in it). SPECIESFORGET is done here, before the next batch
/// runs (its lookups must see the forgetting; the device's table is emptied with it).
fn prepare(runs: &mut [Run], due: &[bool], dev: &mut Dev, edata: Vec<Option<EData>>) -> Pending {
    let need_view = runs.iter().zip(due).any(|(r, &d)| d && view_due(r, r.step));
    let need_text = runs.iter().zip(due).any(|(r, &d)| d && r.step % r.cfg.ckpt_every == 0);
    let need_energy = runs.iter().zip(due).any(|(r, &d)| d && energy_due(r, r.step));
    let view = if need_view { Some(dev.view()) } else { None };
    let mut texts = if need_text { dev.texts(runs).into_iter().map(Some).collect() } else { vec![None; runs.len()] };
    let energy = if need_energy { Some(dev.energies()) } else { None };
    let dbg = if dev.ves && runs[0].cfg.v_debug { Some(dev.debug_data()) } else { None };
    let need_vw = dev.vdchem && runs.iter().zip(due).any(|(r, &d)| d && r.step % r.cfg.copy_every == 0);
    let vw = if need_vw { Some(dev.stream.clone_dtoh(&dev.vw).unwrap()) } else { None };
    let mut out = Pending { view: None, dbg, energy, vw, edata, due: Vec::new() };
    for (w, r) in runs.iter_mut().enumerate() {
        if !due[w] {
            continue;
        }
        let t = r.step;
        let forget = if t % r.cfg.ckpt_every == 0 && r.cfg.species_forget {
            // World::forget_species
            let v = view.as_ref().unwrap();
            let nc = dev.ncells;
            let live: HashSet<u32> = (w * nc..(w + 1) * nc).filter(|&g| v.st[g] != EMPTY).map(|g| v.gat[3 * g]).collect();
            let cutoff = r.forget_cutoff;
            let before = r.map.len();
            r.map.retain(|_, id| *id >= cutoff || live.contains(id));
            r.forget_cutoff = r.next_species;
            dev.spc_clear(w);
            Some((before - r.map.len(), r.map.len()))
        } else {
            None
        };
        let live = if r.cfg.live_every > 0 && t % r.cfg.live_every == 0 {
            let v = view.as_ref().unwrap();
            let (cells, mols) = live_mols(v, w, dev.ncells);
            let pick = smol::output::live_pick(&mols);
            let seqs = pick.top.iter().map(|&(_, _, k)| (k, dev.seq(cells[k], v.gat[3 * cells[k] + 2] as usize))).collect();
            Some((pick, seqs))
        } else {
            None
        };
        let text = if t % r.cfg.ckpt_every == 0 { texts[w].take() } else { None };
        let fline = if text.is_some() { forget_of(r) } else { None };
        out.due.push(Due { w, t, text, forget, fline, live });
    }
    out.view = view;
    out
}

/// What smol's step loop does after step `d.t` (bin/smol.rs), for world `d.w` of the batch:
/// popdy, snapshot, live view, copies, checkpoint (KEEPCKPT, SPECIESFORGET), progress line,
/// extinction. Host only. `energy`: every cell's energy and tank (energy.tsv).
fn outputs(r: &mut Run, d: &Due, view: Option<&View>, energy: Option<&(Vec<f64>, Vec<f64>)>, dbg: Option<&DbgData>, vw: Option<&[f64]>, nc: usize) {
    let (t, w) = (d.t, d.w);
    let c = r.cfg.clone();
    let dir = r.dir.clone();
    let fail = |e: std::io::Error| bail::<()>(&dir, e);
    let cells = || {
        let v = view.expect("cell view");
        (w * nc..(w + 1) * nc).filter(move |&g| v.st[g] != EMPTY)
    };
    let sp_of = |g: usize| view.unwrap().gat[3 * g];
    let vals = || -> Vec<u32> {
        let v = view.unwrap();
        (w * nc..(w + 1) * nc)
            .map(|g| match v.st[g] {
                EMPTY => 0,
                FREE => v.gat[3 * g],
                _ => v.gat[3 * g] | 0x8000_0000,
            })
            .collect()
    };
    if t % c.popdy_every == 0 {
        r.out.popdy_counts(t, cells().map(sp_of)).unwrap_or_else(fail);
    }
    // VESICLES: a frame of the vesicle grid (ves::frame), else of the cells
    let frame = || -> (usize, usize, Vec<u32>) {
        if !c.vesicles {
            return (c.gridx, c.gridy, vals());
        }
        let v = view.unwrap();
        let cells: Vec<Option<(u32, bool)>> = (w * nc..(w + 1) * nc).map(|g| if v.st[g] == EMPTY { None } else { Some((v.gat[3 * g], v.st[g] != FREE)) }).collect();
        (c.vgridx, c.vgridy, ves::frame(&cells, c.v_cap))
    };
    if t % c.snap_every == 0 {
        let (fx, fy, f) = frame();
        r.out.snapshot_frame(t, fx, fy, &f).unwrap_or_else(fail);
    }
    if let Some((pick, seqs)) = &d.live {
        let (fx, fy, f) = frame();
        r.out.live_frame(&dir, t, fx, fy, &f, pick, &mut |k| seqs[&k].clone()).unwrap_or_else(fail);
    }
    // (every step with vesicle outputs downloads the view: view_due)
    if let (true, Some(v)) = (c.vesicles, view) {
        if t % c.copy_every == 0 {
            let counts: Vec<u32> = (w * nc..(w + 1) * nc).collect::<Vec<_>>().chunks(c.v_cap).map(|ch| ch.iter().filter(|&&g| v.st[g] != EMPTY).count() as u32).collect();
            let st = std::mem::take(&mut r.vstats);
            // B2b: the weights of this world's vesicles at the last death roll
            let nv = c.vgridx * c.vgridy;
            let wv = vw.map(|a| a[w * nv..(w + 1) * nv].iter().copied().filter(|&x| x >= 0.0).collect::<Vec<f64>>());
            ves::row(&dir, t, &counts, &st, c.v_break + c.v_migrate > 0, wv.as_deref()).unwrap_or_else(fail);
        }
        if members_due(&c, t) {
            let sp: Vec<Option<u32>> = (w * nc..(w + 1) * nc).map(|g| if v.st[g] == EMPTY { None } else { Some(v.gat[3 * g]) }).collect();
            ves::members(&dir, t, c.vgridx, c.v_cap, &sp).unwrap_or_else(fail);
        }
        if let (Some(db), Some(dd)) = (r.vdebug.as_mut(), dbg) {
            // world-local cells: (slot, species, state, partner, sequence key of a free molecule)
            let cells = |st: &[u8], cell: &[u32], sp: bool| -> Vec<Option<(u32, u32, u8, Option<u32>, Option<u64>, Option<u64>)>> {
                (w * nc..(w + 1) * nc)
                    .map(|g| {
                        let s = st[g];
                        if s == EMPTY {
                            return None;
                        }
                        let cw = &cell[g * CW..(g + 1) * CW];
                        let p = if s == FREE { None } else { Some(cw[4] - (w * nc) as u32) };
                        // a free molecule's sequence key, from its bytes (the checker matches keys and species)
                        let key = || gpu_key(&dd.strand[g * MAXB..g * MAXB + (cw[2] & 0xffff) as usize]) as u64;
                        // a bound molecule's reaction state: its record but word 1 (species
                        // handle) and 4 (partner's cell), FNV-1a
                        let h = (s != FREE).then(|| {
                            cw.iter().enumerate().filter(|&(i, _)| i != 1 && i != 4).fold(0xcbf2_9ce4_8422_2325u64, |h, (_, &x)| (h ^ x as u64).wrapping_mul(0x100_0000_01b3))
                        });
                        Some((cw[0], if sp { v.gat[3 * g] } else { 0 }, s, p, if sp && s == FREE { Some(key()) } else { None }, h))
                    })
                    .collect()
            };
            db.dump("S1", t, c.v_cap, &cells(&dd.st1, &dd.cell1, false), false).unwrap_or_else(fail);
            db.dump("S2", t, c.v_cap, &cells(&dd.st, &dd.cell, true), true).unwrap_or_else(fail);
            if c.v_decay_chem > 0.0 {
                // B2b: every molecule's strand (its first len bytes) and weight override after
                // the reactions (what the death roll reads)
                let ws: Vec<Option<(String, Option<u32>)>> = (w * nc..(w + 1) * nc)
                    .map(|g| {
                        if dd.st1[g] == EMPTY {
                            return None;
                        }
                        let cw = &dd.cell1[g * CW..(g + 1) * CW];
                        let len = (cw[2] & 0xffff) as usize;
                        let sq = String::from_utf8_lossy(&dd.strand1[g * MAXB..g * MAXB + len]).into_owned();
                        Some((sq, (cw[13] != 0).then_some(cw[13])))
                    })
                    .collect();
                db.dump_strands(t, c.v_cap, &ws).unwrap_or_else(fail);
            }
            db.records(t, &dd.recs[w]).unwrap_or_else(fail);
        }
    }
    if energy_due(r, t) {
        // output::energy_log: cells in cell order, molecules in slot order
        let (ce, tank) = energy.expect("cell energies");
        let v = view.expect("cell view");
        let mut mols: Vec<(u32, u32, f64)> = cells().map(|g| (v.gat[3 * g + 1], v.gat[3 * g + 2], tank[g])).collect();
        mols.sort_unstable_by_key(|m| m.0);
        let cells_e: f64 = ce[w * nc..(w + 1) * nc].iter().sum();
        let mols_e: f64 = mols.iter().map(|m| m.1 as f64 + m.2).sum();
        let tank_e: f64 = mols.iter().map(|m| m.2).sum();
        let st = std::mem::take(&mut r.e_stats);
        smol::output::energy_row(&dir, t, mols.len(), cells_e + mols_e, cells_e, nc, tank_e, &st).unwrap_or_else(fail);
    }
    if t % c.copy_every == 0 {
        r.out.flush_copies(t).unwrap_or_else(fail);
        r.out.flush_lives_of(t, &mut r.lives).unwrap_or_else(fail);
    }
    if t % c.ckpt_every == 0 {
        r.out.flush_copies(t).unwrap_or_else(fail);
        let name = checkpoint(r, d.text.as_ref().expect("checkpoint text"), d.fline.as_deref());
        r.ckpts.push(name);
        r.out.flush_lives_of(t, &mut r.lives).unwrap_or_else(fail);
        r.out.rotate_logs().unwrap_or_else(fail);
        if let Some((forgot, kept)) = d.forget {
            // done in `prepare`
            writeln!(r.log, "SPECIESFORGET step {t}: forgot {forgot}, kept {kept}").unwrap_or_else(fail);
        }
        prune_checkpoints(&dir, &mut r.ckpts, c.keep_ckpt, c.ckpt_keep_every);
    }
    if t % 1000 == 0 {
        let v = view.unwrap();
        let n = cells().count();
        let bound = cells().filter(|&g| v.st[g] != FREE).count();
        let st = std::mem::take(&mut r.stats);
        let line = progress_line(t, n, bound, t as f64 / r.start.elapsed().as_secs_f64().max(1e-9), &st);
        writeln!(r.log, "{line}").unwrap_or_else(fail);
    }
    if r.extinct == Some(t) {
        r.out.popdy_counts(t, std::iter::empty()).unwrap_or_else(fail);
        writeln!(r.log, "EXTINCT at step {t}").unwrap_or_else(fail);
    }
}

fn write_outputs(runs: &mut [Run], p: Pending, nc: usize, nblk: usize) {
    let mut by_world: Vec<Option<&Due>> = vec![None; runs.len()];
    for d in &p.due {
        by_world[d.w] = Some(d);
    }
    par_runs(runs, |w, r| {
        if let Some(e) = &p.edata[w] {
            ledger(r, e, nblk);
        }
        if let Some(d) = by_world[w] {
            outputs(r, d, p.view.as_ref(), p.energy.as_ref(), p.dbg.as_ref(), p.vw.as_deref(), nc);
        }
    });
}

/// --check: an energy window's flows, every f64 as its bits.
fn estats_text(s: &EnergyStats) -> String {
    let f = [s.influx, s.heat_decay, s.heat_lost, s.heat_lysis, s.heat_copy, s.heat_cap, s.heat_step, s.spent_mol, s.spent_cell].map(f64::to_bits);
    let mut sp: Vec<_> = s.sp.iter().map(|(k, v)| (*k, v.0.to_bits(), v.1.to_bits(), v.2)).collect();
    sp.sort_unstable();
    format!("{f:x?} {:?} {sp:x?}", [s.copies_paid, s.stalls, s.lysis_events, s.lysis_released, s.lysed_syms])
}

/// --check: OFFSPRINGLOG's totals.
fn lives_text(l: &smol::FastMap<u32, LifeAgg>) -> String {
    let mut v: Vec<_> = l.iter().map(|(k, a)| (*k, a.died, a.life_sum, a.made_any, a.made_sum, a.copied_any, a.copied_sum)).collect();
    v.sort_unstable();
    format!("{v:?}")
}

fn first_diff(a: &str, b: &str) -> Option<(usize, String, String)> {
    let (mut la, mut lb) = (a.lines(), b.lines());
    let mut i = 0;
    loop {
        i += 1;
        match (la.next(), lb.next()) {
            (None, None) => return None,
            (x, y) if x == y => continue,
            (x, y) => return Some((i, x.unwrap_or("<end>").to_string(), y.unwrap_or("<end>").to_string())),
        }
    }
}

/// `smol-gpu bench-align LA LB [REPS] [SEED] [DEVICE]`: time each alignment version on random
/// strings of lengths LA and LB (one block, REPS alignments in a row) and check each result
/// against the CPU's Aligner (on many random pairs of up to these lengths as well).
fn bench_align(args: &[String]) {
    let num = |i: usize, d: u64| args.get(i).map_or(d, |v| v.parse().unwrap_or_else(|_| die("bench-align LA LB [REPS] [SEED] [DEVICE]")));
    let (la, lb, reps, seed, device) = (num(2, 0) as usize, num(3, 0) as usize, num(4, 20) as u32, num(5, 1), num(6, 0) as usize);
    if la == 0 || lb == 0 || la > MAXB || lb > MAXB {
        die("bench-align LA LB [REPS] [SEED] [DEVICE] (1 <= LA, LB <= 2048)");
    }
    let ctx = CudaContext::new(device).unwrap_or_else(|e| die(&format!("device {device}: {e:?}")));
    let s = ctx.default_stream();
    let module = ctx.load_module(Ptx::from_src(include_str!(concat!(env!("OUT_DIR"), "/phased.ptx")))).unwrap();
    let f = module.load_function("bench_align_kernel").unwrap();
    let tab = smol::symbols::Table::new();
    let score: Vec<f32> = tab.score.iter().flatten().copied().collect();
    let index: Vec<u8> = tab.index.iter().map(|&i| i as u8).collect();
    let (score_d, index_d) = (s.clone_htod(&score).unwrap(), s.clone_htod(&index).unwrap());
    let out_d = s.alloc_zeros::<u32>(5).unwrap();
    let scr_d = s.alloc_zeros::<u32>(2 * 32 * (MAXB + 1)).unwrap();
    let mut rng = Xoshiro::new(seed);
    let mut al = smol::align::Aligner::new();
    let run = |a: &[u8], b: &[u8], reps: u32, mode: u32| -> (f64, [u32; 5]) {
        let (a_d, b_d) = (s.clone_htod(a).unwrap(), s.clone_htod(b).unwrap());
        let (la, lb) = (a.len() as u32, b.len() as u32);
        let cfg = LaunchConfig { grid_dim: (1, 1, 1), block_dim: (512, 1, 1), shared_mem_bytes: 0 };
        s.synchronize().unwrap();
        let t = Instant::now();
        let mut lb_ = s.launch_builder(&f);
        lb_.arg(&score_d).arg(&index_d).arg(&a_d).arg(&la).arg(&b_d).arg(&lb).arg(&reps).arg(&mode).arg(&out_d).arg(&scr_d);
        unsafe { lb_.launch(cfg) }.unwrap();
        s.synchronize().unwrap();
        let secs = t.elapsed().as_secs_f64();
        let o = s.clone_dtoh(&out_d).unwrap();
        (secs, [o[0], o[1], o[2], o[3], o[4]])
    };
    let cpu = |al: &mut smol::align::Aligner, a: &[u8], b: &[u8]| -> [u32; 5] {
        let comp: Vec<u8> = a.iter().map(|&c| smol::symbols::complement(c)).collect();
        let r = al.align(&comp, b, &tab);
        [r.score.to_bits(), r.s1 as u32, r.e1 as u32, r.s2 as u32, r.e2 as u32]
    };
    let rand_seq = |rng: &mut Xoshiro, n: usize, k: usize| -> Vec<u8> { (0..n).map(|_| smol::symbols::KEY[rng.below(k)]).collect() };
    let modes: [(u32, &str, bool); 5] = [(0, "block_align<512>", lb <= 2048), (1, "block_align<128>", lb <= 512), (2, "block_align<32>", lb <= 128), (3, "warp/coop_align", true), (4, "row_align", la <= 32)];
    // exactness: random pairs up to (la, lb), varied alphabets (ties)
    let mut bad = 0;
    for n in 0..300 {
        let k = if n % 3 == 0 { 3 } else { smol::symbols::KEY.len() };
        let (na, nb) = (1 + rng.below(la), 1 + rng.below(lb));
        let a = rand_seq(&mut rng, na, k);
        let b = rand_seq(&mut rng, nb, k);
        let want = cpu(&mut al, &a, &b);
        for &(m, name, ok) in &modes {
            if !ok || (m == 4 && a.len() > 32) || (m == 1 && b.len() > 512) || (m == 2 && b.len() > 128) {
                continue;
            }
            let got = run(&a, &b, 1, m).1;
            if got != want {
                bad += 1;
                if bad <= 5 {
                    eprintln!("MISMATCH {name} la {} lb {}: gpu {got:?} cpu {want:?}", a.len(), b.len());
                }
            }
        }
    }
    println!("exactness: 300 random pairs up to {la} x {lb}, every version: {}", if bad == 0 { "identical to the CPU".to_string() } else { format!("{bad} MISMATCHES") });
    // timing on one random pair of exactly (la, lb)
    let a = rand_seq(&mut rng, la, smol::symbols::KEY.len());
    let b = rand_seq(&mut rng, lb, smol::symbols::KEY.len());
    for &(m, name, ok) in modes.iter().chain([(9u32, "barriers only (512)", true)].iter()) {
        if !ok {
            continue;
        }
        run(&a, &b, 1, m); // warm-up
        let (t, _) = run(&a, &b, reps, m);
        let us = t * 1e6 / reps as f64;
        println!("{name:22} {la} x {lb}: {us:9.1} us per alignment, {:6.1} ns per wavefront step", us * 1e3 / (la + lb.div_ceil(4)) as f64);
    }
    if bad > 0 {
        std::process::exit(2);
    }
}

/// smol-gpu knockout CKPT OUTDIR CELLS [--filler SEQ [--filler-weight W|keep]]: B2a Stage 1's
/// knockout (experiments/b2/B2_PLAN.md), on the host only. Removes the molecules on the cells
/// listed in the file CELLS (lines "x y", the checkpoint's molecule coordinates) with
/// World::knock_out (a removed molecule's partner is freed), or with --filler replaces each by a
/// free molecule SEQ (World::replace_with), and writes the result as OUTDIR's checkpoint at the
/// same step (same config and RNG), to be resumed with --reseed. B2b (docs/b2b_durability.md):
/// --filler-weight gives each filler a V_DECAY_CHEM weight override, a fixed W or `keep` (the
/// weight of the molecule it replaces).
fn knockout_cmd(a: &[String]) {
    let usage = "usage: smol-gpu knockout CKPT OUTDIR CELLS [--filler SEQ [--filler-weight W|keep]]";
    let mut rest = Vec::new();
    let (mut filler, mut fw) = (None::<String>, smol::world::FillerWeight::None);
    let mut i = 0;
    while i < a.len() {
        match a[i].as_str() {
            "--filler" => {
                filler = Some(a.get(i + 1).unwrap_or_else(|| die(usage)).clone());
                i += 2;
            }
            "--filler-weight" => {
                let v = a.get(i + 1).unwrap_or_else(|| die(usage));
                fw = if v == "keep" {
                    smol::world::FillerWeight::Keep
                } else {
                    let w: f32 = v.parse().unwrap_or_else(|_| die("--filler-weight: a number or keep"));
                    if !(w > 0.0 && w.is_finite()) {
                        die("--filler-weight must be > 0");
                    }
                    smol::world::FillerWeight::Fixed(w)
                };
                i += 2;
            }
            _ => {
                rest.push(a[i].clone());
                i += 1;
            }
        }
    }
    let a = rest;
    if a.len() != 3 || (filler.is_none() && fw != smol::world::FillerWeight::None) {
        die(usage);
    }
    let path = Path::new(&a[0]);
    let text = read_gz(path);
    let lines: Vec<&str> = text.lines().collect();
    let ci = lines.iter().position(|l| l.starts_with("CONFIG ")).unwrap_or_else(|| die("no CONFIG in checkpoint"));
    let n: usize = lines[ci][7..].trim().parse().unwrap();
    let cfg_text = lines[ci + 1..ci + 1 + n].join("\n");
    let cfg = vworld(Config::parse(&cfg_text).unwrap_or_else(|e| bail(path, e)));
    let mut world = World::restore(&cfg, &text).unwrap_or_else(|e| bail(path, e));
    let cells: Vec<usize> = std::fs::read_to_string(&a[2])
        .unwrap_or_else(|e| die(&format!("{}: {e}", a[2])))
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let v: Vec<usize> = l.split_whitespace().map(|x| x.parse().unwrap_or_else(|_| die(&format!("bad cell line: {l}")))).collect();
            if v.len() != 2 || v[0] >= world.gx() || v[1] >= world.gy() {
                die(&format!("bad cell line: {l}"));
            }
            world.cell(v[0], v[1])
        })
        .collect();
    struct Nop;
    impl Observer for Nop {
        fn new_species(&mut self, _: u32, _: u64, _: i64, _: i64, _: &[u8]) {}
        fn product(&mut self, _: u32, _: u32, _: u32, _: bool) {}
    }
    let empty = cells.iter().filter(|&&c| world.grid()[c] == 0).count();
    let removed = match &filler {
        Some(f) => world.replace_with(&cells, f.as_bytes(), fw, &mut Nop).unwrap_or_else(|e| bail(path, e)),
        None => world.knock_out(&cells, &mut Nop),
    };
    let out = Path::new(&a[1]);
    std::fs::create_dir_all(out).unwrap_or_else(|e| bail(out, e));
    let name = write_checkpoint(out, &world, &cfg_text).unwrap_or_else(|e| bail(out, e));
    let what = match &filler {
        Some(f) => format!("replaced by {f}"),
        None => "removed".to_string(),
    };
    eprintln!("smol-gpu knockout: {} cells listed, {removed} molecules {what} ({empty} cells empty), {} now; wrote {name}", cells.len(), world.count());
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.get(1).map(String::as_str) == Some("knockout") {
        knockout_cmd(&args[2..]);
        return;
    }
    if args.get(1).map(String::as_str) == Some("bench-align") {
        bench_align(&args);
        return;
    }
    let usage = "usage: smol-gpu resume|run [--nsteps N | --steps S] [--set K=V]... [--reseed S] [--log NAME] [--check] [--stats] [--profile] [--device D] [--drain D] INPUT...";
    let resume = match args.get(1).map(String::as_str) {
        Some("resume") => true,
        Some("run") => false,
        _ => die(usage),
    };
    let (mut nsteps, mut steps, mut sets, mut inputs) = (None::<u64>, None::<u64>, Vec::new(), Vec::new());
    let (mut check, mut stats, mut profile, mut device, mut drain) = (false, false, false, 0usize, 0usize);
    let (mut reseed, mut log) = (None::<u64>, None::<String>);
    // alignments of more DP cells than this are computed by a whole warp
    let mut coop = 64u32;
    // binding cache entries (a power of two; 0: no cache)
    let mut bcache = 1usize << 21;
    // known-species table entries per world (a power of two; 0: none; default: see below)
    let mut spsize: Option<usize> = None;
    // large alignments: queued and done by a block each (true), or by the warp in the act kernel;
    // default (measured on aida): the warp for one world, the queue for a batch
    let mut queue: Option<bool> = None;
    // --test-early-drain N: an early drain after every N steps of a batch as well (0: off)
    let mut halt_test = 0u32;
    let mut i = 2;
    let val = |i: usize| -> &str { args.get(i + 1).map(String::as_str).unwrap_or_else(|| die(usage)) };
    while i < args.len() {
        match args[i].as_str() {
            "--nsteps" => nsteps = Some(val(i).parse().unwrap_or_else(|_| die("bad --nsteps"))),
            "--steps" => steps = Some(val(i).parse().unwrap_or_else(|_| die("bad --steps"))),
            "--set" => sets.push(val(i).to_string()),
            "--reseed" => reseed = Some(val(i).parse().unwrap_or_else(|_| die("bad --reseed"))),
            "--log" => log = Some(val(i).to_string()),
            "--device" => device = val(i).parse().unwrap_or_else(|_| die("bad --device")),
            "--drain" => drain = val(i).parse().unwrap_or_else(|_| die("bad --drain")),
            "--coop" => coop = val(i).parse().unwrap_or_else(|_| die("bad --coop")),
            "--bcache" => bcache = val(i).parse().unwrap_or_else(|_| die("bad --bcache")),
            "--test-early-drain" => halt_test = val(i).parse().unwrap_or_else(|_| die("bad --test-early-drain")),
            "--species-table" => spsize = Some(val(i).parse().unwrap_or_else(|_| die("bad --species-table"))),
            "--align" => {
                queue = match val(i) {
                    "queue" => Some(true),
                    "warp" => Some(false),
                    _ => die("--align queue|warp"),
                }
            }
            "--check" => {
                check = true;
                i += 1;
                continue;
            }
            "--stats" => {
                stats = true;
                i += 1;
                continue;
            }
            "--profile" => {
                profile = true;
                i += 1;
                continue;
            }
            a if a.starts_with("--") => die(&format!("unknown option {a}")),
            a => {
                inputs.push(PathBuf::from(a));
                i += 1;
                continue;
            }
        }
        i += 2;
    }
    if inputs.is_empty() {
        die(usage);
    }
    // each run's progress lines: stdout for one run, a file in each directory for a batch
    if log.is_none() && inputs.len() > 1 {
        log = Some("log.txt".into());
    }
    let dirs: HashSet<PathBuf> = inputs.iter().map(|p| p.parent().map(Path::to_path_buf).unwrap_or_default()).collect();
    if dirs.len() != inputs.len() {
        die("each input needs its own directory");
    }
    let t_load = Instant::now();
    let mut runs: Vec<Run> = Vec::new();
    for p in &inputs {
        let r = load(p, resume, &sets, reseed, log.as_deref());
        if let Some(r0) = runs.first() {
            let (c0, c) = (&r0.cfg, &r.cfg);
            if (c.gridx, c.gridy, c.maxl, c.mutate.to_bits(), c.decay.to_bits()) != (c0.gridx, c0.gridy, c0.maxl, c0.mutate.to_bits(), c0.decay.to_bits()) {
                die(&format!("{}: a batch needs the same GRIDX, GRIDY, MAXLEN, MUTATE and DECAY", p.display()));
            }
            let chem = |c: &Config| {
                let e = [c.e_max, c.e_influx, c.e_diffuse, c.e_return, c.e_mol_max, c.e_lysis, c.e_step].map(f64::to_bits);
                (c.cell_energy, c.lysis_mode, c.offspring_log, c.exec_log, e)
            };
            if chem(c) != chem(c0) {
                die(&format!("{}: a batch needs the same CELL_ENERGY, LYSIS, E_*, OFFSPRINGLOG and EXECLOG", p.display()));
            }
            let vp = |c: &Config| (c.vesicles, c.vgridx, c.vgridy, c.v_cap, c.v_decay.to_bits(), c.v_shuffle, c.v_debug, (c.v_break, c.v_migrate, c.v_migrate_frac.to_bits(), c.v_divlog), (c.v_decay_chem.to_bits(), c.v_decay_chem_seed, c.v_decay_chem_decouple, c.agent_seqs.first().cloned()));
            if vp(c) != vp(c0) {
                die(&format!("{}: a batch needs the same VESICLES, VGRIDX, VGRIDY, V_CAP, V_DECAY, V_SHUFFLE, V_BREAK, V_MIGRATE, V_MIGRATE_FRAC, V_DIVLOG, V_DECAY_CHEM (seed, decouple, first AGENT) and V_DEBUG", p.display()));
            }
        }
        runs.push(r);
    }
    // how many steps: --steps S, or to --nsteps N (absolute, as smol; then all must start together),
    // or to each config's NSTEPS
    let total = match (steps, nsteps) {
        (Some(s), _) => s,
        (None, n) => {
            let ends: Vec<u64> = runs.iter().map(|r| n.unwrap_or(r.cfg.nsteps).saturating_sub(r.step)).collect();
            if ends.iter().any(|&e| e != ends[0]) {
                die("runs need the same number of steps: use --steps");
            }
            ends[0]
        }
    };
    let (gx, gy) = (runs[0].cfg.gridx, runs[0].cfg.gridy);
    // the language is the batch's (docs/language_search.md): every run must have the same one
    if runs.iter().any(|r| r.cfg.lang != runs[0].cfg.lang) {
        die("runs in one batch need the same language (L_COPY, L_ARGS, L_LABEL, L_ORDER)");
    }
    // VESICLES: the colours are the vesicle grid's (divisions, vops_kernel); there are no phases
    let ves = runs[0].cfg.vesicles;
    if ves && check {
        die("--check: VESICLES has no CPU version to compare with (docs/b2_vesicles.md section 3)");
    }
    let cols = if ves { colouring(runs[0].cfg.vgridx, runs[0].cfg.vgridy) } else { colouring(gx, gy) };
    let ncol = cols.len();
    // drains happen at every output step; between them at most every `drain` steps (the buffers
    // are sized for it)
    let gap = runs.iter().map(|r| to_next_output(&r.cfg, 0)).min().unwrap() as usize;
    drain = if drain == 0 { gap } else { drain.min(gap) };
    if check || (ves && runs[0].cfg.v_debug) {
        drain = 1;
    }
    let ctx = CudaContext::new(device).unwrap_or_else(|e| die(&format!("device {device}: {e:?}")));
    // SMOL_GPU_PTX: load the kernels from this file instead (timing experiments)
    let ptx = match std::env::var("SMOL_GPU_PTX") {
        Ok(f) => Ptx::from_src(std::fs::read_to_string(&f).unwrap_or_else(|e| die(&format!("{f}: {e}")))),
        Err(_) => Ptx::from_src(include_str!(concat!(env!("OUT_DIR"), "/phased.ptx"))),
    };
    let module = ctx.load_module(ptx).unwrap();
    // the stage 2 code (CELL_ENERGY, LYSIS, OFFSPRINGLOG) is in its own kernels (_e), so that the
    // classic chemistry runs without it
    let e = if runs[0].cfg.cell_energy || runs[0].cfg.offspring_log { "_e" } else { "" };
    let act_f = module.load_function(&format!("act_kernel{e}")).unwrap();
    let merge_f = module.load_function("merge_kernel").unwrap();
    let align_f = module.load_function("align_kernel").unwrap();
    let replay_f = module.load_function(&format!("replay_kernel{e}")).unwrap();
    let resolve_f = module.load_function("resolve_kernel").unwrap();
    let put_f = module.load_function("spc_put_kernel").unwrap();
    let field_f = module.load_function("field_kernel").unwrap();
    let influx_f = module.load_function("influx_kernel").unwrap();
    let vact_f = module.load_function(&format!("vact_kernel{e}")).unwrap();
    let vops_f = module.load_function("vops_kernel").unwrap();
    let vmix_f = module.load_function("vmix_kernel").unwrap();
    let vmerge_f = module.load_function("vmerge_kernel").unwrap();
    // VESICLES: the warp computes large alignments (vact_kernel has no queue)
    let queue = !ves && queue.unwrap_or(runs.len() > 1);
    // known-species table entries per world (a power of two): 8 per cell, at least 64k
    let spsize = spsize.unwrap_or_else(|| (8 * gx * gy).next_power_of_two().max(1 << 16));
    let mut dev = Dev::new(&ctx, &runs, &cols, drain, stats, coop, bcache, queue, spsize, halt_test);
    // the species known at the start, as far as the tables hold them
    let start: Vec<(usize, u128, u32)> = runs.iter().enumerate().flat_map(|(w, r)| r.map.iter().map(move |(&k, &id)| (w, k, id))).collect();
    dev.spc_add(&start, false, &put_f);
    let mut cpu: Vec<World> = if check { runs.iter().map(cpu_world).collect() } else { Vec::new() };
    dev.stream.synchronize().unwrap();
    let nw = runs.len();
    let mols0: usize = runs.iter().map(|r| r.world.count()).sum();
    eprintln!(
        "smol-gpu: {} world(s) {gx}x{gy}, {ncol} colours (largest {}), {} molecules, {total} steps, drain at most every {drain}, alignments: {}; loaded in {:.2}s",
        nw, cols.iter().map(|c| c.len()).max().unwrap(), mols0, if queue { "queue" } else { "warp" }, t_load.elapsed().as_secs_f64()
    );
    let act_cfg = LaunchConfig { grid_dim: (((nw * dev.dw.maxcol as usize) as u32).div_ceil(ACT_BLOCK), 1, 1), block_dim: (ACT_BLOCK, 1, 1), shared_mem_bytes: 0 };
    // align: blocks of 512 threads looping over work items (see align_kernel)
    let align_cfg = LaunchConfig { grid_dim: (256, 1, 1), block_dim: (512, 1, 1), shared_mem_bytes: 0 };
    let replay_cfg = LaunchConfig { grid_dim: (64, 1, 1), block_dim: (128, 1, 1), shared_mem_bytes: 0 };
    let merge_cfg = LaunchConfig { grid_dim: (nw as u32, 1, 1), block_dim: (1024, 1, 1), shared_mem_bytes: 0 };
    // VESICLES: a thread per vesicle; deaths and divisions a block of 1024 per world (as merge)
    let nves = runs[0].cfg.vgridx * runs[0].cfg.vgridy;
    let vact_cfg = LaunchConfig { grid_dim: (((nw * nves) as u32).div_ceil(ACT_BLOCK).max(1), 1, 1), block_dim: (ACT_BLOCK, 1, 1), shared_mem_bytes: 0 };
    let vops_cfg = merge_cfg;
    let field_cfg = LaunchConfig { grid_dim: (dev.nblk as u32, nw as u32, 1), block_dim: (FB as u32, 1, 1), shared_mem_bytes: 0 };
    let (mut t_act, mut t_merge, mut t_drain, mut t_prep, mut t_out, mut t_field) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut pending: Option<Pending> = None;
    let t0 = Instant::now();
    for r in runs.iter_mut() {
        r.start = Instant::now();
    }
    let mut done = 0u64;
    // batches cut short by an early drain
    let mut early = 0u64;
    // rng state after each step of the batch, per world (to stop an extinct run where smol stops)
    let mut snaps: Vec<Vec<[u64; 4]>> = vec![Vec::new(); nw];
    while done < total {
        // up to the next step at which any running world writes something
        let next = runs.iter().filter(|r| r.extinct.is_none()).map(|r| to_next_output(&r.cfg, r.step)).min().unwrap();
        let d = (drain as u64).min(total - done).min(next) as usize;
        let mut keys = vec![0u64; d * nw];
        let mut order = vec![0u32; d * nw * ncol];
        // VESICLES: the shuffle's or migration's seed on V_SHUFFLE or V_MIGRATE steps; whether any
        // world shuffles, breaks or migrates at a step (V_BREAK draws nothing)
        let mut skeys = vec![0u64; if ves { d * nw } else { 0 }];
        let mut mix_at = vec![false; d];
        for (w, r) in runs.iter_mut().enumerate() {
            snaps[w].clear();
            for s in 0..d {
                let o = &mut order[(s * nw + w) * ncol..(s * nw + w + 1) * ncol];
                if r.extinct.is_some() {
                    // a stopped world is empty: nothing acts (its rng stays where smol stopped)
                    for (k, x) in o.iter_mut().enumerate() {
                        *x = k as u32;
                    }
                    continue;
                }
                // World::phased_sweep: the step key, then the colour order
                keys[s * nw + w] = r.rng.next_u64();
                let mut v: Vec<u32> = (0..ncol as u32).collect();
                for i in (1..ncol).rev() {
                    let j = r.rng.below(i + 1);
                    v.swap(i, j);
                }
                o.copy_from_slice(&v);
                let t = r.step + s as u64 + 1;
                let c = &r.cfg;
                // (V_MIGRATE_FRAC 0 draws no seed: its events choose nothing, and the run is
                // the run without migration)
                let mix = c.v_shuffle + c.v_break + c.v_migrate;
                if ves && mix > 0 && t % mix == 0 {
                    if c.v_shuffle > 0 || (c.v_migrate > 0 && c.v_migrate_frac > 0.0) {
                        skeys[s * nw + w] = r.rng.next_u64();
                    }
                    mix_at[s] = true;
                }
                snaps[w].push(r.rng.s);
            }
        }
        dev.stream.memcpy_htod(&keys, &mut dev.keys).unwrap();
        dev.stream.memcpy_htod(&order, &mut dev.order).unwrap();
        if ves {
            dev.stream.memcpy_htod(&skeys, &mut dev.skeys).unwrap();
        }
        for s in 0..d {
            let (sidx, dn) = (s as u32, (done + s as u64) as u32);
            if ves {
                // VESICLES (vesicles.cu): reactions, their merge, deaths and divisions, the
                // shuffle, break or migration, the second merge
                let ta = Instant::now();
                let mut b = dev.stream.launch_builder(&vact_f);
                b.arg(&dev.dw).arg(&sidx).arg(&dn);
                unsafe { b.launch(vact_cfg) }.unwrap();
                let p = 0u32;
                let mut b = dev.stream.launch_builder(&merge_f);
                b.arg(&dev.dw).arg(&sidx).arg(&dn).arg(&p);
                unsafe { b.launch(merge_cfg) }.unwrap();
                if dev.dw.vdebug != 0 {
                    let st = &mut dev.st1;
                    dev.stream.memcpy_dtod(&dev.st, st).unwrap();
                    let cl = &mut dev.cell1;
                    dev.stream.memcpy_dtod(&dev.cell, cl).unwrap();
                    if dev.vdchem {
                        let sb = &mut dev.strand1;
                        dev.stream.memcpy_dtod(&dev.strand, sb).unwrap();
                    }
                }
                if profile {
                    dev.stream.synchronize().unwrap();
                    t_act += ta.elapsed().as_secs_f64();
                }
                let tm = Instant::now();
                let mut b = dev.stream.launch_builder(&vops_f);
                b.arg(&dev.dw).arg(&sidx).arg(&dn);
                unsafe { b.launch(vops_cfg) }.unwrap();
                if mix_at[s] {
                    let mut b = dev.stream.launch_builder(&vmix_f);
                    b.arg(&dev.dw).arg(&sidx).arg(&dn);
                    unsafe { b.launch(merge_cfg) }.unwrap();
                }
                let mut b = dev.stream.launch_builder(&vmerge_f);
                b.arg(&dev.dw).arg(&sidx).arg(&dn);
                unsafe { b.launch(merge_cfg) }.unwrap();
                if profile {
                    dev.stream.synchronize().unwrap();
                    t_merge += tm.elapsed().as_secs_f64();
                }
                continue;
            }
            if dev.energy {
                // World::energy_influx, before the phases
                let ta = Instant::now();
                if dev.dw.e_diffuse > 0.0 {
                    let mut b = dev.stream.launch_builder(&influx_f);
                    b.arg(&dev.dw).arg(&sidx);
                    unsafe { b.launch(field_cfg) }.unwrap();
                }
                let mut b = dev.stream.launch_builder(&field_f);
                b.arg(&dev.dw).arg(&sidx);
                unsafe { b.launch(field_cfg) }.unwrap();
                if profile {
                    dev.stream.synchronize().unwrap();
                    t_field += ta.elapsed().as_secs_f64();
                }
            }
            for p in 0..ncol as u32 {
                let ta = Instant::now();
                // one world: only as many blocks as the phase's colour has cells
                let cfg = if nw == 1 {
                    let n = cols[order[s * ncol + p as usize] as usize].len() as u32;
                    LaunchConfig { grid_dim: (n.div_ceil(ACT_BLOCK), 1, 1), ..act_cfg }
                } else {
                    act_cfg
                };
                let mut b = dev.stream.launch_builder(&act_f);
                b.arg(&dev.dw).arg(&sidx).arg(&dn).arg(&p);
                unsafe { b.launch(cfg) }.unwrap();
                if queue {
                    for (f, cfg) in [(&align_f, align_cfg), (&replay_f, replay_cfg)] {
                        let mut b = dev.stream.launch_builder(f);
                        b.arg(&dev.dw).arg(&sidx).arg(&dn).arg(&p);
                        unsafe { b.launch(cfg) }.unwrap();
                    }
                }
                if profile {
                    dev.stream.synchronize().unwrap();
                    t_act += ta.elapsed().as_secs_f64();
                }
            }
            let tm = Instant::now();
            let p = 0u32;
            let mut b = dev.stream.launch_builder(&merge_f);
            b.arg(&dev.dw).arg(&sidx).arg(&dn).arg(&p);
            unsafe { b.launch(merge_cfg) }.unwrap();
            if profile {
                dev.stream.synchronize().unwrap();
                t_merge += tm.elapsed().as_secs_f64();
            }
        }
        // the previous batch's outputs, written while the GPU runs this one
        if let Some(p) = pending.take() {
            let to = Instant::now();
            write_outputs(&mut runs, p, dev.ncells, dev.nblk);
            t_out += to.elapsed().as_secs_f64();
        }
        let td = Instant::now();
        // the counters are needed for progress lines (they stop with a world) and energy.tsv
        // (a world can die out at any step, so every drain)
        let counters = dev.energy || ves || runs.iter().any(|r| r.extinct.is_none() && (r.step + d as u64) % 1000 == 0);
        let (ext, mut edata, ran) = dev.drain(&mut runs, &resolve_f, &put_f, counters, d);
        t_drain += td.elapsed().as_secs_f64();
        if ran < d {
            early += 1;
        }
        // which worlds reached a step with outputs (or died out) in this batch
        let mut due = vec![false; nw];
        for (w, r) in runs.iter_mut().enumerate() {
            if r.extinct.is_some() {
                // stopped before this batch: nothing of it is its
                edata[w] = None;
                continue;
            }
            if ext[w] != 0 {
                let e = ext[w] as u64;
                let k = (e - r.step - 1) as usize;
                r.rng.s = snaps[w][k];
                if let Some(ed) = &mut edata[w] {
                    ed.steps = k + 1;
                }
                r.step = e;
                r.extinct = Some(e);
                eprintln!("smol-gpu: {}: EXTINCT at step {e}", r.dir.display());
            } else {
                if ran < d {
                    // an early drain: the rng as after the last step that ran
                    r.rng.s = snaps[w][ran - 1];
                }
                r.step += ran as u64;
            }
            due[w] = true;
        }
        let tp = Instant::now();
        let mut p = prepare(&mut runs, &due, &mut dev, edata);
        t_prep += tp.elapsed().as_secs_f64();
        done += ran as u64;
        if !check {
            pending = Some(p);
        } else {
            // in step with the CPU world: the ledger, the comparison, then the outputs
            for (w, r) in runs.iter_mut().enumerate() {
                if let Some(e) = p.edata[w].take() {
                    ledger(r, &e, dev.nblk);
                }
            }
            let texts = dev.texts(&runs);
            let mut stepped = vec![false; nw];
            for (w, c) in cpu.iter_mut().enumerate() {
                if runs[w].extinct.is_some_and(|e| c.step >= e) {
                    continue;
                }
                c.step(&mut Nop);
                stepped[w] = true;
                let r = &runs[w];
                let fail = |what: &str, cpu_l: &str, gpu_l: &str| {
                    eprintln!("smol-gpu: CHECK FAILED: world {w} ({}), step {}, {what}", r.dir.display(), c.step);
                    eprintln!("  cpu: {}", &cpu_l[..cpu_l.len().min(400)]);
                    eprintln!("  gpu: {}", &gpu_l[..gpu_l.len().min(400)]);
                    std::process::exit(2);
                };
                let want = checkpoint_text(c, &r.cfg_text);
                if let Some((line, cpu_l, gpu_l)) = first_diff(&want, &texts[w]) {
                    fail(&format!("checkpoint line {line}"), &cpu_l, &gpu_l);
                }
                // the energy window's flows and the lives totals, bit for bit
                if r.cfg.cell_energy {
                    let (a, b) = (estats_text(&c.e_stats), estats_text(&r.e_stats));
                    if a != b {
                        fail("energy flows", &a, &b);
                    }
                    // and the ledger closes: total = start + influx - heat
                    let s = &r.e_stats;
                    let want = r.ledger0 + s.influx - (s.heat_decay + s.heat_lost + s.heat_lysis + s.heat_copy + s.heat_cap + s.heat_step);
                    let got = c.total_energy();
                    if (got - want).abs() > 1e-6 * r.ledger0.abs().max(1.0) {
                        fail("energy ledger", &format!("{want}"), &format!("{got}"));
                    }
                }
                if r.cfg.offspring_log {
                    let (a, b) = (lives_text(&c.lives), lives_text(&r.lives));
                    if a != b {
                        fail("lives totals", &a, &b);
                    }
                }
            }
            // the ledger's start for the next energy.tsv window (outputs close this one)
            for (w, r) in runs.iter_mut().enumerate() {
                if stepped[w] && energy_due(r, r.step) {
                    let s = &r.e_stats;
                    r.ledger0 += s.influx - (s.heat_decay + s.heat_lost + s.heat_lysis + s.heat_copy + s.heat_cap + s.heat_step);
                }
            }
            write_outputs(&mut runs, p, dev.ncells, dev.nblk);
            for (w, c) in cpu.iter_mut().enumerate() {
                if !stepped[w] {
                    continue;
                }
                // as the GPU run's outputs: SPECIESFORGET, the energy.tsv and lives.tsv windows
                let (cf, t) = (&runs[w].cfg, c.step);
                if cf.species_forget && t % cf.ckpt_every == 0 {
                    c.forget_species();
                }
                if cf.cell_energy && t % cf.copy_every == 0 {
                    c.e_stats = EnergyStats::default();
                }
                if t % cf.copy_every == 0 || t % cf.ckpt_every == 0 {
                    c.lives.clear();
                }
            }
            if done % 100 == 0 || done == total {
                eprintln!("smol-gpu: check: {done} steps identical");
            }
        }
        if runs.iter().all(|r| r.extinct.is_some()) {
            break;
        }
    }
    if let Some(p) = pending.take() {
        write_outputs(&mut runs, p, dev.ncells, dev.nblk);
    }
    dev.stream.synchronize().unwrap();
    let secs = t0.elapsed().as_secs_f64();
    // as smol after its loop: the copies and lives so far, then the final checkpoint
    let texts = dev.texts(&runs);
    let mut mols1 = 0;
    for (r, t) in runs.iter_mut().zip(&texts) {
        r.out.flush_copies(r.step).unwrap_or_else(|e| die(&format!("{}: {e}", r.dir.display())));
        r.out.flush_lives_of(r.step, &mut r.lives).unwrap_or_else(|e| die(&format!("{}: {e}", r.dir.display())));
        let f = forget_of(r);
        let name = checkpoint(r, t, f.as_deref());
        mols1 += t.lines().find(|l| l.starts_with("MOLS ")).and_then(|l| l[5..].parse::<usize>().ok()).unwrap_or(0);
        eprintln!("smol-gpu: wrote {}", r.dir.join(name).display());
    }
    let msteps = (mols0 + mols1) as f64 / 2.0 * done as f64;
    eprintln!(
        "smol-gpu: worlds\t{nw}\tsteps\t{done}\tseconds\t{secs:.3}\tsteps_per_s\t{:.1}\tmol_steps_per_s\t{:.4e}\tmols_start\t{mols0}\tmols_end\t{mols1}",
        done as f64 / secs, msteps / secs
    );
    if early > 0 {
        eprintln!("smol-gpu: early drains\t{early}\t(a per-drain log near full{})", if halt_test > 0 { ", or --test-early-drain" } else { "" });
    }
    if profile {
        eprintln!("smol-gpu: profile\tfield_s\t{t_field:.3}\tact_s\t{t_act:.3}\tmerge_s\t{t_merge:.3}\tdrain_s\t{t_drain:.3}\t(downloads\t{:.3}\tresolving\t{:.3})\tprepare_s\t{t_prep:.3}\toutputs_s\t{t_out:.3}", dev.t_dl, dev.t_host);
    }
    if let Some(st) = &dev.stats {
        let v = dev.stream.clone_dtoh(st).unwrap();
        let mut tot = [0u64; NSTATS];
        for w in 0..nw {
            for k in 0..NSTATS {
                tot[k] = if k == 10 || k == 11 { tot[k].max(v[w * NSTATS + k]) } else { tot[k] + v[w * NSTATS + k] };
            }
        }
        let names = ["actions", "encounters", "binds", "instr", "products", "ended", "pair_decays", "align_cells", "action_cycles", "align_cycles", "max_action_cycles", "max_align_cells", "search_aligns", "search_cells", "test_aligns", "test_cells", "bind_cache_hits"];
        let line: Vec<String> = names.iter().zip(tot).map(|(n, v)| format!("{n}\t{v}")).collect();
        eprintln!("smol-gpu: stats\t{}", line.join("\t"));
        eprintln!("smol-gpu: stats\tactions_per_phase_per_world\t{:.1}", tot[0] as f64 / (done as f64 * ncol as f64 * nw as f64));
    }
    // V_DEBUG: the partner-choice counts, and the end of each debug log
    if ves && runs[0].cfg.v_debug {
        let h = dev.stream.clone_dtoh(&dev.phist).unwrap();
        for (w, r) in runs.iter_mut().enumerate() {
            ves::partner_hist(&r.dir, &h[w * 4096..(w + 1) * 4096]).unwrap_or_else(|e| die(&format!("{}: {e}", r.dir.display())));
            if let Some(d) = r.vdebug.take() {
                d.finish().unwrap_or_else(|e| die(&format!("{}: {e}", r.dir.display())));
            }
        }
    }
    // the runs' Outputs close their gzip members when dropped (as smol's at exit)
    drop(runs);
}
