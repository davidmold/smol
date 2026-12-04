//! smol-gpu: PHASED on CUDA, a feasibility spike (docs/gpu_phased_spike.md).
//!
//! smol-gpu resume [OPTIONS] CKPT...   continue checkpoints (each in its own run directory)
//! smol-gpu run [OPTIONS] CONF...      start runs (each in the directory of its config)
//!
//! Options: --nsteps N (run to step N, as smol), --steps S (run S steps), --set KEY=VALUE (as
//! smol resume), --check (compare every step with the CPU PHASED world), --stats (counters),
//! --profile (time the kernels separately; adds a sync per kernel), --device D, --drain D (steps
//! between species-stream drains), --coop C (alignments of more than C cells use the whole warp),
//! --bcache N (binding cache entries, a power of two; 0 = none), --align queue|warp (large
//! alignments: queued and computed by thread blocks, or by the warp inside the act kernel;
//! default: warp for one world, queue for a batch).
//!
//! Several inputs run as one batch (same grid and chemistry). Each run's final checkpoint is
//! written to its directory, as `smol resume ... --set PHASED=1` would write it: species ids
//! come from species.tsv(.gz) in that directory, if present, as in smol. Only the classic
//! chemistry is supported (see `supported`); logging is off apart from the final checkpoint.

use cudarc::driver::{CudaContext, CudaSlice, CudaStream, DevicePtr, DeviceRepr, LaunchConfig, PushKernelArg};
use cudarc::nvrtc::Ptx;
use smol::config::Config;
use smol::output::{checkpoint_text, write_checkpoint};
use smol::rng::{Rng, Xoshiro};
use smol::world::{Bond, Observer, World};
use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

const MAXB: usize = 2048;
/// u32 words per Cell (see phased.cu)
const CW: usize = 17;
/// u64 words per Ev
const EW: usize = 10;
const NSTATS: usize = 17;
/// threads per block of the act kernel
const ACT_BLOCK: u32 = 128;
const HANDLE: u32 = 0x8000_0000;
const EMPTY: u8 = 0;
const FREE: u8 = 1;
const ACTIVE: u8 = 2;
const PASSIVE: u8 = 3;

fn die(msg: &str) -> ! {
    eprintln!("smol-gpu: {msg}");
    std::process::exit(1)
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

#[derive(Default)]
struct Rec(Vec<(u32, Vec<u8>)>);
impl Observer for Rec {
    fn new_species(&mut self, id: u32, _: u64, _: i64, _: i64, seq: &[u8]) {
        self.0.push((id, seq.to_vec()));
    }
    fn product(&mut self, _: u32, _: u32, _: u32, _: bool) {}
}

/// One run: its directory, config, the world as loaded, and the host's species state.
struct Run {
    dir: PathBuf,
    cfg: Config,
    cfg_text: String,
    /// checkpoint text (resume) or None (run)
    text: Option<String>,
    world: World,
    /// species known at the start: (id, sequence), as smol registers them
    known: Vec<(u32, Vec<u8>)>,
    // host species state: GPU key -> id, next id, ids of the stream's lookups so far
    map: HashMap<u128, u32>,
    next_species: u32,
    ids: Vec<u32>,
    rng: Xoshiro,
    step: u64,
    /// step at which the world died out (the run stops there, as smol's does)
    extinct: Option<u64>,
}

fn read_gz(path: &Path) -> String {
    let f = std::fs::File::open(path).unwrap_or_else(|e| die(&format!("{}: {e}", path.display())));
    let mut t = String::new();
    flate2::read::GzDecoder::new(f).read_to_string(&mut t).unwrap_or_else(|e| die(&format!("{}: {e}", path.display())));
    t
}

/// species.tsv(.gz) in `dir`: ids below next_species, as smol resume reads them.
fn read_species(dir: &Path, next_species: u32) -> Vec<(u32, Vec<u8>)> {
    use std::io::BufRead;
    let mut out = Vec::new();
    let mut readers: Vec<Box<dyn BufRead>> = Vec::new();
    if let Ok(f) = std::fs::File::open(dir.join("species.tsv")) {
        readers.push(Box::new(std::io::BufReader::new(f)));
    }
    if let Ok(f) = std::fs::File::open(dir.join("species.tsv.gz")) {
        readers.push(Box::new(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(f))));
    }
    for r in readers {
        for l in r.lines() {
            let Ok(l) = l else { break };
            let p: Vec<&str> = l.split('\t').collect();
            if p.len() >= 5 {
                if let Ok(id) = p[0].parse::<u32>() {
                    if id < next_species {
                        out.push((id, p[4].as_bytes().to_vec()));
                    }
                }
            }
        }
    }
    out
}

fn load(path: &Path, resume: bool, sets: &[String]) -> Run {
    let dir = path.parent().map(|d| if d.as_os_str().is_empty() { Path::new(".") } else { d }).unwrap_or(Path::new(".")).to_path_buf();
    if resume {
        let text = read_gz(path);
        let lines: Vec<&str> = text.lines().collect();
        let ci = lines.iter().position(|l| l.starts_with("CONFIG ")).unwrap_or_else(|| die("no CONFIG in checkpoint"));
        let n: usize = lines[ci][7..].trim().parse().unwrap();
        let mut cfg_text = lines[ci + 1..ci + 1 + n].join("\n");
        for kv in sets {
            let (k, v) = kv.split_once('=').unwrap_or_else(|| die("--set needs KEY=VALUE"));
            cfg_text = format!("{cfg_text}\n{k} {v}");
        }
        let cfg = Config::parse(&cfg_text).unwrap_or_else(|e| die(&e));
        let world = World::restore(&cfg, &text).unwrap_or_else(|e| die(&format!("{}: {e}", path.display())));
        let known = read_species(&dir, world.next_species);
        let mut r = Run { dir, cfg, cfg_text, text: Some(text), rng: world.rng.clone(), step: world.step, next_species: world.next_species, world, known, map: HashMap::new(), ids: Vec::new(), extinct: None };
        for (id, seq) in &r.known {
            r.map.insert(gpu_key(seq), *id);
        }
        r
    } else {
        if !sets.is_empty() {
            die("--set is for resume");
        }
        let cfg_text = std::fs::read_to_string(path).unwrap_or_else(|e| die(&format!("{}: {e}", path.display())));
        let cfg = Config::parse(&cfg_text).unwrap_or_else(|e| die(&e));
        let mut rec = Rec::default();
        let world = World::new(&cfg, &mut rec).unwrap_or_else(|e| die(&e));
        let mut r = Run { dir, cfg, cfg_text, text: None, rng: world.rng.clone(), step: world.step, next_species: world.next_species, world, known: rec.0, map: HashMap::new(), ids: Vec::new(), extinct: None };
        for (id, seq) in &r.known {
            r.map.insert(gpu_key(seq), *id);
        }
        r
    }
}

/// A fresh CPU world in the same state as the run's start (for --check), with THREADS 1.
fn cpu_world(r: &Run) -> World {
    let mut cfg = r.cfg.clone();
    cfg.threads = 1;
    match &r.text {
        Some(t) => {
            let mut w = World::restore(&cfg, t).unwrap();
            for (id, seq) in &r.known {
                w.known_species(*id, seq);
            }
            w.forget_cutoff = w.next_species;
            w
        }
        None => World::new(&cfg, &mut Nop).unwrap(),
    }
}

/// The options the spike implements: the classic chemistry under PHASED 1.
fn supported(c: &Config) -> Result<(), String> {
    let off = [
        (!c.phased, "PHASED 0 (the GPU runs PHASED 1 only; add --set PHASED=1)"),
        (c.cell_energy, "CELL_ENERGY"),
        (c.lysis_mode > 0, "LYSIS"),
        (c.e_step != 0.0 && c.cell_energy, "E_STEP"),
        (c.parasite_free != 0, "PARASITEFREE"),
        (c.strandcopy, "STRANDCOPY"),
        (c.translate, "TRANSLATE"),
        (c.decay_chem > 0.0, "DECAY_CHEM"),
        (c.decay_independent, "DECAY_INDEPENDENT"),
        (!(c.rate_min >= 1.0 && c.rate_max >= 1.0), "RATE_MIN/RATE_MAX other than 1"),
        (c.compat_partner, "COMPAT_PARTNER"),
        (c.encounter_turn, "ENCOUNTER_TURN"),
        (c.compat_deletion, "COMPAT_DELETION"),
        (c.qsearch, "QSEARCH"),
        (c.bindlen != 0, "BINDLEN"),
        (c.bind_t != 0.0, "BIND_T"),
        (c.offspring_log, "OFFSPRINGLOG"),
        (c.disturb_every > 0, "DISTURB"),
        (c.damage > 0.0, "DAMAGE"),
        (c.species_forget, "SPECIESFORGET"),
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
    evlist: u64,
    evsorted: u64,
    evcount: u64,
    evoff: u64,
    ops: u64,
    freel: u64,
    nfree: u64,
    nslots: u64,
    stream: u64,
    nstream: u64,
    sbase: u64,
    scr: u64,
    unused1: u64,
    unused2: u64,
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
    mutate: f32,
    coop: u32,
    decay: f64,
    req: u64,
    res: u64,
    nreq: u64,
}
unsafe impl DeviceRepr for DevWorld {}

struct Dev {
    bcache: CudaSlice<u32>,
    bcount: CudaSlice<u32>,
    bcache_size: usize,
    stream: Arc<CudaStream>,
    st: CudaSlice<u8>,
    turn: CudaSlice<u32>,
    cell: CudaSlice<u32>,
    strand: CudaSlice<u8>,
    freel: CudaSlice<u32>,
    nfree: CudaSlice<u32>,
    nslots: CudaSlice<u32>,
    stream_buf: CudaSlice<u64>,
    nstream: CudaSlice<u32>,
    sbase: CudaSlice<u32>,
    keys: CudaSlice<u64>,
    order: CudaSlice<u32>,
    extinct: CudaSlice<u32>,
    err: CudaSlice<u32>,
    stats: Option<CudaSlice<u64>>,
    /// everything else the kernels use, kept alive here
    _keep: Vec<Box<dyn std::any::Any>>,
    dw: DevWorld,
    nw: usize,
    ncells: usize,
    fcap: usize,
    scap: usize,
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
    };
    for (w, r) in runs.iter().enumerate() {
        let wd = &r.world;
        let gx = wd.gx();
        let base = w * ncells;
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
            match &m.bond {
                Bond::Free => im.st[g] = FREE,
                Bond::Passive { partner } => {
                    im.st[g] = PASSIVE;
                    c[4] = cell_of(*partner) as u32;
                }
                Bond::Active { partner, ptr, sp_act, sp_pas, p0, copied, .. } => {
                    im.st[g] = ACTIVE;
                    let side = (0..4).fold(0u32, |a, k| a | (ptr.side[k] as u32) << k);
                    c[3] = 1 | side << 8;
                    c[4] = cell_of(*partner) as u32;
                    for k in 0..4 {
                        c[5 + 2 * k] = ptr.pos[k][0];
                        c[6 + 2 * k] = ptr.pos[k][1];
                    }
                    assert!(*sp_act < HANDLE && *sp_pas < HANDLE);
                    c[13] = *sp_act;
                    c[14] = *sp_pas;
                    c[15] = p0.to_bits();
                    c[16] = *copied;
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

impl Dev {
    fn new(ctx: &Arc<CudaContext>, runs: &[Run], cols: &[Vec<u32>], drain: usize, stats: bool, coop: u32, bcache_size: usize, queue: bool) -> Dev {
        assert!(bcache_size == 0 || bcache_size.is_power_of_two());
        let stream = ctx.new_stream().unwrap();
        let s = &stream;
        let c0 = &runs[0].cfg;
        let (gx, gy) = (c0.gridx, c0.gridy);
        let ncells = gx * gy;
        let nw = runs.len();
        let ncol = cols.len();
        let maxcol = cols.iter().map(|c| c.len()).max().unwrap();
        let fcap = runs.iter().map(|r| r.world.mols().len()).max().unwrap().max(ncells);
        // room for 0.1 lookups per cell per step between drains (seen: about 0.003; an
        // overflow stops the run with an error)
        let scap = (ncells * drain / 10).max(65536);
        let nthreads = nw * maxcol;
        let im = image(runs, ncells, fcap);
        let up = |v: &[u8]| s.clone_htod(v).unwrap();
        let st = up(&im.st);
        let turn = s.clone_htod(&im.turn).unwrap();
        let cell = s.clone_htod(&im.cell).unwrap();
        let strand = up(&im.strand);
        let freel = s.clone_htod(&im.freel).unwrap();
        let nfree = s.clone_htod(&im.nfree).unwrap();
        let nslots = s.clone_htod(&im.nslots).unwrap();
        let stream_buf = s.alloc_zeros::<u64>(nw * scap * 2).unwrap();
        let nstream = s.alloc_zeros::<u32>(nw).unwrap();
        let sbase = s.alloc_zeros::<u32>(nw).unwrap();
        let ev = s.alloc_zeros::<u64>(ncol * nthreads * EW).unwrap();
        let evlist = s.alloc_zeros::<u32>(ncol * nthreads).unwrap();
        let evsorted = s.alloc_zeros::<u32>(nw * ncells).unwrap();
        let evcount = s.alloc_zeros::<u32>(ncol * nw).unwrap();
        let evoff = s.alloc_zeros::<u64>(nw * ncells).unwrap();
        let ops = s.alloc_zeros::<u32>(3 * nw * ncells).unwrap();
        assert!(ncol <= 64 && nw * ncells < 1 << 30, "grid too large for the merge kernel");
        // alignment rows: MAXB + 1 entries of 12 bytes per thread, for every thread launched
        // (lanes past the last anchor help with the warp's alignments too)
        let scr = s.alloc_zeros::<u32>(3 * (MAXB + 1) * nthreads.next_multiple_of(ACT_BLOCK as usize)).unwrap();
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
        let extinct = s.alloc_zeros::<u32>(nw).unwrap();
        let tab = smol::symbols::Table::new();
        let score: Vec<f32> = tab.score.iter().flatten().copied().collect();
        let score = s.clone_htod(&score).unwrap();
        let index: Vec<u8> = tab.index.iter().map(|&i| i as u8).collect();
        let index = up(&index);
        let err = s.alloc_zeros::<u32>(nw).unwrap();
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
        // binding cache: 12 u32 words (48 bytes, struct BC) per entry
        let bcache = s.alloc_zeros::<u32>(12 * bcache_size.max(1)).unwrap();
        let bcount = s.alloc_zeros::<u32>(1).unwrap();
        // queued large alignments (queue mode): at most one per thread per phase; Req is 32 bytes,
        // Al 24
        // three queues (by alignment width; see qclass in phased.cu)
        let req = s.alloc_zeros::<u64>(3 * 4 * nthreads).unwrap();
        let res = s.alloc_zeros::<u32>(3 * 6 * nthreads).unwrap();
        let nreq = s.alloc_zeros::<u32>(3 * ncol).unwrap();
        let dw = DevWorld {
            st: ptr(&st, s),
            turn: ptr(&turn, s),
            cell: ptr(&cell, s),
            strand: ptr(&strand, s),
            ev: ptr(&ev, s),
            evlist: ptr(&evlist, s),
            evsorted: ptr(&evsorted, s),
            evcount: ptr(&evcount, s),
            evoff: ptr(&evoff, s),
            ops: ptr(&ops, s),
            freel: ptr(&freel, s),
            nfree: ptr(&nfree, s),
            nslots: ptr(&nslots, s),
            stream: ptr(&stream_buf, s),
            nstream: ptr(&nstream, s),
            sbase: ptr(&sbase, s),
            scr: ptr(&scr, s),
            unused1: 0,
            unused2: 0,
            keys: ptr(&keys, s),
            order: ptr(&order, s),
            colcells: ptr(&colcells, s),
            colstart: ptr(&colstart, s),
            collen: ptr(&collen, s),
            step0: ptr(&step0, s),
            extinct: ptr(&extinct, s),
            score: ptr(&score, s),
            index: ptr(&index, s),
            err: ptr(&err, s),
            stats: stats.as_ref().map_or(0, |v| ptr(v, s)),
            skey: ptr(&skey, s),
            bcache: ptr(&bcache, s),
            bcount: ptr(&bcount, s),
            bmask: if bcache_size > 0 { bcache_size as u32 - 1 } else { 0 },
            queue: queue as u32,
            gx: gx as u32,
            gy: gy as u32,
            ncells: ncells as u32,
            nworlds: nw as u32,
            maxcol: maxcol as u32,
            ncol: ncol as u32,
            maxl: c0.maxl as u32,
            fcap: fcap as u32,
            scap: scap as u32,
            nthreads: nthreads as u32,
            mutate: c0.mutate,
            coop,
            decay: c0.decay,
            req: ptr(&req, s),
            res: ptr(&res, s),
            nreq: ptr(&nreq, s),
        };
        let keep: Vec<Box<dyn std::any::Any>> = vec![
            Box::new(ev), Box::new(evlist), Box::new(evsorted), Box::new(evcount), Box::new(evoff), Box::new(ops), Box::new(scr),
            Box::new(colcells), Box::new(colstart), Box::new(collen), Box::new(step0), Box::new(score), Box::new(index), Box::new(skey), Box::new(req), Box::new(res), Box::new(nreq),
        ];
        Dev { bcache, bcount, bcache_size, stream, st, turn, cell, strand, freel, nfree, nslots, stream_buf, nstream, sbase, keys, order, extinct, err, stats, _keep: keep, dw, nw, ncells, fcap, scap }
    }

    /// Copy the species stream back, assign ids in order (World::species_of_keyed), reset it.
    fn drain(&mut self, runs: &mut [Run]) {
        let s = self.stream.clone();
        let s = &s;
        let err = s.clone_dtoh(&self.err).unwrap();
        let ns = s.clone_dtoh(&self.nstream).unwrap();
        for (w, &e) in err.iter().enumerate() {
            if e != 0 {
                die(&format!("world {w}: device error flags {e:#x} (1: species stream overflow, lower --drain; 2: replay mismatch)"));
            }
        }
        let n = ns.iter().copied().max().unwrap_or(0) as usize;
        if n == 0 {
            self.trim_bcache();
            return;
        }
        for (w, r) in runs.iter_mut().enumerate() {
            let k = ns[w] as usize;
            if k == 0 {
                continue;
            }
            let v = s.clone_dtoh(&self.stream_buf.slice(w * self.scap * 2..w * self.scap * 2 + 2 * k)).unwrap();
            for e in v.chunks(2) {
                let key = ((e[1] as u128) << 64) | e[0] as u128;
                let next = &mut r.next_species;
                let id = *r.map.entry(key).or_insert_with(|| {
                    let id = *next;
                    *next += 1;
                    id
                });
                r.ids.push(id);
            }
            assert!(r.ids.len() < HANDLE as usize, "species stream index overflow");
        }
        let zero = vec![0u32; self.nw];
        s.memcpy_htod(&zero, &mut self.nstream).unwrap();
        self.trim_bcache();
        let base: Vec<u32> = runs.iter().map(|r| r.ids.len() as u32).collect();
        s.memcpy_htod(&base, &mut self.sbase).unwrap();
    }

    /// Empty the binding cache when it is half full (as World empties its cache at 2M entries).
    fn trim_bcache(&mut self) {
        let s = &self.stream;
        let n = s.clone_dtoh(&self.bcount).unwrap()[0] as usize;
        if self.bcache_size > 0 && 2 * n > self.bcache_size {
            s.memset_zeros(&mut self.bcache).unwrap();
            s.memset_zeros(&mut self.bcount).unwrap();
        }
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
        let n = self.ncells;
        let mut out = Vec::new();
        for (w, r) in runs.iter().enumerate() {
            let gx = r.cfg.gridx;
            let sp = |h: u32| if h & HANDLE != 0 { r.ids[(h & !HANDLE) as usize] } else { h };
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
                        let p0 = f32::from_bits(cw[15]);
                        format!(
                            "A {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {p0:e} {}",
                            slot_of(cw[4]), sp(cw[13]), sp(cw[14]),
                            cw[5], cw[6], cw[7], cw[8], cw[9], cw[10], cw[11], cw[12],
                            side & 1, (side >> 1) & 1, (side >> 2) & 1, (side >> 3) & 1, cw[16]
                        )
                    }
                    x => panic!("bad cell state {x}"),
                };
                writeln!(t, "{i} {} {} {} {seq} {bond}", c % gx, c / gx, sp(cw[1])).unwrap();
            }
            out.push(t);
        }
        out
    }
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

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let usage = "usage: smol-gpu resume|run [--nsteps N | --steps S] [--set K=V]... [--check] [--stats] [--profile] [--device D] [--drain D] INPUT...";
    let resume = match args.get(1).map(String::as_str) {
        Some("resume") => true,
        Some("run") => false,
        _ => die(usage),
    };
    let (mut nsteps, mut steps, mut sets, mut inputs) = (None::<u64>, None::<u64>, Vec::new(), Vec::new());
    let (mut check, mut stats, mut profile, mut device, mut drain) = (false, false, false, 0usize, 0usize);
    // alignments of more DP cells than this are computed by a whole warp
    let mut coop = 64u32;
    // binding cache entries (a power of two; 0: no cache)
    let mut bcache = 1usize << 21;
    // large alignments: queued and done by a block each (true), or by the warp in the act kernel;
    // default (measured on aida): the warp for one world, the queue for a batch
    let mut queue: Option<bool> = None;
    let mut i = 2;
    let val = |i: usize| -> &str { args.get(i + 1).map(String::as_str).unwrap_or_else(|| die(usage)) };
    while i < args.len() {
        match args[i].as_str() {
            "--nsteps" => nsteps = Some(val(i).parse().unwrap_or_else(|_| die("bad --nsteps"))),
            "--steps" => steps = Some(val(i).parse().unwrap_or_else(|_| die("bad --steps"))),
            "--set" => sets.push(val(i).to_string()),
            "--device" => device = val(i).parse().unwrap_or_else(|_| die("bad --device")),
            "--drain" => drain = val(i).parse().unwrap_or_else(|_| die("bad --drain")),
            "--coop" => coop = val(i).parse().unwrap_or_else(|_| die("bad --coop")),
            "--bcache" => bcache = val(i).parse().unwrap_or_else(|_| die("bad --bcache")),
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
    let t_load = Instant::now();
    let mut runs: Vec<Run> = inputs.iter().map(|p| load(p, resume, &sets)).collect();
    for (r, p) in runs.iter().zip(&inputs) {
        supported(&r.cfg).unwrap_or_else(|e| die(&format!("{}: {e}", p.display())));
        let c0 = &runs[0].cfg;
        let c = &r.cfg;
        if (c.gridx, c.gridy, c.maxl, c.mutate.to_bits(), c.decay.to_bits()) != (c0.gridx, c0.gridy, c0.maxl, c0.mutate.to_bits(), c0.decay.to_bits()) {
            die(&format!("{}: a batch needs the same GRIDX, GRIDY, MAXLEN, MUTATE and DECAY", p.display()));
        }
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
    let cols = colouring(gx, gy);
    let ncol = cols.len();
    if drain == 0 {
        drain = 100;
    }
    if check {
        drain = 1;
    }
    let ctx = CudaContext::new(device).unwrap_or_else(|e| die(&format!("device {device}: {e:?}")));
    // SMOL_GPU_PTX: load the kernels from this file instead (timing experiments)
    let ptx = match std::env::var("SMOL_GPU_PTX") {
        Ok(f) => Ptx::from_src(std::fs::read_to_string(&f).unwrap_or_else(|e| die(&format!("{f}: {e}")))),
        Err(_) => Ptx::from_src(include_str!(concat!(env!("OUT_DIR"), "/phased.ptx"))),
    };
    let module = ctx.load_module(ptx).unwrap();
    let act_f = module.load_function("act_kernel").unwrap();
    let merge_f = module.load_function("merge_kernel").unwrap();
    let align_f = module.load_function("align_kernel").unwrap();
    let replay_f = module.load_function("replay_kernel").unwrap();
    let queue = queue.unwrap_or(runs.len() > 1);
    let mut dev = Dev::new(&ctx, &runs, &cols, drain, stats, coop, bcache, queue);
    let mut cpu: Vec<World> = if check { runs.iter().map(cpu_world).collect() } else { Vec::new() };
    dev.stream.synchronize().unwrap();
    let nw = runs.len();
    let mols0: usize = runs.iter().map(|r| r.world.count()).sum();
    eprintln!(
        "smol-gpu: {} world(s) {gx}x{gy}, {ncol} colours (largest {}), {} molecules, {total} steps, drain every {drain}, alignments: {}; loaded in {:.2}s",
        nw, cols.iter().map(|c| c.len()).max().unwrap(), mols0, if queue { "queue" } else { "warp" }, t_load.elapsed().as_secs_f64()
    );
    let act_cfg = LaunchConfig { grid_dim: (((nw * dev.dw.maxcol as usize) as u32).div_ceil(ACT_BLOCK), 1, 1), block_dim: (ACT_BLOCK, 1, 1), shared_mem_bytes: 0 };
    // align: blocks of 512 threads looping over work items (see align_kernel)
    let align_cfg = LaunchConfig { grid_dim: (256, 1, 1), block_dim: (512, 1, 1), shared_mem_bytes: 0 };
    let replay_cfg = LaunchConfig { grid_dim: (64, 1, 1), block_dim: (128, 1, 1), shared_mem_bytes: 0 };
    let merge_cfg = LaunchConfig { grid_dim: (nw as u32, 1, 1), block_dim: (1024, 1, 1), shared_mem_bytes: 0 };
    let (mut t_act, mut t_merge, mut t_drain) = (0.0f64, 0.0f64, 0.0f64);
    let t0 = Instant::now();
    let mut done = 0u64;
    // rng state after each step of the batch, per world (to stop an extinct run where smol stops)
    let mut snaps: Vec<Vec<[u64; 4]>> = vec![Vec::new(); nw];
    while done < total {
        let d = (drain as u64).min(total - done) as usize;
        let mut keys = vec![0u64; d * nw];
        let mut order = vec![0u32; d * nw * ncol];
        for (w, r) in runs.iter_mut().enumerate() {
            snaps[w].clear();
            for s in 0..d {
                // World::phased_sweep: the step key, then the colour order
                keys[s * nw + w] = r.rng.next_u64();
                let mut o: Vec<u32> = (0..ncol as u32).collect();
                for i in (1..ncol).rev() {
                    let j = r.rng.below(i + 1);
                    o.swap(i, j);
                }
                order[(s * nw + w) * ncol..(s * nw + w + 1) * ncol].copy_from_slice(&o);
                snaps[w].push(r.rng.s);
            }
        }
        dev.stream.memcpy_htod(&keys, &mut dev.keys).unwrap();
        dev.stream.memcpy_htod(&order, &mut dev.order).unwrap();
        for s in 0..d {
            let (sidx, dn) = (s as u32, (done + s as u64) as u32);
            for p in 0..ncol as u32 {
                let ta = Instant::now();
                let mut b = dev.stream.launch_builder(&act_f);
                b.arg(&dev.dw).arg(&sidx).arg(&dn).arg(&p);
                unsafe { b.launch(act_cfg) }.unwrap();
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
        let td = Instant::now();
        dev.drain(&mut runs);
        let ext = dev.stream.clone_dtoh(&dev.extinct).unwrap();
        t_drain += td.elapsed().as_secs_f64();
        for (w, r) in runs.iter_mut().enumerate() {
            if r.extinct.is_some() {
                continue;
            }
            if ext[w] != 0 {
                let e = ext[w] as u64;
                let k = (e - r.step - 1) as usize;
                r.rng.s = snaps[w][k];
                r.step = e;
                r.extinct = Some(e);
                eprintln!("smol-gpu: {}: EXTINCT at step {e}", r.dir.display());
            } else {
                r.step += d as u64;
            }
        }
        done += d as u64;
        if check {
            let texts = dev.texts(&runs);
            for (w, c) in cpu.iter_mut().enumerate() {
                if runs[w].extinct.is_some_and(|e| c.step >= e) {
                    continue;
                }
                c.step(&mut Nop);
                let want = checkpoint_text(c, &runs[w].cfg_text);
                if let Some((line, cpu_l, gpu_l)) = first_diff(&want, &texts[w]) {
                    eprintln!("smol-gpu: CHECK FAILED: world {w} ({}), step {}, checkpoint line {line}", runs[w].dir.display(), c.step);
                    eprintln!("  cpu: {}", &cpu_l[..cpu_l.len().min(400)]);
                    eprintln!("  gpu: {}", &gpu_l[..gpu_l.len().min(400)]);
                    std::process::exit(2);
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
    dev.stream.synchronize().unwrap();
    let secs = t0.elapsed().as_secs_f64();
    // write the checkpoints: GPU state -> text -> World::restore (validates) -> write_checkpoint
    let texts = dev.texts(&runs);
    let mut mols1 = 0;
    for (r, t) in runs.iter().zip(&texts) {
        let w = World::restore(&r.cfg, t).unwrap_or_else(|e| die(&format!("{}: GPU state does not restore: {e}", r.dir.display())));
        if checkpoint_text(&w, &r.cfg_text) != *t {
            die(&format!("{}: GPU checkpoint text does not round-trip", r.dir.display()));
        }
        mols1 += w.count();
        let name = write_checkpoint(&r.dir, &w, &r.cfg_text).unwrap_or_else(|e| die(&e.to_string()));
        eprintln!("smol-gpu: wrote {}", r.dir.join(name).display());
    }
    let msteps = (mols0 + mols1) as f64 / 2.0 * done as f64;
    println!(
        "worlds\t{nw}\tsteps\t{done}\tseconds\t{secs:.3}\tsteps_per_s\t{:.1}\tmol_steps_per_s\t{:.4e}\tmols_start\t{mols0}\tmols_end\t{mols1}",
        done as f64 / secs, msteps / secs
    );
    if profile {
        println!("profile\tact_s\t{t_act:.3}\tmerge_s\t{t_merge:.3}\tdrain_s\t{t_drain:.3}");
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
        println!("stats\t{}", line.join("\t"));
        println!("stats\tactions_per_phase_per_world\t{:.1}", tot[0] as f64 / (done as f64 * ncol as f64 * nw as f64));
    }
}
