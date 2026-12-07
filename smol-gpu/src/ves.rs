//! VESICLES (docs/b2_vesicles.md) on the host: the world's layout, its seeding, and the outputs
//! only a vesicle world has (vesicles.tsv, vesmembers.tsv.gz, the per-vesicle grid.snap frame,
//! the V_DEBUG logs). The kernels are in kernels/vesicles.cu.
//!
//! Layout: vesicle v = y * VGRIDX + x holds V_CAP sub-slots; its molecule k sits on cell
//! v * V_CAP + k of the device's world. For the host (smol's World: checkpoints, species,
//! popdy) the cells are a (VGRIDX * V_CAP) x VGRIDY grid: molecule k of vesicle (x, y) is at
//! (x * V_CAP + k, y), so a checkpoint's molecule lines carry each molecule's vesicle, and the
//! vesicle grid is the set of vesicles that hold a molecule (a vesicle with none is gone).

use flate2::write::GzEncoder;
use flate2::Compression;
use smol::config::Config;
use std::io::Write;
use std::path::Path;

/// The config of the World a vesicle world is stored as (see the module doc): the cell grid,
/// PHASED off (bound molecules are in one vesicle, not neighbouring cells), and the seeds.
pub fn world_cfg(c: &Config) -> Config {
    let mut w = c.clone();
    w.gridx = c.vgridx * c.v_cap;
    w.gridy = c.vgridy;
    w.phased = false;
    w.threads = 1;
    w.agents = seeds(c);
    w
}

/// V_SEED vesicles in a block at the centre of the vesicle grid (as square as the grid allows,
/// filled row by row), each with V_SEED_N molecules in its first sub-slots: the AGENT sequences
/// in turn (one AGENT: all of them the same).
fn seeds(c: &Config) -> Vec<(Vec<u8>, usize, usize)> {
    let n = c.v_seed;
    let mut bw = ((n as f64).sqrt().ceil() as usize).clamp(1, c.vgridx);
    let mut bh = n.div_ceil(bw);
    if bh > c.vgridy {
        bh = c.vgridy;
        bw = n.div_ceil(bh);
    }
    let (x0, y0) = ((c.vgridx - bw) / 2, (c.vgridy - bh) / 2);
    let mut out = Vec::new();
    for i in 0..n {
        let (x, y) = (x0 + i % bw, y0 + i / bw);
        for k in 0..c.v_seed_n {
            out.push((c.agent_seqs[k % c.agent_seqs.len()].clone(), x * c.v_cap + k, y));
        }
    }
    out
}

/// The vesicles.tsv window's counters (device counters C_VDIV .. C_VSKIP).
#[derive(Default, Clone, Debug)]
pub struct VStats {
    pub divisions: u64,
    pub deaths: u64,
    pub overwrites: u64,
    pub lost: u64,
    pub shuffles: u64,
    pub breaks: u64,
    pub migrations: u64,
    pub swaps: u64,
    pub skips: u64,
}

/// A grid.snap / live frame of the vesicle grid from its cells' (species, bound) (None: empty),
/// cell v * vcap + k: per vesicle its commonest species (ties to the lower id), with bit 31 set
/// when any of its molecules is bound; 0 for an empty slot.
pub fn frame(cells: &[Option<(u32, bool)>], vcap: usize) -> Vec<u32> {
    cells
        .chunks(vcap)
        .map(|ms| {
            let mut sp: Vec<u32> = ms.iter().flatten().map(|m| m.0).collect();
            if sp.is_empty() {
                return 0;
            }
            sp.sort_unstable();
            let (mut best, mut bn, mut i) = (0u32, 0usize, 0usize);
            while i < sp.len() {
                let j = sp[i..].iter().position(|&s| s != sp[i]).map_or(sp.len(), |p| i + p);
                if j - i > bn {
                    (best, bn) = (sp[i], j - i);
                }
                i = j;
            }
            best | if ms.iter().flatten().any(|m| m.1) { 0x8000_0000 } else { 0 }
        })
        .collect()
}

/// One vesicles.tsv row (header first when the file is new): step, occupied vesicles, molecules,
/// the window's divisions, random deaths, overwrites, products lost to a full vesicle and
/// shuffles, then the mean, median and maximum molecules per occupied vesicle; with `mix`
/// (V_BREAK or V_MIGRATE on) then the window's breaks, migration events, swaps and skips (the
/// columns are only there with those switches, so other runs' files are as before).
///
/// B2b V_DECAY_CHEM (`wv`: the occupied vesicles' weights at the last death roll): then the mean,
/// 10th and 90th percentile of those weights (sorted, the values at index floor(0.1 (n - 1)) and
/// floor(0.9 (n - 1))).
pub fn row(dir: &Path, t: u64, counts: &[u32], st: &VStats, mix: bool, wv: Option<&[f64]>) -> std::io::Result<()> {
    let head = !dir.join("vesicles.tsv").exists();
    let mut f = std::io::BufWriter::new(std::fs::OpenOptions::new().create(true).append(true).open(dir.join("vesicles.tsv"))?);
    if head {
        let more = if mix { "\tbreaks\tmigrations\tswaps\tskips" } else { "" };
        let chem = if wv.is_some() { "\tw_mean\tw_p10\tw_p90" } else { "" };
        writeln!(f, "step\toccupied\tmolecules\tdivisions\tdeaths\toverwrites\tlost\tshuffles\tmean\tmedian\tmax{more}{chem}")?;
    }
    let mut occ: Vec<u32> = counts.iter().copied().filter(|&n| n > 0).collect();
    occ.sort_unstable();
    let n = occ.len();
    let mols: u64 = occ.iter().map(|&x| x as u64).sum();
    let mean = if n > 0 { mols as f64 / n as f64 } else { 0.0 };
    let median = match n {
        0 => 0.0,
        _ if n % 2 == 1 => occ[n / 2] as f64,
        _ => (occ[n / 2 - 1] + occ[n / 2]) as f64 / 2.0,
    };
    write!(
        f,
        "{t}\t{n}\t{mols}\t{}\t{}\t{}\t{}\t{}\t{mean:.3}\t{median:.1}\t{}",
        st.divisions, st.deaths, st.overwrites, st.lost, st.shuffles, occ.last().copied().unwrap_or(0)
    )?;
    if mix {
        write!(f, "\t{}\t{}\t{}\t{}", st.breaks, st.migrations, st.swaps, st.skips)?;
    }
    if let Some(wv) = wv {
        let mut s: Vec<f64> = wv.to_vec();
        s.sort_by(|a, b| a.total_cmp(b));
        if s.is_empty() {
            write!(f, "\t0\t0\t0")?;
        } else {
            let n = s.len();
            let mean = s.iter().sum::<f64>() / n as f64;
            write!(f, "\t{mean:.6}\t{:.6}\t{:.6}", s[(n - 1) / 10], s[9 * (n - 1) / 10])?;
        }
    }
    writeln!(f)?;
    f.flush()
}

/// vesmembers.tsv.gz, one gzip member per call: per occupied vesicle, step, index, x, y and its
/// molecules' species ids in sub-slot order (comma-separated). `sp`: per cell, Some(species).
pub fn members(dir: &Path, t: u64, vgx: usize, vcap: usize, sp: &[Option<u32>]) -> std::io::Result<()> {
    let f = std::fs::OpenOptions::new().create(true).append(true).open(dir.join("vesmembers.tsv.gz"))?;
    let mut z = GzEncoder::new(std::io::BufWriter::new(f), Compression::default());
    for (v, ms) in sp.chunks(vcap).enumerate() {
        let ids: Vec<String> = ms.iter().flatten().map(|s| s.to_string()).collect();
        if !ids.is_empty() {
            writeln!(z, "{t}\t{v}\t{}\t{}\t{}", v % vgx, v / vgx, ids.join(","))?;
        }
    }
    z.finish()?.flush()
}

/// V_DIVLOG: divlog.tsv.gz, one gzip member per drain: the drain's vesicle deaths and divisions
/// (device records of 4 u32: step, kind, v, u), in step order, deaths before divisions, divisions
/// in colour-phase order (a phase's vesicles in index order). Lines:
///   step  D  v                     vesicle v died (V_DECAY)
///   step  B  phase  v  u  over     v divided in colour phase `phase` (0-based); daughter B went to
///                                  u (-1: B was empty), over 1 if u was occupied (replaced)
pub fn divlog(dir: &Path, recs: &[u32]) -> std::io::Result<()> {
    let mut v: Vec<[u32; 4]> = recs.chunks(4).map(|r| [r[0], r[1], r[2], r[3]]).collect();
    v.sort_unstable();
    let f = std::fs::OpenOptions::new().create(true).append(true).open(dir.join("divlog.tsv.gz"))?;
    let mut z = GzEncoder::new(std::io::BufWriter::new(f), Compression::default());
    for [t, k, ve, u] in v {
        if k == 0 {
            writeln!(z, "{t}\tD\t{ve}")?;
        } else if u == u32::MAX {
            writeln!(z, "{t}\tB\t{}\t{ve}\t-1\t0", k - 1)?;
        } else {
            writeln!(z, "{t}\tB\t{}\t{ve}\t{}\t{}", k - 1, u & 0x7fff_ffff, u >> 31)?;
        }
    }
    z.finish()?.flush()
}

/// V_DEBUG: vdebug.tsv.gz, every step (spec V3; read by experiments/b2/check_invariants.py).
/// Lines, tab-separated, cells counted within the world (vesicle = cell / V_CAP):
///   S1 step v k:slot:state:partner:h ...   after the reactions (state F, A or P; partner: the
///                                           partner's cell, or - when free; h: a bound molecule's
///                                           reaction state, below)
///   S2 step v k:slot:species:state:partner:key:h  at the end of the step (key: a free molecule's
///                                           sequence key (low word, hex), hashed on the host from
///                                           its strand's bytes; - when bound)
/// h (hex; - when free): a hash of the bound molecule's cell record but its species handle and
/// partner's cell (the bond's pointers, sides, species, mutation and copy state, its length), so
/// the checker can tell that a moved pair kept its reaction state.
///   R step kind v seq x0 .. x12            an event record (kernels/vesicles.cu R_*; -1: none)
/// and at the end vdebug_partner.tsv: eligible partners, the chosen one's rank, count.
pub struct Debug {
    z: GzEncoder<std::io::BufWriter<std::fs::File>>,
}

pub const STATE: [char; 4] = ['-', 'F', 'A', 'P'];

impl Debug {
    pub fn open(dir: &Path) -> std::io::Result<Debug> {
        let f = std::fs::OpenOptions::new().create(true).append(true).open(dir.join("vdebug.tsv.gz"))?;
        Ok(Debug { z: GzEncoder::new(std::io::BufWriter::new(f), Compression::fast()) })
    }

    /// One membership dump: per cell, (slot, species, state, partner cell, key) of its molecule.
    pub fn dump(&mut self, tag: &str, t: u64, vcap: usize, cells: &[Option<(u32, u32, u8, Option<u32>, Option<u64>, Option<u64>)>], species: bool) -> std::io::Result<()> {
        for (v, ms) in cells.chunks(vcap).enumerate() {
            let mut l = String::new();
            for (k, m) in ms.iter().enumerate() {
                let Some((slot, sp, st, p, key, h)) = *m else { continue };
                let p = p.map_or("-".to_string(), |c| c.to_string());
                let st = STATE[st as usize];
                let h = h.map_or("-".to_string(), |x| format!("{x:x}"));
                if species {
                    let key = key.map_or("-".to_string(), |x| format!("{x:x}"));
                    l += &format!("\t{k}:{slot}:{sp}:{st}:{p}:{key}:{h}");
                } else {
                    l += &format!("\t{k}:{slot}:{st}:{p}:{h}");
                }
            }
            if !l.is_empty() {
                writeln!(self.z, "{tag}\t{t}\t{v}{l}")?;
            }
        }
        Ok(())
    }

    /// B2b V_DECAY_CHEM: the strands and weight overrides after the reactions, one line per
    /// occupied vesicle: `W1 step v k:strand:override ...` (override: f32 bits in hex, - if none).
    pub fn dump_strands(&mut self, t: u64, vcap: usize, cells: &[Option<(String, Option<u32>)>]) -> std::io::Result<()> {
        for (v, ms) in cells.chunks(vcap).enumerate() {
            let mut l = String::new();
            for (k, m) in ms.iter().enumerate() {
                let Some((sq, o)) = m else { continue };
                let o = o.map_or("-".to_string(), |x| format!("{x:08x}"));
                l += &format!("\t{k}:{sq}:{o}");
            }
            if !l.is_empty() {
                writeln!(self.z, "W1\t{t}\t{v}{l}")?;
            }
        }
        Ok(())
    }

    /// The step's event records (16 u32 each), sorted (the kernels log them in any order).
    pub fn records(&mut self, t: u64, recs: &[u32]) -> std::io::Result<()> {
        let mut v: Vec<&[u32]> = recs.chunks(16).collect();
        v.sort_unstable();
        for r in v {
            let x: Vec<String> = r[3..].iter().map(|&x| if x == u32::MAX { "-1".to_string() } else { x.to_string() }).collect();
            writeln!(self.z, "R\t{t}\t{}\t{}\t{}\t{}", r[0], r[1], r[2], x.join("\t"))?;
        }
        Ok(())
    }

    pub fn finish(self) -> std::io::Result<()> {
        self.z.finish()?.flush()
    }
}

/// vdebug_partner.tsv: the partner-choice counts (64 x 64 per world: eligible, rank).
pub fn partner_hist(dir: &Path, h: &[u64]) -> std::io::Result<()> {
    let mut f = std::io::BufWriter::new(std::fs::File::create(dir.join("vdebug_partner.tsv"))?);
    writeln!(f, "eligible\trank\tcount")?;
    for n in 0..64 {
        for r in 0..64 {
            let c = h[n * 64 + r];
            if c > 0 {
                writeln!(f, "{n}\t{r}\t{c}")?;
            }
        }
    }
    f.flush()
}
