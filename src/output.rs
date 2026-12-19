//! Output files (spec: Outputs and reproducibility).

use crate::world::{Bond, Observer, Stats, World};
use flate2::write::{GzEncoder, ZlibEncoder};
use flate2::Compression;
use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::Path;

/// A log file: plain text, or (GZIPLOGS) gzip written as a new member at every checkpoint, so a
/// run that is killed loses at most the data since its last checkpoint.
pub trait Sink: Write {
    fn rotate(&mut self) -> std::io::Result<()> {
        self.flush()
    }
}
impl Sink for BufWriter<File> {}

pub struct GzSink {
    enc: Option<GzEncoder<BufWriter<File>>>,
    path: std::path::PathBuf,
}
impl GzSink {
    fn open(path: std::path::PathBuf) -> std::io::Result<GzSink> {
        let f = BufWriter::new(OpenOptions::new().create(true).append(true).open(&path)?);
        Ok(GzSink { enc: Some(GzEncoder::new(f, Compression::default())), path })
    }
}
impl Write for GzSink {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.enc.as_mut().unwrap().write(b)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(()) // a gzip member is completed only at rotate() or drop
    }
}
impl Sink for GzSink {
    fn rotate(&mut self) -> std::io::Result<()> {
        if let Some(e) = self.enc.take() {
            e.finish()?.flush()?;
        }
        let f = BufWriter::new(OpenOptions::new().create(true).append(true).open(&self.path)?);
        self.enc = Some(GzEncoder::new(f, Compression::default()));
        Ok(())
    }
}
impl Drop for GzSink {
    fn drop(&mut self) {
        if let Some(e) = self.enc.take() {
            if let Ok(mut f) = e.finish() {
                let _ = f.flush();
            }
        }
    }
}

pub struct Output {
    popdy: Box<dyn Sink + Send>,
    species: Box<dyn Sink + Send>,
    copies: Box<dyn Sink + Send>,
    snap: BufWriter<File>,
    copylog: crate::FastMap<(u32, u32, u32), (u32, u32)>,
    gz: bool,
    /// OFFSPRINGLOG: write the placed column and lives.tsv
    pub offspring: Option<Box<dyn Sink + Send>>,
    /// EXECLOG: exec.tsv, and its rows since the last flush
    pub exec: Option<Box<dyn Sink + Send>>,
    execlog: crate::FastMap<(u32, u32, u32, u8), (u32, u32)>,
}

/// EXECLOG: exec.tsv's letters for a product's code (reaction::exec_code): for I, R and W the
/// strands the `=` used, a (active), p (passive), m (both: changed during the copy) or - (no `=`
/// read a symbol since the reaction's last product); then the strand `%` cut, a or p.
pub fn exec_letters(code: u8) -> [char; 4] {
    let l = |k: u32| ['-', 'p', 'a', 'm'][((code >> (2 * k)) & 3) as usize];
    [l(0), l(1), l(2), if code & 0x40 != 0 { 'a' } else { 'p' }]
}

fn open(dir: &Path, name: &str) -> std::io::Result<BufWriter<File>> {
    Ok(BufWriter::new(OpenOptions::new().create(true).append(true).open(dir.join(name))?))
}

fn sink(dir: &Path, name: &str, gz: bool) -> std::io::Result<Box<dyn Sink + Send>> {
    Ok(if gz { Box::new(GzSink::open(dir.join(format!("{name}.gz")))?) } else { Box::new(open(dir, name)?) })
}

impl Output {
    /// gz (GZIPLOGS): popdy001.dat, species.tsv, copies.tsv and lives.tsv are written gzipped.
    pub fn new(dir: &Path, gz: bool) -> std::io::Result<Output> {
        Ok(Output {
            popdy: sink(dir, "popdy001.dat", gz)?,
            species: sink(dir, "species.tsv", gz)?,
            copies: sink(dir, "copies.tsv", gz)?,
            snap: open(dir, "grid.snap")?,
            copylog: crate::FastMap::default(),
            gz,
            offspring: None,
            exec: None,
            execlog: crate::FastMap::default(),
        })
    }

    /// Close the current gzip members (GZIPLOGS); called after each checkpoint.
    pub fn rotate_logs(&mut self) -> std::io::Result<()> {
        self.popdy.rotate()?;
        self.species.rotate()?;
        self.copies.rotate()?;
        if let Some(f) = &mut self.offspring {
            f.rotate()?;
        }
        if let Some(f) = &mut self.exec {
            f.rotate()?;
        }
        Ok(())
    }

    pub fn popdy(&mut self, w: &World) -> std::io::Result<()> {
        self.popdy_counts(w.step, w.mols.iter().filter(|m| m.alive).map(|m| m.species))
    }

    /// popdy001.dat rows for `step` from the species of every live molecule.
    pub fn popdy_counts(&mut self, step: u64, species: impl Iterator<Item = u32>) -> std::io::Result<()> {
        let mut counts: crate::FastMap<u32, u32> = crate::FastMap::default();
        for sp in species {
            *counts.entry(sp).or_default() += 1;
        }
        let mut v: Vec<_> = counts.into_iter().collect();
        v.sort_unstable();
        for (sp, n) in v {
            writeln!(self.popdy, "{},{},{}", step, sp, n)?;
        }
        self.popdy.flush()
    }

    pub fn snapshot(&mut self, w: &World) -> std::io::Result<()> {
        let vals: Vec<u32> = w.grid.iter().map(|&g| frame_value(w, g)).collect();
        self.snapshot_frame(w.step, w.gx, w.gy, &vals)
    }

    /// A grid.snap frame from the cells' values (see `frame_value`), row-major.
    pub fn snapshot_frame(&mut self, step: u64, gx: usize, gy: usize, vals: &[u32]) -> std::io::Result<()> {
        let mut raw = Vec::with_capacity(vals.len() * 4);
        for v in vals {
            raw.extend_from_slice(&v.to_le_bytes());
        }
        let mut z = ZlibEncoder::new(Vec::new(), Compression::default());
        z.write_all(&raw)?;
        let z = z.finish()?;
        for h in [step as u32, gx as u32, gy as u32, z.len() as u32] {
            self.snap.write_all(&h.to_le_bytes())?;
        }
        self.snap.write_all(&z)?;
        self.snap.flush()
    }

    /// Latest state for a live viewer, replaced atomically: live.grid (one snapshot frame, same
    /// layout as a grid.snap frame) and live.json (step, counts, the 40 most abundant species).
    pub fn live(&mut self, dir: &Path, w: &World) -> std::io::Result<()> {
        // DEPTH > 1: slices are drawn as panels stacked top to bottom, one empty row between
        let (pw, ph) = if w.gz > 1 { (w.sx, w.gz * w.gy + w.gz - 1) } else { (w.gx, w.gy) };
        let mut vals = Vec::with_capacity(pw * ph);
        for r in 0..ph {
            let (z, y) = (r / (w.gy + 1), r % (w.gy + 1));
            for c in 0..pw {
                let g = if w.gz > 1 {
                    if y == w.gy { 0 } else { w.grid[y * w.gx + z * w.sx + c] }
                } else {
                    w.grid[r * w.gx + c]
                };
                vals.push(frame_value(w, g));
            }
        }
        let live: Vec<usize> = (0..w.mols.len()).filter(|&i| w.mols[i].alive).collect();
        let mols: Vec<(u32, bool, usize)> = live.iter().map(|&i| (w.mols[i].species, w.mols[i].bond != Bond::Free, i)).collect();
        let pick = live_pick(&mols);
        self.live_frame(dir, w.step, pw, ph, &vals, &pick, &mut |k| w.mols[live[k]].strand.seq().to_vec())
    }

    /// `live` from plain data: the frame's cell values (see `frame_value`), the counts and top
    /// species (`live_pick`) and the strand of the k-th molecule given to `live_pick`.
    #[allow(clippy::too_many_arguments)]
    pub fn live_frame(&mut self, dir: &Path, step: u64, pw: usize, ph: usize, vals: &[u32], pick: &LivePick, seq: &mut dyn FnMut(usize) -> Vec<u8>) -> std::io::Result<()> {
        let mut raw = Vec::with_capacity(vals.len() * 4);
        for v in vals {
            raw.extend_from_slice(&v.to_le_bytes());
        }
        let mut z = ZlibEncoder::new(Vec::new(), Compression::fast());
        z.write_all(&raw)?;
        let z = z.finish()?;
        let mut buf = Vec::with_capacity(z.len() + 16);
        for h in [step as u32, pw as u32, ph as u32, z.len() as u32] {
            buf.extend_from_slice(&h.to_le_bytes());
        }
        buf.extend_from_slice(&z);
        std::fs::write(dir.join("live.grid.tmp"), &buf)?;
        std::fs::rename(dir.join("live.grid.tmp"), dir.join("live.grid"))?;

        let top: Vec<String> = pick
            .top
            .iter()
            .map(|&(sp, c, k)| {
                let seq = String::from_utf8_lossy(&seq(k)).into_owned();
                format!("{{\"id\":{sp},\"n\":{c},\"seq\":\"{seq}\"}}")
            })
            .collect();
        let json = format!(
            "{{\"step\":{},\"gx\":{},\"gy\":{},\"n\":{},\"bound\":{},\"species\":{},\"top\":[{}]}}",
            step, pw, ph, pick.n, pick.bound, pick.nspecies, top.join(",")
        );
        std::fs::write(dir.join("live.json.tmp"), json)?;
        std::fs::rename(dir.join("live.json.tmp"), dir.join("live.json"))
    }

    /// Turn on EXECLOG output (exec.tsv in dir): rows step, active species, passive species,
    /// product species, I, R, W, cut (exec_letters), products, placed products; one row per
    /// distinct (reactants, product, code) since the last flush, as copies.tsv.
    pub fn enable_exec(&mut self, dir: &Path) -> std::io::Result<()> {
        self.exec = Some(sink(dir, "exec.tsv", self.gz)?);
        Ok(())
    }

    /// Turn on OFFSPRINGLOG output (lives.tsv in dir).
    pub fn enable_offspring(&mut self, dir: &Path) -> std::io::Result<()> {
        self.offspring = Some(sink(dir, "lives.tsv", self.gz)?);
        Ok(())
    }

    /// OFFSPRINGLOG: one row per species with deaths since the last call:
    /// step, species, died, mean lifetime, died having made >= 1 placed product, placed products
    /// made, died having been copied exactly >= 1 time (placed), placed exact copies.
    pub fn flush_lives(&mut self, w: &mut World) -> std::io::Result<()> {
        self.flush_lives_of(w.step, &mut w.lives)
    }

    /// `flush_lives` for totals kept outside a World (smol-gpu).
    pub fn flush_lives_of(&mut self, step: u64, lives: &mut crate::FastMap<u32, crate::world::LifeAgg>) -> std::io::Result<()> {
        if let Some(f) = &mut self.offspring {
            let mut v: Vec<_> = lives.drain().collect();
            v.sort_unstable_by_key(|(k, _)| *k);
            for (sp, e) in v {
                writeln!(f, "{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}", step, sp, e.died, e.life_sum as f64 / e.died.max(1) as f64, e.made_any, e.made_sum, e.copied_any, e.copied_sum)?;
            }
            f.flush()?;
        }
        Ok(())
    }

    pub fn flush_copies(&mut self, step: u64) -> std::io::Result<()> {
        let mut v: Vec<_> = self.copylog.drain().collect();
        v.sort_unstable();
        let placed_col = self.offspring.is_some();
        for ((a, p, c), (n, k)) in v {
            if placed_col {
                writeln!(self.copies, "{step}\t{a}\t{p}\t{c}\t{n}\tA\t{k}")?;
            } else {
                writeln!(self.copies, "{step}\t{a}\t{p}\t{c}\t{n}\tA")?;
            }
        }
        self.copies.flush()?;
        if let Some(f) = &mut self.exec {
            let mut v: Vec<_> = self.execlog.drain().collect();
            v.sort_unstable();
            for ((a, p, c, x), (n, k)) in v {
                let [i, r, w, cut] = exec_letters(x);
                writeln!(f, "{step}\t{a}\t{p}\t{c}\t{i}\t{r}\t{w}\t{cut}\t{n}\t{k}")?;
            }
            f.flush()?;
        }
        self.species.flush()
    }
}

impl Observer for Output {
    fn new_species(&mut self, id: u32, born: u64, pa: i64, pp: i64, seq: &[u8]) {
        let _ = writeln!(self.species, "{}\t{}\t{}\t{}\t{}", id, born, pa, pp, String::from_utf8_lossy(seq));
    }
    fn product(&mut self, sp_act: u32, sp_pas: u32, sp_prod: u32, placed: bool) {
        let e = self.copylog.entry((sp_act, sp_pas, sp_prod)).or_default();
        e.0 += 1;
        e.1 += placed as u32;
    }
    fn exec_product(&mut self, sp_act: u32, sp_pas: u32, sp_prod: u32, placed: bool, code: u8) {
        if self.exec.is_some() {
            let e = self.execlog.entry((sp_act, sp_pas, sp_prod, code)).or_default();
            e.0 += 1;
            e.1 += placed as u32;
        }
    }
}

/// The live view's counts: molecules, bound molecules, species, and the 40 most abundant
/// species (ties to the lower id) as (species, count, k): k indexes the molecules given to
/// `live_pick`, the species' molecule in the lowest slot (its strand is shown).
pub struct LivePick {
    pub n: u32,
    pub bound: u32,
    pub nspecies: usize,
    pub top: Vec<(u32, u32, usize)>,
}

/// `LivePick` of the live molecules, given as (species, bound, slot) in any order.
pub fn live_pick(mols: &[(u32, bool, usize)]) -> LivePick {
    // species -> (count, lowest slot, its index in mols)
    let mut counts: crate::FastMap<u32, (u32, usize, usize)> = crate::FastMap::default();
    let (mut n, mut bound) = (0u32, 0u32);
    for (k, &(sp, b, slot)) in mols.iter().enumerate() {
        n += 1;
        if b {
            bound += 1;
        }
        let e = counts.entry(sp).or_insert((0, slot, k));
        e.0 += 1;
        if slot < e.1 {
            (e.1, e.2) = (slot, k);
        }
    }
    let mut v: Vec<_> = counts.into_iter().collect();
    v.sort_unstable_by(|a, b| b.1 .0.cmp(&a.1 .0).then(a.0.cmp(&b.0)));
    LivePick { n, bound, nspecies: v.len(), top: v.iter().take(40).map(|&(sp, (c, _, k))| (sp, c, k)).collect() }
}

/// A grid frame's value for a grid entry (molecule index + 1, 0 for empty): the molecule's
/// species, with bit 31 set when it is bound; 0 for an empty cell.
fn frame_value(w: &World, g: u32) -> u32 {
    if g == 0 {
        0
    } else {
        let m = &w.mols[(g - 1) as usize];
        m.species | if m.bond == Bond::Free { 0 } else { 0x8000_0000 }
    }
}

/// The progress line `smol` prints every 1000 steps (`rate`: steps per second).
pub fn progress_line(t: u64, n: usize, bound: usize, rate: f64, st: &Stats) -> String {
    format!(
        "Step {t} done, number of molecules is {n}, nbound = {bound}, {:.0} steps/s | enc {} bind {} kin {} ended {} prod {} pairdecay {} displace {} instr {} damaged {} pprod {} pend {} dmg {} blocked {} pfpassed {}",
        rate,
        st.encounters, st.binds, st.kin_binds, st.ended, st.products, st.pair_decays, st.displacements, st.instr, st.disp_damaged, st.pas_products, st.pas_ended, st.damage_hits, st.blocked, st.pf_passed
    )
}

/// KEEPCKPT / CKPTKEEPEVERY: drop the oldest of `ckpts` (names, oldest first) beyond `keep`,
/// deleting each unless its step is a multiple of `keep_every` (a permanent checkpoint).
pub fn prune_checkpoints(dir: &Path, ckpts: &mut Vec<String>, keep: usize, keep_every: u64) {
    while ckpts.len() > keep {
        let old = ckpts.remove(0);
        let step_of = |n: &str| n.trim_start_matches("checkpoint_").trim_end_matches(".txt.gz").parse::<u64>().unwrap_or(1);
        if keep_every > 0 && step_of(&old) % keep_every == 0 {
            continue; // CKPTKEEPEVERY: a permanent checkpoint
        }
        let _ = std::fs::remove_file(dir.join(old));
    }
}

/// Species ids so far, as `smol resume` reads them: (id, sequence) from `dir`'s species.tsv and
/// species.tsv.gz, in file order, for ids below `next_species` (and for which `keep` holds, if
/// given: SPECIESFORGET, the ids the uninterrupted run's registry holds).
///
/// Every id the registry needs (all, or those `keep` admits), from the log's first id up to
/// `next_species` - 1, must be in the files: a missing one (a lost or truncated part of the
/// log) is an error, since its sequence would get a new id after the resume. Ids below the
/// log's first are not checked: a knockout directory's log starts above 1, and
/// `ckpt_edit.py --live-species` copies only the live species' rows. With no species log at all
/// (a `smol-gpu knockout` directory, a replay in a new directory) every sequence gets a new
/// id, as before, with a warning on stderr.
pub fn read_species(dir: &Path, next_species: u32, keep: Option<&dyn Fn(u32) -> bool>) -> Result<Vec<(u32, Vec<u8>)>, String> {
    use std::io::BufRead;
    let mut out = Vec::new();
    let mut readers: Vec<Box<dyn BufRead>> = Vec::new();
    if let Ok(f) = File::open(dir.join("species.tsv")) {
        readers.push(Box::new(std::io::BufReader::new(f)));
    }
    if let Ok(f) = File::open(dir.join("species.tsv.gz")) {
        readers.push(Box::new(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(f))));
    }
    if readers.is_empty() && next_species > 1 {
        eprintln!(
            "smol: warning: {}: no species.tsv or species.tsv.gz; species ids continue from {next_species}, \
             and sequences known before the checkpoint get new ids",
            dir.display()
        );
    }
    // ids below next_species seen, as a bitset
    let mut seen = vec![0u64; next_species as usize / 64 + 1];
    for r in readers {
        for l in r.lines() {
            let Ok(l) = l else { break }; // a truncated final gzip member ends the read
            let p: Vec<&str> = l.split('\t').collect();
            if p.len() >= 5 {
                if let Ok(id) = p[0].parse::<u32>() {
                    if id < next_species {
                        seen[id as usize / 64] |= 1 << (id % 64);
                        if keep.map_or(true, |k| k(id)) {
                            out.push((id, p[4].as_bytes().to_vec()));
                        }
                    }
                }
            }
        }
    }
    let has = |id: u32| seen[id as usize / 64] >> (id % 64) & 1 == 1;
    if let Some(lo) = (0..next_species).find(|&id| has(id)) {
        let need = |id: u32| !has(id) && keep.map_or(true, |k| k(id));
        let missing = (lo..next_species).filter(|&id| need(id)).count();
        if missing > 0 {
            let first = (lo..next_species).find(|&id| need(id)).unwrap();
            return Err(format!(
                "{}: species.tsv / species.tsv.gz lack {missing} of the species ids {lo}..{} the resume needs (first: {first}); \
                 the log is incomplete: resume where the run's whole species log is, or from an earlier checkpoint",
                dir.display(),
                next_species - 1
            ));
        }
    }
    Ok(out)
}

/// Checkpoint: gzipped text. Species ids are restored from species.tsv on resume.
/// CELL_ENERGY: append one row to energy.tsv (and the species rows to energy_sp.tsv) and reset
/// the window's flows. Files are plain text, appended (so a resumed run continues them).
pub fn energy_log(dir: &Path, w: &mut World, step: u64) -> std::io::Result<()> {
    let st = std::mem::take(&mut w.e_stats);
    let n = w.count();
    let tank: f64 = w.mols.iter().filter(|m| m.alive).map(|m| m.energy).sum();
    let cells: f64 = w.cell_energy.iter().sum();
    energy_row(dir, step, n, w.total_energy(), cells, w.cell_energy.len(), tank, &st)
}

/// `energy_log` from its parts (smol-gpu): live molecules, total energy, the sums of cell
/// energies (cell order) and of tanks (slot order), the number of cells, the window's flows.
#[allow(clippy::too_many_arguments)]
pub fn energy_row(dir: &Path, step: u64, n: usize, total: f64, cells: f64, ncells: usize, tank: f64, st: &crate::world::EnergyStats) -> std::io::Result<()> {
    use std::fs::OpenOptions;
    let head = !dir.join("energy.tsv").exists();
    let mut f = BufWriter::new(OpenOptions::new().create(true).append(true).open(dir.join("energy.tsv"))?);
    if head {
        writeln!(f, "step\tmols\ttotal_e\tmean_ecell\tmean_emol\tinflux\theat_decay\theat_lost\theat_lysis\theat_copy\theat_cap\theat_step\tspent_mol\tspent_cell\tcopies_paid\tstalls\tlysis_events\tlysed_syms\tlysis_released")?;
    }
    writeln!(
        f,
        "{step}\t{n}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}",
        total, cells / ncells.max(1) as f64, if n > 0 { tank / n as f64 } else { 0.0 },
        st.influx, st.heat_decay, st.heat_lost, st.heat_lysis, st.heat_copy, st.heat_cap, st.heat_step, st.spent_mol, st.spent_cell,
        st.copies_paid, st.stalls, st.lysis_events, st.lysed_syms, st.lysis_released
    )?;
    let mut rows: Vec<(&u32, &(f64, f64, u64))> = st.sp.iter().filter(|(_, v)| v.0 > 0.0 || v.2 > 0).collect();
    if !rows.is_empty() {
        rows.sort_by_key(|r| *r.0);
        let head = !dir.join("energy_sp.tsv").exists();
        let mut g = BufWriter::new(OpenOptions::new().create(true).append(true).open(dir.join("energy_sp.tsv"))?);
        if head {
            writeln!(g, "step\tspecies\tspent_mol\tspent_cell\tlysed_syms")?;
        }
        for (sp, v) in rows {
            writeln!(g, "{step}\t{sp}\t{:.4}\t{:.4}\t{}", v.0, v.1, v.2)?;
        }
    }
    Ok(())
}

pub fn write_checkpoint(dir: &Path, w: &World, config_text: &str) -> std::io::Result<String> {
    let mut text = checkpoint_text(w, config_text);
    if w.species_forget {
        // the registry's ids below the cutoff: from the registry, or as restored (knockout)
        let mut ids: std::collections::HashSet<u32> = w.species.values().copied().filter(|&id| id < w.forget_cutoff).collect();
        if let Some(k) = &w.forget_kept {
            ids.extend(k.iter().copied());
        }
        text += &forget_line(w.forget_cutoff, ids.into_iter());
    }
    write_checkpoint_raw(dir, w.step, &text)
}

/// SPECIESFORGET's checkpoint line, `FORGET cutoff n id...` (ids sorted): with it resume
/// rebuilds the registry exactly (ids >= cutoff and the listed ones). It records the registry
/// after the sweep of the checkpoint's step, so it is written outside `checkpoint_text`, which
/// smol-gpu compares with the CPU (--check) before its sweep. Default checkpoints lack it.
pub fn forget_line(cutoff: u32, ids: impl Iterator<Item = u32>) -> String {
    let mut v: Vec<u32> = ids.collect();
    v.sort_unstable();
    let mut l = format!("FORGET {cutoff} {}", v.len());
    for id in v {
        l += &format!(" {id}");
    }
    l + "\n"
}

/// A checkpoint file for step `step` from its text.
pub fn write_checkpoint_raw(dir: &Path, step: u64, text: &str) -> std::io::Result<String> {
    let name = format!("checkpoint_{step}.txt.gz");
    let f = File::create(dir.join(&name))?;
    let mut z = GzEncoder::new(BufWriter::new(f), Compression::default());
    z.write_all(text.as_bytes())?;
    z.finish()?.flush()?;
    Ok(name)
}

/// The text of a checkpoint (what `write_checkpoint` compresses).
pub fn checkpoint_text(w: &World, config_text: &str) -> String {
    let mut z = Vec::new();
    write_checkpoint_text(&mut z, w, config_text).expect("writing to memory");
    String::from_utf8(z).expect("checkpoint text is ASCII")
}

fn write_checkpoint_text(z: &mut impl Write, w: &World, config_text: &str) -> std::io::Result<()> {
    writeln!(z, "SMOLCKPT 1")?;
    writeln!(z, "STEP {}", w.step)?;
    writeln!(z, "RNG {} {} {} {}", w.rng.s[0], w.rng.s[1], w.rng.s[2], w.rng.s[3])?;
    writeln!(z, "NEXTSPECIES {}", w.next_species)?;
    writeln!(z, "CONFIG {}", config_text.lines().count())?;
    for l in config_text.lines() {
        writeln!(z, "{l}")?;
    }
    writeln!(z, "SLOTS {}", w.mols.len())?;
    write!(z, "FREE {}", w.free_slots.len())?;
    for f in &w.free_slots {
        write!(z, " {f}")?;
    }
    writeln!(z)?;
    let live: Vec<usize> = (0..w.mols.len()).filter(|&i| w.mols[i].alive).collect();
    writeln!(z, "MOLS {}", live.len())?;
    for &i in &live {
        let m = &w.mols[i];
        // the whole buffer up to its last non-zero byte; zeros inside written as '.'
        let raw = m.strand.raw();
        let last = raw.iter().rposition(|&c| c != 0).map(|p| p + 1).unwrap_or(0);
        let s: String = raw[..last].iter().map(|&c| if c == 0 { '.' } else { c as char }).collect();
        let bond = match &m.bond {
            Bond::Free => "F".to_string(),
            Bond::Passive { partner } => format!("P {partner}"),
            Bond::Active { partner, ptr, sp_act, sp_pas, p0, copied, ext, .. } => format!(
                "A {partner} {sp_act} {sp_pas} {} {} {} {} {} {} {} {} {} {} {} {} {p0:e} {copied}",
                ptr.pos[0][0], ptr.pos[0][1], ptr.pos[1][0], ptr.pos[1][1],
                ptr.pos[2][0], ptr.pos[2][1], ptr.pos[3][0], ptr.pos[3][1],
                ptr.side[0], ptr.side[1], ptr.side[2], ptr.side[3]
            ) + &match ext.as_ref().and_then(|e| e.pptr.as_ref()) {
                None => String::new(),
                Some(q) => format!(
                    " {} {} {} {} {} {} {} {} {} {} {} {}",
                    q.pos[0][0], q.pos[0][1], q.pos[1][0], q.pos[1][1],
                    q.pos[2][0], q.pos[2][1], q.pos[3][0], q.pos[3][1],
                    q.side[0], q.side[1], q.side[2], q.side[3]
                ),
            } + &if w.strandcopy {
                let t = |v: &[u8]| if v.is_empty() { "-".to_string() } else { String::from_utf8_lossy(v).into_owned() };
                let e = ext.as_deref().cloned().unwrap_or_default();
                format!(" n={} pn={}", t(&e.nas), t(&e.pnas))
            } else {
                String::new()
            } + &match &m.bond {
                // EXECLOG: the side bits gathered since the reaction's last product
                Bond::Active { xm, .. } if w.exec_log => format!(" x={xm:02x}"),
                _ => String::new(),
            },
        };
        if w.energy_on {
            // CELL_ENERGY: the tank as the f64's bits, so a resumed run continues exactly
            let o = match &m.bond {
                Bond::Active { orig, .. } => format!(" o={},{}", orig[0], orig[1]),
                _ => String::new(),
            };
            writeln!(z, "{i} {} {} {} {s} {bond} e={:x}{o}", m.x, m.y, m.species, m.energy.to_bits())?;
        } else if let Some(wv) = m.wover {
            // B2b knockout filler: its weight override (f32 bits)
            writeln!(z, "{i} {} {} {} {s} {bond} w={:08x}", m.x, m.y, m.species, wv.to_bits())?;
        } else {
            writeln!(z, "{i} {} {} {} {s} {bond}", m.x, m.y, m.species)?;
        }
    }
    if w.energy_on {
        writeln!(z, "ENERGY {}", w.cell_energy.len())?;
        for row in w.cell_energy.chunks(w.gx) {
            let r: Vec<String> = row.iter().map(|e| format!("{:x}", e.to_bits())).collect();
            writeln!(z, "{}", r.join(" "))?;
        }
    }
    // DISPLACE trailer (World::restore); only with the switch, so default checkpoints are
    // unchanged. (SPECIESFORGET's FORGET line is added by write_checkpoint: see there.)
    if w.displace {
        // bind-time strands of the pairs bound now (DISPLACE_RESTORE, disp_damaged)
        let enc = |v: &[u8]| if v.is_empty() { "-".to_string() } else { v.iter().map(|&c| if c == 0 { '.' } else { c as char }).collect() };
        let snaps = w.displace_snaps();
        writeln!(z, "DSNAP {}", snaps.len())?;
        for (a, sa, sp) in snaps {
            writeln!(z, "{a} {} {}", enc(sa), enc(sp))?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Code review 19 Dec 2026 item 3: a gap in the species log is an error; no log, or one
    /// starting above 1 (a knockout directory), is not.
    #[test]
    fn read_species_checks_the_log() {
        let dir = std::env::temp_dir().join(format!("smol_read_species_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let write = |ids: &[u32]| {
            let t: String = ids.iter().map(|i| format!("{i}\t0\t-1\t-1\tSEQ{i}\n")).collect();
            std::fs::write(dir.join("species.tsv"), t).unwrap();
        };
        assert_eq!(read_species(&dir, 5, None).unwrap(), Vec::new()); // no log: warning only
        write(&[1, 2, 3, 4, 5, 6]);
        let ids = |v: Vec<(u32, Vec<u8>)>| v.into_iter().map(|e| e.0).collect::<Vec<_>>();
        assert_eq!(ids(read_species(&dir, 5, None).unwrap()), vec![1, 2, 3, 4]);
        // SPECIESFORGET: kept 2, cutoff 4
        let keep = |id: u32| id >= 4 || id == 2;
        assert_eq!(ids(read_species(&dir, 5, Some(&keep)).unwrap()), vec![2, 4]);
        write(&[1, 2, 4]);
        assert!(read_species(&dir, 5, None).is_err());
        assert!(read_species(&dir, 5, Some(&keep)).is_ok()); // 3 is not needed
        let keep3 = |id: u32| id >= 3;
        assert!(read_species(&dir, 5, Some(&keep3)).is_err());
        write(&[2, 4]); // ckpt_edit.py --live-species: only the live species
        let live = |id: u32| id == 2 || id == 4;
        assert_eq!(ids(read_species(&dir, 5, Some(&live)).unwrap()), vec![2, 4]);
        write(&[7, 8]);
        assert_eq!(ids(read_species(&dir, 9, None).unwrap()), vec![7, 8]);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
