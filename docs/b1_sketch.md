# Candidate B1 (`CELL_ENERGY` + `LYSIS`): Rust diff sketch & Stage 0 sanity script

Implementation blueprint for Candidate B1 from [part_b.md](part_b.md). Nothing in `src/` is
modified yet so Part A runs are undisturbed.

**Locked choices:**
- Base chemistry: classic Stringmol (`STRANDCOPY 0`).
- Private fuel tank: capped `mol.energy` per molecule (`E_MOL_MAX`), overflow spilling to `E_cell`.
- All new switches off by default (`CELL_ENERGY 0`, `LYSIS 0`) -> byte-identical to baseline `smol`.
- Named `CELL_ENERGY` (not `ENERGY`) to avoid colliding with C++ Stringmol's legacy `ENERGY` key
  already present in `designs/*.conf`.
- Three arms, so effects can be attributed: **baseline** (both off), **energy only**
  (`CELL_ENERGY 1, LYSIS 0`), **full B1** (`CELL_ENERGY 1, LYSIS 1`). Same seeds, sizes and run
  lengths in each.

---

## 1. Config keys (`src/config.rs`)

Add to `Config` and `Config::parse`:

| Key | Type | Default | Meaning |
|---|---|---|---|
| `CELL_ENERGY` | `bool` | `0` (off) | Enable conserved local energy economy (`=` costs `E_COPY = 1.0`) |
| `E_INIT` | `f64` | `80.0` | Initial energy per cell at step 0 |
| `E_MAX` | `f64` | `80.0` | Maximum energy stored in a cell (excess dissipates) |
| `E_INFLUX` | `f64` | `0.005` | Background energy trickle added per cell per step |
| `E_DIFFUSE` | `f64` | `0.05` | Conservative 4-neighbour cell-energy diffusion rate per step (`0..=0.25`) |
| `E_RETURN` | `f64` | `0.85` | Fraction of polymer length returned to cell on decay or unplaced product (`<= 1.0`) |
| `E_MOL_MAX` | `f64` | `80.0` | Cap on a molecule's private `mol.energy` tank (overflow spills to cell) |
| `LYSIS` | `bool` | `0` (off) | With `CELL_ENERGY 1`: `%` on partner (`side[F] == 0`, nascent empty) dissolves severed tail into `own.energy` |
| `E_LYSIS` | `f64` | `0.85` | Fraction of lysed partner symbols (and partner's tank on full destruction) captured into `own.energy` (`<= E_RETURN`) |

Validation in `Config::parse`:
- Reject `e_diffuse < 0.0 || e_diffuse > 0.25` (stability of explicit 4-neighbour Laplacian).
- Reject `e_return < 0.0 || e_return > 1.0`, `e_lysis < 0.0 || e_lysis > 1.0`.
- Reject `lysis && !cell_energy` (keeps rules unambiguous; `smol-react --lysis` can still probe lysis standalone).

---

## 2. Exact Rust diff sketch

### 2.1 `src/reaction.rs`

Add an optional energy hook inside `Ctx` so `CELL_ENERGY 0` pays zero logic cost and `smol-react`
stays clean:

```rust
pub struct ChemParams {
    // ... existing fields ...
    /// LYSIS: `%` with F on partner (side 0, nascent empty) dissolves severed tail instead of
    /// spawning an intact product.
    pub lysis: bool,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct EnergyStep {
    /// Active molecule's private tank and cell energy on entry; mutated in place by `=`.
    pub mol: f64,
    pub cell: f64,
    /// Energy actually spent from each source during this instruction.
    pub spent_mol: f64,
    pub spent_cell: f64,
    /// True if `=` stalled because mol + cell < 1.0.
    pub stalled: bool,
    /// Net symbol-length change minus paid copies (captures overwrites & indels for exact accounting).
    pub indel_delta: f64,
    /// Partner symbols dissolved by `%` during this instruction.
    pub lysed_syms: usize,
}

pub struct Ctx<'a> {
    // ... existing fields ...
    /// None when CELL_ENERGY 0 (byte-identical baseline).
    pub energy: Option<EnergyStep>,
}
```

**In `copy()` (`src/reaction.rs:248`):**
Only inside `if ch != 0` (reading `0` past end of string is a no-op and costs nothing):

```rust
if ch != 0 {
    // 1. Check and spend 1.0 energy before writing.
    let mut old_len = 0usize;
    if let Some(es) = ctx.energy.as_mut() {
        if es.mol + es.cell < 1.0 {
            es.stalled = true;
            // Stall cleanly: do NOT bump I, R, or W.
            return Outcome::Continue;
        }
        let from_mol = es.mol.min(1.0);
        let from_cell = 1.0 - from_mol;
        es.mol -= from_mol;
        es.cell -= from_cell;
        es.spent_mol += from_mol;
        es.spent_cell += from_cell;
        old_len = if p.side[W] == 1 { own.len() } else { partner.len() };
    }

    // 2. Existing mutation + write logic unchanged ...

    // 3. Exact accounting delta (0 for normal append, -1 for overwrite/deletion, +1 for insertion).
    if let Some(es) = ctx.energy.as_mut() {
        let new_len = if p.side[W] == 1 { own.len() } else { partner.len() };
        es.indel_delta += (new_len as f64 - old_len as f64) - 1.0;
    }
}
```

*(Note: in `copy_nascent()` the exact same check can be mirrored when `STRANDCOPY 1` is tested later; for classic `STRANDCOPY 0` only `copy()` runs.)*

**In `cleave()` (`src/reaction.rs:295`):**
Pass `lysis: bool` and `lysed_syms: &mut usize` (or `&mut Ctx`). Inside `if fpos < len`:

```rust
if fpos < len {
    let is_lysis = ctx.params.lysis && fs == 0;
    if is_lysis {
        if let Some(es) = ctx.energy.as_mut() {
            es.lysed_syms += len - fpos;
        }
    } else {
        products.push(site.buf[fpos..len].to_vec());
    }
    for b in &mut site.buf[fpos..len] {
        *b = 0;
    }
    // ... existing pointer-rewind and ActiveDestroyed / PassiveDestroyed logic unchanged ...
}
```

**Both execution paths.** `World` has a second path in which the *passive* molecule executes
(two-sided reactions; around `src/world.rs:1000-1045`), whose products are placed with the
passive as copier and whose outcome is mirrored (`ActiveDestroyed` <-> `PassiveDestroyed`).
The copy cost, stall and lysis credit must be wired into that path too, charging and crediting
the molecule that is actually executing (and its cell). Otherwise two-sided runs leak or mint
energy; the conservation test should include a `TWOSIDED 1` case.

**Why this has zero exploits:**
- Cutting `own` (`fs == 1`) is unchanged (spawns product, yields 0 energy).
- Cutting `partner` (`fs == 0`) with `LYSIS 1` removes `k = len - fpos` symbols from `partner` and never spawns a product; active receives `E_LYSIS * k < k`.
- Writing onto `partner` (`side[W] == 0`) and then lysing it costs `k` energy and recovers at most `E_LYSIS * k < k` -> strictly net loss.

---

### 2.2 `src/world.rs`

#### Struct fields

1. **`Mol`:** add `pub energy: f64` (default `0.0`), plus optional per-molecule lifetime accounting for `OFFSPRINGLOG` / `energy.tsv`:
   - `pub e_from_mol: f64` (copying funded by private lysis tank)
   - `pub e_from_cell: f64` (copying funded by cell pool)
   - `pub lysed_total: u32` (symbols lysed by this molecule)
   *(Not checkpointed, same convention as `born`/`made`/`copied`.)*
2. **`EnergyStats` (inside `World`, drained every `copy_every` or `1000` steps):**
   - `influx: f64` (actual energy added to cells after `E_MAX` cap)
   - `dissip_decay: f64` (energy lost on molecule decay + overflow)
   - `dissip_lost: f64` (energy lost on unplaced products + overflow)
   - `dissip_lysis: f64` (energy lost on lysis + overflow)
   - `indel_delta: f64` (cumulative `(new_len - old_len) - 1.0` from `EnergyStep`)
   - `spent_mol: f64`, `spent_cell: f64`
   - `stalls: u64`, `lysis_events: u64`, `lysed_syms: u64`
   - Per-species window map `e_species: HashMap<u32, (f64, f64, u64)>` -> `(spent_mol, spent_cell, lysed_syms)` for classifying F4/F5 predators directly from `energy.tsv`!
3. **`World`:**
   - `pub energy_on: bool`, `pub e_init: f64`, `pub e_max: f64`, `pub e_influx: f64`, `pub e_diffuse: f64`, `pub e_return: f64`, `pub e_mol_max: f64`, `pub e_lysis: f64`
   - `pub cell_energy: Vec<f64>` (`gx * gy` when `energy_on`, empty when off)
   - `e_buf: Vec<f64>` (scratch buffer for `diffuse_energy`, allocated once when `energy_on && e_diffuse > 0.0`)
   - `pub e_stats: EnergyStats`

#### Helper methods on `World`

```rust
/// Add `amount` to cell `c`, capped at `e_max`; returns amount dissipated by cap overflow.
fn add_cell_energy(&mut self, c: usize, amount: f64) -> f64 {
    let space = (self.e_max - self.cell_energy[c]).max(0.0);
    let kept = amount.min(space);
    self.cell_energy[c] += kept;
    amount - kept
}

/// Credit `amount` to molecule `idx`'s private tank (capped at `e_mol_max`); overflow spills to
/// its cell (capped at `e_max`). Returns total dissipated overflow.
fn add_mol_energy(&mut self, idx: usize, amount: f64) -> f64 {
    let space = (self.e_mol_max - self.mols[idx].energy).max(0.0);
    let to_mol = amount.min(space);
    self.mols[idx].energy += to_mol;
    let spill = amount - to_mol;
    if spill > 0.0 {
        let c = self.cell(self.mols[idx].x, self.mols[idx].y);
        self.add_cell_energy(c, spill)
    } else {
        0.0
    }
}

/// Conservative 4-neighbour explicit diffusion on toroidal grid (gx x gy).
fn diffuse_energy(&mut self) {
    let (gx, gy, d) = (self.gx, self.gy, self.e_diffuse);
    for y in 0..gy {
        let up = ((y + gy - 1) % gy) * gx;
        let mid = y * gx;
        let dn = ((y + 1) % gy) * gx;
        for x in 0..gx {
            let l = (x + gx - 1) % gx;
            let r = (x + 1) % gx;
            let c = self.cell_energy[mid + x];
            let nb = self.cell_energy[up + x]
                + self.cell_energy[dn + x]
                + self.cell_energy[mid + l]
                + self.cell_energy[mid + r];
            self.e_buf[mid + x] = c + d * (nb - 4.0 * c);
        }
    }
    std::mem::swap(&mut self.cell_energy, &mut self.e_buf);
}

/// Total energy currently stored in cells + living polymer lengths + molecule tanks.
pub fn total_energy(&self) -> f64 {
    if !self.energy_on { return 0.0; }
    let cells: f64 = self.cell_energy.iter().sum();
    let mols: f64 = self.mols.iter().filter(|m| m.alive)
        .map(|m| m.strand.len() as f64 + m.energy)
        .sum();
    cells + mols
}
```

#### Wiring into existing lifecycle hooks

1. **`World::step()` (top, before molecule loop):**
   ```rust
   if self.energy_on {
       for e in &mut self.cell_energy {
           let add = (self.e_max - *e).max(0.0).min(self.e_influx);
           *e += add;
           self.e_stats.influx += add;
       }
       if self.e_diffuse > 0.0 {
           self.diffuse_energy();
       }
   }
   ```

2. **`World::act_pair()` (around `exec_step`):**
   - Before `exec_step`: if `self.energy_on`, populate `ctx.energy = Some(EnergyStep { mol: own.energy, cell: self.cell_energy[act_cell], ..Default::default() })`.
   - After `exec_step`: if `let Some(es) = ctx.energy`:
     - Write back `self.mols[act].energy = es.mol` and `self.cell_energy[act_cell] = es.cell`.
     - Accumulate `e_stats.spent_mol += es.spent_mol`, `e_stats.spent_cell += es.spent_cell`, `e_stats.indel_delta += es.indel_delta`, `if es.stalled { e_stats.stalls += 1 }`.
     - Update per-species map `e_species[sp_act]` with `(es.spent_mol, es.spent_cell, es.lysed_syms as u64)`.
     - **If `es.lysed_syms > 0`:**
       - `let raw = es.lysed_syms as f64;`
       - If `out == Outcome::PassiveDestroyed`, also capture partner's tank:
         ```rust
         let pas_tank = self.mols[pas].energy;
         self.mols[pas].energy = 0.0; // prevents double-return inside finish()->remove(pas)
         let raw_total = raw + pas_tank;
         ```
         else `let raw_total = raw;`.
       - `let yield_e = raw_total * self.e_lysis;`
       - `let overflow = self.add_mol_energy(act, yield_e);`
       - `self.e_stats.dissip_lysis += (raw_total - yield_e) + overflow;`
       - `self.e_stats.lysis_events += 1; self.e_stats.lysed_syms += es.lysed_syms as u64;`
   - **Important ordering:** Process `es.lysed_syms` and zero `mols[pas].energy` **before** `self.finish(out, ...)` calls `self.remove(pas)`.

3. **`World::remove(idx)` (`src/world.rs:280`):**
   When `self.energy_on`:
   ```rust
   if self.energy_on {
       let c = self.cell(x, y);
       let sym_e = self.mols[idx].strand.len() as f64;
       let tank_e = self.mols[idx].energy;
       let ret = sym_e * self.e_return + tank_e;
       let overflow = self.add_cell_energy(c, ret);
       self.e_stats.dissip_decay += (sym_e * (1.0 - self.e_return)) + overflow;
       self.mols[idx].energy = 0.0;
   }
   ```
   *Double-check:*
   - Normal decay: `strand.len()` returns `E_RETURN * len` + full `tank_e` to the cell.
   - `ActiveDestroyed` (self-cleave at 0): `strand.len()` is already `0`, so only `tank_e` returns to cell (cleaved strand is handled by `place_product` -> zero double-counting).
   - `PassiveDestroyed` via lysis: `strand.len()` is `0` and `tank_e` was already captured & zeroed in `act_pair` -> zero double-counting.

4. **`World::place_product()` (`src/world.rs:552`, when `n == 0` / product lost):**
   ```rust
   if n == 0 {
       if self.energy_on {
           let c = self.cell(x, y);
           let raw = seq.len() as f64;
           let ret = raw * self.e_return;
           let overflow = self.add_cell_energy(c, ret);
           self.e_stats.dissip_lost += (raw - ret) + overflow;
       }
       // ... existing trace + return ...
   }
   ```
   *(If `PARASITEFREE` ever blocks a product while `energy_on`, return `raw * self.e_return` there too.)*

5. **Checkpoints (`src/output.rs` & `src/world.rs::restore`):**
   - On `MOLS` lines: if `w.energy_on`, append ` e={:.17e}` (full f64 precision so resume is bit-exact). Parse optional `e=` tag in `World::restore` (same pattern as `n=` / `pn=`; filter out `e=` inside `parse_pptr`!).
   - After `MOLS`: if `w.energy_on`, write `ENERGY <len>` followed by `cell_energy` values (e.g. one row per `y` of space-separated `{:.17e}` values). In `World::restore`, if `w.energy_on`, read the `ENERGY` block into `w.cell_energy`.
   - When `CELL_ENERGY 0`: checkpoint format is **100% byte-identical** to existing checkpoints.

---

### 2.3 `src/output.rs` & `src/bin/smol.rs` & `src/bin/smol-react.rs`

1. **`energy.tsv` (written when `CELL_ENERGY 1`, flushed every `COPYEVERY`, rotated with `GZIPLOGS`):**
   - Summary row per window:
     `step  mean_ecell  mean_emol  total_e  influx  dissip_decay  dissip_lost  dissip_lysis  indel_delta  spent_mol  spent_cell  stalls  lysis_events  lysed_syms`
   - Optional per-species lysis/funding table `energy_sp.tsv` (only species with `spent_mol > 0 || lysed_syms > 0`, flushed every `COPYEVERY`):
     `step  species  spent_mol  spent_cell  lysed_syms`
     *(Makes F4/F5 functional classification O(1) directly from logs, without re-probing!)*
2. **`smol-react` (`src/bin/smol-react.rs`):**
   - Add `--lysis` flag (`ChemParams.lysis = true`, `energy: Some(EnergyStep { mol: 1e9, cell: 0.0, .. })`) and include `lysed=<N>` in probe output when `--lysis` is set.
   - Enables instant offline probing of any candidate predator sequence (and of Stage 0 Gate 5's hand-built predator test).

---

## 3. Built-in Rust unit test (`src/world.rs` `#[cfg(test)]`)

Add two fast tests under `cargo test`:

1. **`b1_energy_conservation`:**
   - Run a small 25×25 world with `CELL_ENERGY 1`, `LYSIS 1`, `E_INFLUX 0.005`, `E_DIFFUSE 0.05`, `E_RETURN 0.85`, `E_LYSIS 0.85`, `MUTATE 0.0002`, seeded with both the baseline replicase and a synthetic partner-cleaving sequence (`...^F%...`) for 5,000 steps.
   - Track `e0 = w.total_energy()` and cumulative `influx`, `dissip = dissip_decay + dissip_lost + dissip_lysis`, `indel_delta`.
   - Assert `(w.total_energy() - e0 - (influx - dissip + indel_delta)).abs() < 1e-6`.
2. **`b1_no_free_energy_exploit`:**
   - Same world with `E_INFLUX 0.0` (closed box): assert `w.total_energy() <= e0 + indel_delta + 1e-6` at every step (no reaction sequence can create net energy).
3. Both tests also run with `TWOSIDED 1`, so the passive-execution path is covered.

---

## 4. Stage 0 Sanity & Calibration Script (`experiments/part_b/b1_stage0.py`)

Six automated gates run **before** any Stage 1 screen is launched (~1–2 hours total on `aida`):

| Gate | What it tests | Pass criterion |
|---|---|---|
| **G0: Partner cuts in Part A** | Count `%` executions that cut the *partner* (`side[F] == 0`, nascent empty) per 100k steps in evolved Part A states (e.g. base runs at 1M and 2M, a processive small world, `big/classic_400x300` at 9.8M), via a counter in `cleave()` | Not pass/fail: report the rate and the species doing it. The design assumes partner cuts are rare in evolved worlds; if they are common, `LYSIS` changes ordinary dynamics from the first step rather than opening a new niche, and that must be stated in `B1_PLAN.md` (and is a finding in itself) |
| **G1: Byte-identity** | Run `designs/base.conf` (50k steps) with old binary vs. new binary (`CELL_ENERGY 0`) | `sha256sum` identical on `popdy001.dat`, `species.tsv`, `copies.tsv` |
| **G2: Conservation & no-exploit** | `cargo test b1_` + 100k-step check on `energy.tsv` (`E_total` vs. cumulative balance, plus `E_INFLUX 0` decay check) | Max conservation residual `< 1e-5`; `E_INFLUX 0` world declines monotonically in energy |
| **G3: Checkpoint resume** | Run 50k uninterrupted (`CELL_ENERGY 1 LYSIS 1`) vs. 25k + `smol resume` to 50k | Byte-identical `popdy001.dat`, `species.tsv`, `copies.tsv`, `energy.tsv` |
| **G4: Energy-limited calibration** | 10 seeds × 200k steps at `E_INFLUX` $\in \{0.002, 0.005, 0.015\}$ (`E_INIT 80`, `E_MAX 80`, `E_DIFFUSE 0.05`, `E_RETURN 0.85`, `E_LYSIS 0.85`, `E_MOL_MAX 80`) | Identify one `E_INFLUX` where: survival $\ge 8/10$, median occupancy at 200k is **35–70%** (genuinely energy-limited, not 97% space-saturated), and `stalls > 0`. Also report **what a prey molecule is worth**: `E_LYSIS × median length` against median `E_cell` in occupied cells and the trickle a cell receives over one reaction's length. At `E_LYSIS 0.85` eating a 30-mer funds less than one copy of itself, so if a prey's body is small next to the local supply, predation can never pay and a B1 negative would be about parameters, not physics |
| **G5: Predator physics probe** | Hand-built minimal lytic sequence reacted via `smol-react --lysis` against evolved autotrophs, then injected (20 molecules) into 3 calibrated G4 worlds (50k steps, mutation off) | Probe confirms `lysed_syms > 0` + a net-gain self-copy (`--final`); in-world log shows `spent_mol > 0` (proving the physics makes lysis-funded replication possible without seeding predators into Stage 1) |

### Sketch of `experiments/part_b/b1_stage0.py`

```python
#!/usr/bin/env python3
"""Stage 0 sanity & calibration suite for Candidate B1 (ENERGY + LYSIS)."""
import hashlib, os, shutil, subprocess, sys, tempfile
from pathlib import Path

SMOL = Path("./target/release/smol")
BASE_CONF = Path("designs/base.conf")
OUT = Path("experiments/part_b/stage0")

def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def make_conf(base_text: str, overrides: dict) -> str:
    lines = [l for l in base_text.splitlines()
             if not (l.split() and l.split()[0] in overrides)]
    for k, v in overrides.items():
        lines.append(f"{k} {v}")
    return "\n".join(lines) + "\n"

def run_smol(workdir: Path, args: list[str]) -> subprocess.CompletedProcess:
    workdir.mkdir(parents=True, exist_ok=True)
    return subprocess.run([str(SMOL.resolve()), *args], cwd=workdir,
                          capture_output=True, text=True, check=True)

def gate1_byte_identity(baseline_bin: Path):
    base = BASE_CONF.read_text()
    conf = make_conf(base, {"NSTEPS": 50000, "RANDSEED": 18018, "CKPTEVERY": 50000})
    d_old, d_new = OUT / "g1_old", OUT / "g1_new"
    for d in (d_old, d_new):
        if d.exists(): shutil.rmtree(d)
        d.mkdir(parents=True)
        (d / "run.conf").write_text(conf)
    subprocess.run([str(baseline_bin.resolve()), "run", "run.conf"], cwd=d_old, check=True)
    run_smol(d_new, ["run", "run.conf"])
    for fname in ("popdy001.dat", "species.tsv", "copies.tsv"):
        assert sha256(d_old / fname) == sha256(d_new / fname), f"G1 mismatch in {fname}"
    print("G1 PASS: CELL_ENERGY 0 is byte-identical to baseline.")

def gate2_conservation():
    subprocess.run(["cargo", "test", "--release", "b1_"], check=True)
    # Plus verify energy.tsv balance over a 100k run with CELL_ENERGY 1 LYSIS 1
    base = BASE_CONF.read_text()
    d = OUT / "g2_balance"
    if d.exists(): shutil.rmtree(d)
    d.mkdir(parents=True)
    (d / "run.conf").write_text(make_conf(base, {
        "NSTEPS": 100000, "RANDSEED": 18018, "COPYEVERY": 5000, "CKPTEVERY": 100000,
        "CELL_ENERGY": 1, "LYSIS": 1, "E_INIT": 80, "E_MAX": 80,
        "E_INFLUX": 0.005, "E_DIFFUSE": 0.05, "E_RETURN": 0.85, "E_LYSIS": 0.85, "E_MOL_MAX": 80,
    }))
    run_smol(d, ["run", "run.conf"])
    rows = [l.split("\t") for l in (d / "energy.tsv").read_text().splitlines() if l and not l.startswith("step")]
    # Columns: step, mean_ecell, mean_emol, total_e, influx, d_decay, d_lost, d_lysis, indel, ...
    e0 = 125 * 100 * 80.0 + 121 * 64.0  # initial cell energy + 121 seed replicases of len 64
    cum = 0.0
    max_err = 0.0
    for r in rows:
        total_e = float(r[3])
        influx, d_dec, d_lost, d_lys, indel = map(float, r[4:9])
        cum += influx - (d_dec + d_lost + d_lys) + indel
        max_err = max(max_err, abs((total_e - e0) - cum))
    assert max_err < 1e-4, f"G2 FAIL: max energy balance error = {max_err}"
    print(f"G2 PASS: conservation error <= {max_err:.2e} over 100k steps.")

def gate3_resume():
    base = BASE_CONF.read_text()
    common = {
        "RANDSEED": 18018, "COPYEVERY": 1000, "CKPTEVERY": 25000, "KEEPCKPT": 5,
        "CELL_ENERGY": 1, "LYSIS": 1, "E_INIT": 80, "E_MAX": 80,
        "E_INFLUX": 0.005, "E_DIFFUSE": 0.05, "E_RETURN": 0.85, "E_LYSIS": 0.85, "E_MOL_MAX": 80,
    }
    d_full, d_res = OUT / "g3_full", OUT / "g3_res"
    for d in (d_full, d_res):
        if d.exists(): shutil.rmtree(d)
        d.mkdir(parents=True)
    (d_full / "run.conf").write_text(make_conf(base, {**common, "NSTEPS": 50000}))
    (d_res / "run.conf").write_text(make_conf(base, {**common, "NSTEPS": 25000}))
    run_smol(d_full, ["run", "run.conf"])
    run_smol(d_res, ["run", "run.conf"])
    run_smol(d_res, ["resume", "checkpoint_25000.txt.gz", "--nsteps", "50000"])
    for fname in ("popdy001.dat", "species.tsv", "copies.tsv", "energy.tsv"):
        assert sha256(d_full / fname) == sha256(d_res / fname), f"G3 resume mismatch in {fname}"
    print("G3 PASS: resumed ENERGY+LYSIS run is byte-identical.")

def gate4_calibration():
    # Launch 10 seeds x 3 E_INFLUX levels (30 runs x 200k steps, ~10 min on aida with 10 workers)
    # Report per E_INFLUX: survival/10, median occupancy at 200k, median mean_ecell, median stalls/1k,
    # median lysis_events/1k. Select the level giving >=8/10 survival and 35-70% occupancy.
    ...
```

---

## 5. What happens right after Stage 0 passes

Once G0 is reported and Gates 1–5 pass and a single calibrated `E_INFLUX` is locked in:
1. Commit `experiments/part_b/B1_PLAN.md` fixing the Stage 1 parameters, sample size (30 small worlds to 2M steps + 1 big 300×200 world to 5M steps, `SPECIESFORGET 1`, `OFFSPRINGLOG 1`, `GZIPLOGS 1`), **for each of the three arms** (baseline, energy only, full B1); the subset continued to 10M before any negative is recorded (10 small worlds + the big world per arm); functional-class census thresholds (F4/F5/F6 from [part_b.md](part_b.md), scored on net gain with `smol-react --final`); predictions that distinguish the physics hypothesis from the evolvability alternative (part_b.md section 1); and the 1-day stop/pivot rule.
2. Launch Stage 1 on `aida` (Part A closed 1 Dec).
