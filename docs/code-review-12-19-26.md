# smol CPU review — reproducibility and configuration

Static review of [davidmold/smol](https://github.com/davidmold/smol) at source revision `adeec4b`. No tests were run. The checks below describe how to reproduce each finding. The impact on past experiments is unknown.

## 1. A resumed reaction can lose its ability to undo writes

With `DISPLACE 1` and `DISPLACE_RESTORE 1`, the simulator saves both strands at bind time in `World.snap`. The checkpoint records the current strands but omits those originals. After resume, displacement of a pair that was already bound skips the rollback because the map lookup fails. This can change the subsequent simulation.

**Check** — Checkpoint a bound pair after a write. Force the same successful displacement in both the uninterrupted and restored worlds. Compare both strands immediately afterwards.

[world.rs L1312–1321](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/world.rs#L1312-L1321) · [world.rs L1359–1362](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/world.rs#L1359-L1362) · [output.rs L459–501](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/output.rs#L459-L501)

## 2. SPECIESFORGET drops recent species too early on resume

The normal sweep retains live species plus any IDs created since the previous sweep. The CLI restores only live IDs when `SPECIESFORGET 1` is enabled. A recently extinct sequence can therefore get a new ID on resume while keeping its old ID in an uninterrupted run. This can split a species history in the logs.

**Check** — Create a species and let it disappear between two checkpoints. Reintroduce its sequence just after the second checkpoint in both branches and compare IDs. The existing phased test copies the registry directly, bypassing the CLI loader.

[world.rs L672–682](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/world.rs#L672-L682) · [bin/smol.rs L84–94](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/bin/smol.rs#L84-L94) · [world/phased.rs L1199–1202](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/world/phased.rs#L1199-L1202)

## 3. Missing or incomplete species logs silently change IDs

The CLI reads species logs from the working directory. If neither file opens, it proceeds with an empty registry. A read error can also leave a partial registry. The checkpoint preserves the next ID but cannot supply all historical sequence-to-ID mappings. A previously known sequence can then be registered again.

**Check** — With forgetting disabled, resume once with the matching species log and once with just the checkpoint in a clean directory. Compare IDs when a known sequence is produced again.

[output.rs L355–381](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/output.rs#L355-L381) · [bin/smol.rs L84–94](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/bin/smol.rs#L84-L94) · [world.rs L654–666](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/world.rs#L654-L666)

## 4. Distinct RANDSEED values can start identical runs

The config parser converts `RANDSEED` through `f64` before casting to `u64`. Large adjacent integers can round to the same seed, undermining independence between runs.

**Check** — Parse `9007199254740992` and `9007199254740993` in separate configs. Both yield the first value. The CLI's `--reseed` uses integer parsing.

[config.rs L246–249](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/config.rs#L246-L249) · [config.rs L496–501](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/config.rs#L496-L501) · [bin/smol.rs L20–22](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/bin/smol.rs#L20-L22)

## 5. Zero output intervals panic at runtime

The parser accepts zero for `POPDYEVERY`, `SNAPEVERY`, `COPYEVERY` and `CKPTEVERY`. The CPU loop uses each as a remainder divisor without a zero guard. Nearby `LIVEEVERY` explicitly supports zero, making this easy to misconfigure.

**Check** — Run a valid one-step config with each interval set to zero individually. Each should either fail validation clearly or disable the corresponding output without panicking.

[config.rs L498–503](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/config.rs#L498-L503) · [bin/smol.rs L135–154](https://github.com/davidmold/smol/blob/adeec4b148496c00e29c16fb2dde102203932d9f/src/bin/smol.rs#L135-L154)

## Resolution (19 Dec 2026, branch `review-fixes`)

All five confirmed and fixed. None affects the Tango results: Tango runs use neither DISPLACE nor
SPECIESFORGET, its seeds are below 2^53, its intervals are non-zero, and the 91 survivor resumes
(t2x, 1.5M -> 2M) were checked directly: all 29.9M species rows written after the resume have the
same id as in the original runs.

1. Checkpoints with DISPLACE end with a `DSNAP` block (each bound pair's bind-time strands).
2. The SPECIESFORGET sweep now comes before the checkpoint, which ends with
   `FORGET cutoff n id...`; resume rebuilds the registry exactly (smol and smol-gpu). Older
   checkpoints keep the previous rule (live species only).
3. `read_species` errors if the log lacks an id the resumed registry needs (from the log's
   first id up) and warns if there is no species log at all (knockout directories).
4. Seeds (`RANDSEED`, `*_SEED`) are parsed as exact integers.
5. `POPDYEVERY`, `SNAPEVERY`, `COPYEVERY`, `CKPTEVERY` below 1 are rejected.

Checks (`experiments/review/`): `resume_gate.sh` (straight run vs stop-and-resume; main fails
DISPLACE and SPECIESFORGET, the fix passes all; on smol-gpu too), `gpu_gate.sh` (smol-gpu resume,
default output identical to the validated build, SPECIESFORGET under `--check`); CPU default and
PHASED 1 output byte-identical to main; DISPLACE/SPECIESFORGET runs differ only by the appended
checkpoint lines; unit tests for 3-5. A resume stopped off a checkpoint step splits one
copies.tsv window into two rows (existing end-of-run flush, not changed here).
