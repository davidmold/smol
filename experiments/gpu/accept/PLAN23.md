# smol-gpu acceptance tests 2 and 3 (plan, 5 Dec)

Fixed before the runs. Binaries: `~/smol-gpu/target/release/{smol-gpu,smol}` (branch gpu, c141ff1;
the CPU `smol` there is output-identical to main). Script: `test23.sh`; comparison: `compare23.py`.

## Test 2: the big B1 world over a long window

`big_b1` (400x300, energy + LYSIS 2) resumed from its 10.0M checkpoint for 200k steps (10x the
build-out gate B4(b)), with its own logging (SPECIESFORGET, OFFSPRINGLOG, GZIPLOGS, COPYEVERY 1000,
CKPTEVERY 100000, LIVEEVERY 10000), its `species.tsv.gz` copied in. CPU: `smol resume ...
--set PHASED=1 --set THREADS=8`; GPU: `smol-gpu resume ... --set PHASED=1 --set THREADS=8`.
**Pass:** every output file identical (gz decompressed), stdout identical with steps/s masked.

## Test 3: a hard crash, then the standard recovery

World: `designs/base.conf` + the B1 settings, seed 21021, 300k steps, GZIPLOGS, COPYEVERY 1000,
CKPTEVERY 50000, KEEPCKPT 3, SNAPEVERY 10000. Recovery procedure as for any crashed run:
`tools/trim_logs.py RUN 150000`, then `resume checkpoint_150000.txt.gz` to 300k, stdout to a new
file. The crash: SIGKILL as soon as stdout shows step 170000.

- **3a, exactness of recovery** (without SPECIESFORGET/OFFSPRINGLOG, whose resume relabels
  species ids, findings 40): GPU straight to 300k (S) vs GPU crashed and recovered (K).
  **Pass:** every gzip log and every checkpoint that S has is identical in K.
- **3b, same recovery on GPU and CPU** (with SPECIESFORGET and OFFSPRINGLOG, as real runs):
  GPU crashed and recovered vs CPU (PHASED 1) crashed and recovered. **Pass:** every gzip log and
  every checkpoint written after the resume identical.

Reported, not tested: what the crash leaves in files trim_logs.py does not handle (plain-text
appended files such as energy.tsv, energy_sp.tsv, grid.snap, stdout; leftover checkpoints), so
the recovery procedure can be completed if needed.
