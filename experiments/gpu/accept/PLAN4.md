# smol-gpu acceptance test 4: crash recovery with the fixed trim_logs.py (plan, 5 Dec)

Fixed before the runs. Test 3 showed recovery is exact for the gzip logs and checkpoints but that
`tools/trim_logs.py` left the crashed run's rows in energy.tsv, energy_sp.tsv and grid.snap. The
tool now trims those too (by row and by frame). This test repeats the crash with every file
compared, and across the two programs.

World and crash: as test 3a (`designs/base.conf` + B1 settings, seed 21021, 300k, GZIPLOGS,
COPYEVERY 1000, CKPTEVERY 50000, KEEPCKPT 3, SNAPEVERY 10000; no SPECIESFORGET/OFFSPRINGLOG);
SIGKILL at step 170000; `trim_logs.py RUN 150000`; resume from checkpoint_150000 to 300k with
stdout to a new file. Variants (run with / resumed with): GPU/GPU, CPU/CPU, GPU/CPU, CPU/GPU.

Reference: test 3a's uninterrupted GPU run `t23/t3a/S` (identical to the CPU by tests 1-2).

**Pass:** in every variant, every file of the reference matches (gz decompressed): popdy, species,
copies, energy.tsv, energy_sp.tsv, grid.snap, the checkpoints at 200k-300k, and stdout
reconstructed as the crashed run's lines up to step 150000 followed by the resumed run's
(steps/s masked). Extra files allowed: the crashed run's checkpoints at or before 150000 and the
*.trimmed_tail files.
