#!/bin/bash
# finish s18018 criterion-2 removal arms (the first attempt hit the shell's argument-length limit)
B=~/smol/runs/partb; O=$B/crit2/s18018_6000000; CK=$B/b1/b1/s18018/checkpoint_6000000.txt.gz; P=~/smol-src/experiments; NEW=~/smol-src/target/release/smol
while [ ! -f $O/DONE ]; do sleep 30; done
for r in 1 2 3; do
  python3 $P/ckpt_remove.py $CK $O/prey_r$r/checkpoint_6000000.txt.gz --species-file $O/prey_species.txt > $O/prey_r$r/removed.txt
  N=$(grep -o "removed [0-9]*" $O/prey_r$r/removed.txt | grep -o "[0-9]*")
  python3 $P/ckpt_remove.py $CK $O/rand_r$r/checkpoint_6000000.txt.gz --random $N --seed $r > $O/rand_r$r/removed.txt
done
ls -d $O/prey_r? $O/rand_r? | xargs -P 6 -I{} bash -c "cd {} && r=\$(basename {} | grep -o '[0-9]$') && $NEW resume checkpoint_6000000.txt.gz --reseed \$r --nsteps 6100000 > out.txt 2>&1"
touch $O/DONE2
