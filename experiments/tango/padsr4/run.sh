#!/bin/bash
# padsr4 screen: each molecule alone (no shared RNG stream): exact 200 seeds in 1111 and 2222,
# plain-start 81-condition screen, single-mutant robustness in 1111.
cd "$(dirname "$0")/.."
R=/home/davidmold/projects/smol/target/release/smol-react
SR4='$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH'
mapfile -t PAD < padsr4/mols.txt
MOLS=("sr4=$SR4" "${PAD[@]}")
for m in "${MOLS[@]}"; do
  n=${m%%=*}
  for c in 1111 2222; do python3 minmod.py $R exact plain $c 200 "$m" | grep exact; done
  python3 minmod.py $R screen padsr4/screen.$n.tsv plain "$m" | tail -n +2 | grep -v done
  echo "screen $n"
done
python3 robust.py mutants $R 1111 padsr4 "${MOLS[@]:1}" | tail -n 8
echo done
