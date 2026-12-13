#!/bin/bash
# Section 23's measures for the PFSTRICT 1 rerun of the pf arm (pfree/pfs, seeds 201-210), with
# section 23's ctl and pf arms measured again by the same scripts alongside (aida's
# ~/smol/runs/complexity.py and expo_dir.py, as section 23). Waits for pfree/pfs/done.
# Outputs: ~/smol/runs/pfree/pfs_{complexity,expo,survival}.txt, marker pfree/pfs_meas.done
cd ~/smol/runs
until [ -e pfree/pfs/done ]; do sleep 60; done
V=~/smol/runs/pfsview; mkdir -p $V
ln -sfn ../pfree/ctl $V/ctl; ln -sfn ../pfree/pf $V/pf; ln -sfn ../pfree/pfs $V/pfs
python3 complexity.py pfsview > pfree/pfs_complexity.txt 2>&1
python3 expo_dir.py "~/smol/runs/pfsview/*/s*" > pfree/pfs_expo.txt 2>&1
for d in pfsview/*/s*; do echo "$d $(tail -1 $d/log.txt | grep -oE 'EXTINCT at step [0-9]+|^Step [0-9]+')"; done > pfree/pfs_survival.txt
for d in pfsview/pf*/s*; do
  awk -v d=$d '/^Step/ {for(i=1;i<=NF;i++){if($i=="blocked")b+=$(i+1)}} END{print d, b}' $d/log.txt
done > pfree/pfs_blocked.txt
date > pfree/pfs_meas.done
