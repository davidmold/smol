#!/bin/bash
# DevPulse gate for the Tango long runs (survival and disk only). Prints only on an event since the
# last call: a batch status / ERROR / final "done" in launch.log, a change in any arm's worlds with
# molecules, disk < 100 GB, no step progress since the last call, or ssh failure. Silent otherwise.
S=~/.cache/tango_long_watch; mkdir -p $(dirname $S)
out=$(timeout 60 ssh aida 'bash ~/gpuruns/tango/t2long/watch.sh; echo ---; grep -E "status|ERROR|^done" ~/gpuruns/tango/t2long/launch.log' 2>&1) || true
[ -n "$out" ] || { echo "watch: ssh to aida failed"; exit 0; }
cur=$(echo "$out" | grep -E '^I2R.W2F2:' | sed 's/, steps.*//')
ev=$(echo "$out" | sed -n '/^---$/,$p' | grep -v '^---$')
step=$(echo "$out" | grep -E '^I2R.W2F2:' | sed 's/.*\.\. //' | sort -n | tail -n 1)
disk=$(echo "$out" | head -n 1 | sed 's/.*disk free \([0-9]*\)G.*/\1/')
prev_cur=$(cat $S.cur 2>/dev/null); prev_ev=$(cat $S.ev 2>/dev/null); prev_step=$(cat $S.step 2>/dev/null)
msg=""
[ "$cur" != "$prev_cur" ] && [ -n "$prev_cur" ] && msg="$msg\nsurvival changed"
[ "$ev" != "$prev_ev" ] && [ -n "$ev" ] && msg="$msg\nlaunch.log events"
[ -n "$disk" ] && [ "$disk" -lt 100 ] 2>/dev/null && msg="$msg\ndisk below 100 GB"
[ -n "$prev_step" ] && [ "$step" = "$prev_step" ] && [ -z "$ev" ] && msg="$msg\nno progress since last check"
echo "$cur" > $S.cur; echo "$ev" > $S.ev; echo "$step" > $S.step
[ -n "$msg" ] && { echo -e "${msg#\\n}"; echo "$out"; }
exit 0
