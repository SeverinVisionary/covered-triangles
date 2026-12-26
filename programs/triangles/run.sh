#!/bin/bash
# Runs every check and control, 4 at a time (a few seconds).  Needs python3 and g++.  Prints TRIANGLES: ALL AS EXPECTED at the end or fails.
cd "$(dirname "$0")" || exit 1
W=$(mktemp -d); g++ -O2 -o "$W/b" check_b.cpp || exit 1
A="python3 -I check_a.py"; B="$W/b"; J=(); X=()
job() { J+=("$2"); X+=("$1"); }                       # expected exit code, command
for c in "$A" "$B"; do
  for t in n3_known n5_known n6_first n6_second n7; do job 0 "$c tables/$t.txt"; done
  job 0 "$c covering"
  # controls: a covering exists, so nothing may be proved
  job 1 "$c tables/n6_first.txt 2333/1000"; job 1 "$c tables/n6_second.txt 2333/1000"; job 1 "$c tables/n7.txt 2499/1000"; job 1 "$c tables/n3_known.txt 1499/1000"
  job 1 "$c tables/n6_first.txt 7/3 7"; job 1 "$c tables/n7.txt 5/2 8"; job 1 "$c tables/n3_known.txt 3/2 4"
done
# planted defects.  weight: one weight of n7 lowered by 1 (its margin is only 1).  keys: weight on the six key points only, which six open tiles do cover,
# so 6 of 6 must not count as a proof (tests the strict <).  moved, larger: a covering tile moved by one grid step, a big triangle one step too large.
sed 's/^1 3 6 3$/1 3 6 2/' tables/n7.txt > "$W/weight.txt"
printf '6 14 7 3 2\n0 0 14 1\n0 7 7 1\n' > "$W/keys.txt"
sed 's/8,8+/8,9+/' coverings.txt > "$W/moved6"; sed 's/4,8+/4,9+/' coverings.txt > "$W/moved7"
sed 's/ 28 12 / 29 12 /;s/ 20 8 / 21 8 /' coverings.txt > "$W/larger"
for c in "$A" "$B"; do
  job 1 "$c $W/weight.txt"; job 1 "$c $W/keys.txt"; for f in moved6 moved7 larger; do job 1 "$c covering $W/$f"; done
done
for i in "${!J[@]}"; do
  ( timeout 100 ${J[$i]} > "$W/$i.out" 2>&1; echo $? > "$W/$i.code" ) &
  (( (i+1) % 4 == 0 )) && wait
done; wait
bad=0
for i in "${!J[@]}"; do r=$(cat "$W/$i.code"); [ "$r" = "${X[$i]}" ] && s=ok || { s=UNEXPECTED; bad=1; }; echo "[$s, exit $r]"; cat "$W/$i.out"; done
[ $bad = 0 ] && echo "TRIANGLES: ALL AS EXPECTED: ${#J[@]} runs" || { echo "TRIANGLES: SOMETHING UNEXPECTED"; exit 1; }
