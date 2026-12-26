#!/bin/bash
# damaged.sh BIN WORK      planted errors; every line must end in "caught". BIN: the compiled programs, WORK: the lists and certificates made by verify.sh
cd "$(dirname "$0")" || exit 1; B=$1; D=$2; T=$(mktemp -d); bad=0
must_fail() { name=$1; shift; if "$@" > "$T/out" 2>&1; then echo "$name: NOT CAUGHT"; bad=1; else echo "$name: caught"; fi; }
must_pass() { name=$1; shift; if "$@" > "$T/out" 2>&1; then echo "$name: accepted"; else echo "$name: REFUSED"; bad=1; fi; }
a() { python3 -I certificates_a.py 8 "$1" "$2" "$3"; }; b() { "$B/certificates_b" 8 "$1" 1000000 "$2" "$3"; }
A=$D/types8; K=$D/cert8; nl=$(wc -l < "$A")
for z in a b; do [ $z = a ] && r=0.176992 || r=176992
  must_pass "program $z, nothing damaged" $z $r "$A" "$K"
  sed 20d "$K" > "$T/k";                                   must_fail "program $z, one type without certificate" $z $r "$A" "$T/k"
  sed 20p "$K" > "$T/k";                                   must_fail "program $z, one certificate twice" $z $r "$A" "$T/k"
  awk 'NR==20{$5=$5+1}1' "$K" > "$T/k";                    must_fail "program $z, one force changed by 1" $z $r "$A" "$T/k"
  awk 'NR==20{for(i=2;i<=NF;i++)$i=0}1' "$K" > "$T/k";     must_fail "program $z, all forces 0" $z $r "$A" "$T/k"
  awk 'NR==20{$1=20}NR==21{$1=19}1' "$K" > "$T/k";         must_fail "program $z, certificates of two types exchanged" $z $r "$A" "$T/k"
  awk 'NR==20{s=$1;gsub(/k/,"j",s);if(s==$1)s=substr($1,1,length($1)-1)"d";$1=s}1' "$A" > "$T/a"; must_fail "program $z, one letter of a word changed" $z $r "$T/a" "$K"
  [ $z = a ] && r=0.176993 || r=176993;                    must_fail "program $z, radius above the known covering of 8" $z $r "$A" "$K"
done
head -n 3 "$K" > "$T/low"; tail -n +4 "$K" > "$T/k"; must_fail "program a, three types with certificates only for a smaller radius" python3 -I certificates_a.py 8 0.176992 "$A" "$T/k" "$T/low" 0.001
awk 'NR==20{$5=$5+1}1' "$K" > "$T/k"; must_pass "program c, nothing damaged" python3 -I certificates_c.py "$A" "$K" 0.176992; must_fail "program c, one force changed by 1" python3 -I certificates_c.py "$A" "$T/k" 0.176992
# lists: a lost branch must show in Tutte's number, a wrong distance test in the comparison of the two lists
sed "$((nl / 2))d" "$A" > "$T/a"; must_fail "one type missing in one of the two lists" cmp "$T/a" "$D/types8b"
plant() { sed "$2" "$1" > "$T/e.cpp"; cmp -s "$1" "$T/e.cpp" && { echo "NOT PLANTED: $2"; bad=1; }; g++ -O2 -std=c++17 -pthread -w -o "$T/e" "$T/e.cpp" || bad=1; }
Q="8 176992 1000000 2"
plant lists_a.cpp 's/for (int j = 2; j < h.k; j++) {/for (int j = 2; j < h.k - (h.k == 6); j++) {/'; must_fail "lists_a with a lost branch" "$T/e" $Q "$T/o"
plant lists_b.cpp 's/for (int j = 1; j < k - 1; j++) {/for (int j = 1; j < k - 1 - (k == 6); j++) {/'; must_fail "lists_b with a lost branch" "$T/e" $Q "$T/o"
plant lists_b.cpp 's/if (ny \&\& (r.nb/if (ny \&\& (j != 2 || k != 5) \&\& (r.nb/'; must_fail "lists_b that allows some double edges" "$T/e" $Q "$T/o"
plant lists_a.cpp 's/3LL \* Q \* Q/4LL * Q * Q/'; "$T/e" 9 1666666 10000000 4 "$T/o" > /dev/null; must_fail "distance to a side taken as 1 instead of sqrt(3)/2 (9 discs)" cmp "$T/o" "$D/types9"
# (for 11 discs this error would change nothing: the paths have even length and 7.09 and 6.14 both round up to 8)
# the last step
for n in 11 12 13 14; do C=certificates/n$n; [ -f ${C}_optimum.json ] || continue
python3 -I - $n "$T" <<'P'
import json, sys
n, t = sys.argv[1:]
for k in range(3):
    J = json.load(open("certificates/n%s_optimum.json" % n)); V = J[0]["vars"]; i = next(i for i, (a, v) in enumerate(V) if a[0] == "m")
    if k == 0: V[i][1] = "-" + V[i][1]
    if k == 1: V[0][1] = V[0][1][:20]
    if k == 2 and not J[0]["loose_discs"]: continue
    if k == 2: J[0]["loose_discs"][0][1][0] += 0.05
    json.dump(J, open("%s/o%d_%s.json" % (t, k, n), "w"))
P
  lo=$(awk '/rlo/{print $2}' ${C}_bounds.txt); hi=$(awk '/rhi/{print $2}' ${C}_bounds.txt)
  for z in a b; do ex() { if [ $z = a ]; then python3 -I exact_a.py ${C}_type.txt "$1"; else python3 -I exact_b.py ${C}_type.txt 0 "$1" ${C}_bounds.txt; fi; }
    must_pass "$n discs, exact_$z, nothing damaged" ex ${C}_optimum.json
    must_fail "$n discs, exact_$z, one multiplier with the wrong sign" ex "$T/o0_$n.json"; must_fail "$n discs, exact_$z, one coordinate cut to 18 decimals" ex "$T/o1_$n.json"
    [ -f "$T/o2_$n.json" ] && must_fail "$n discs, exact_$z, loose disc put too far away" ex "$T/o2_$n.json"; done
  must_pass "$n discs, covering_a, nothing damaged" python3 -I covering_a.py ${C}_up.json "$hi" $n; must_fail "$n discs, covering_a, one disc more than allowed" python3 -I covering_a.py ${C}_up.json "$hi" $((n - 1))
  must_pass "$n discs, covering_b, nothing damaged" python3 -I covering_b.py ${C}_up.json ${C}_bounds.txt $n; must_fail "$n discs, covering_b, one disc more than allowed" python3 -I covering_b.py ${C}_up.json ${C}_bounds.txt $((n - 1))
  must_fail "$n discs, covering claimed for the lower end of the interval" python3 -I covering_a.py ${C}_up.json "$lo"
  if [ -f "$D/types$n" ]; then k=$(cut -d" " -f1 ${C}_low.txt); must_pass "$n discs, program c, nothing damaged" python3 -I certificates_c.py "$D/types$n" ${C}_low.txt "$lo"
    must_pass "$n discs, exact_a with the list" python3 -I exact_a.py ${C}_type.txt ${C}_optimum.json "$D/types$n" $k; must_fail "$n discs, exact_a, wrong line of the list" python3 -I exact_a.py ${C}_type.txt ${C}_optimum.json "$D/types$n" $((k + 1))
    must_fail "$n discs, lower bound claimed at the upper end of the interval" python3 -I certificates_c.py "$D/types$n" ${C}_low.txt "$hi"; fi
done
[ $bad = 0 ] && echo "DAMAGED FILES: ALL AS EXPECTED" || { echo "DAMAGED FILES: SOMETHING UNEXPECTED"; exit 1; }
