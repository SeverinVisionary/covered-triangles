#!/bin/bash
# verify.sh WORKDIR [quick]      checks everything the theorems need; needs Linux with bash, GNU g++, Python 3 and the Python package mpmath
# quick: the lists of types for 12, 13 and 14 discs are not made again; the stored ones are used (about 5 minutes; the full run takes 1 to 2 hours on 4 cores)
# The last line is "VERIFY: ALL OK" or "VERIFY: NOT ALL OK". An unfinished run can be started again with the same WORKDIR.
cd "$(dirname "$0")" || exit 1; W=${1:?usage: verify.sh WORKDIR [quick]}; J=${JOBS:-$(nproc 2>/dev/null || echo 4)}; mkdir -p "$W"; W=$(cd "$W" && pwd); B=$W/bin; mkdir -p "$B"; bad=0; sizes=""
fail() { echo "FAILED: $*"; bad=1; }
python3 -I -c "import mpmath" || { echo "python3 -I cannot import mpmath (a package installed with --user is not seen)"; exit 1; }
echo "== 6 and 7 triangles"; (cd triangles && ./run.sh > "$W/triangles.txt" 2>&1) || fail triangles; grep -v "exit" "$W/triangles.txt" | head -14; tail -n 1 "$W/triangles.txt"
cd discs || exit 1
for p in lists_a lists_b certificates_b; do g++ -O2 -std=c++17 -pthread -w -o "$B/$p" $p.cpp || exit 1; done; g++ -O3 -march=native -std=c++17 -pthread -w -o "$B/make_certificates" make_certificates.cpp || exit 1
lists() { # n p q: the list of types by both programs, compared
  n=$1; if [ ! -f "$W/types$n" ] || [ ! -f "$W/lists_b$n.txt" ]; then
    "$B/lists_a" $1 $2 $3 $J "$W/t_a$n" > "$W/lists_a$n.txt" || fail "lists_a, $n discs"; "$B/lists_b" $1 $2 $3 $J "$W/types${n}b" > "$W/lists_b$n.txt" || fail "lists_b, $n discs"
    cmp "$W/t_a$n" "$W/types${n}b" && mv "$W/t_a$n" "$W/types$n" || fail "the two lists for $n discs differ"; fi
  cat "$W/lists_a$n.txt" "$W/lists_b$n.txt"; grep -q " OK$" "$W/lists_a$n.txt" && grep -q " OK$" "$W/lists_b$n.txt" || fail "lists, $n discs"; }
echo "== known sizes: just below the known radius every type must have a certificate"
while read -r n p q; do sizes="$sizes $n"; lists $n $p $q; "$B/make_certificates" $n $p"e-$((${#q} - 1))" "$W/types$n" "$W/cert$n" "$W/open$n" $J > "$W/make$n.txt"
  python3 -I certificates_a.py $n $p/$q "$W/types$n" "$W/cert$n" | tail -n 1 | grep "^VERIFIED" || fail "certificates_a, $n discs"; "$B/certificates_b" $n $p $q "$W/types$n" "$W/cert$n" | tail -n 1 | grep "^VERIFIED" || fail "certificates_b, $n discs"
done <<< "1 57735 100000
2 49999 100000
3 28867 100000
4 267949 1000000
5 2499999 10000000
6 19245 100000
7 185251 1000000
8 176992 1000000
9 1666666 10000000
10 1443375 10000000"
[ $bad = 0 ] || { echo "a known case fails, so the long runs are not started"; echo "VERIFY: NOT ALL OK"; exit 1; }
echo "== 11 to 14 discs"
while read -r n p q; do sizes="$sizes $n"; C=certificates/n$n; echo "-- $n discs"
  if [ $n != 11 ] && [ "$2" = quick ]; then gunzip -kc certificates/types$n.txt.gz > "$W/types$n"; echo "$n discs: stored list of $(wc -l < "$W/types$n") types (not made again in this quick run)"
  else lists $n $p $q; gunzip -kc certificates/types$n.txt.gz | cmp - "$W/types$n" && echo "same as the stored list" || fail "stored list, $n discs"; fi
  if [ -f certificates/cert$n.txt.gz ]; then gunzip -kc certificates/cert$n.txt.gz > "$W/cert$n"; else "$B/make_certificates" $n 0.$p "$W/types$n" "$W/cert$n" "$W/open$n" $J; fi
  lo=$(awk '/rlo/{print $2}' ${C}_bounds.txt); hi=$(awk '/rhi/{print $2}' ${C}_bounds.txt); k=$(cut -d' ' -f1 ${C}_low.txt)
  python3 -I certificates_a.py $n $p/$q "$W/types$n" "$W/cert$n" ${C}_low.txt $lo | cut -c1-200 | tee "$W/r"; grep -q "^VERIFIED" "$W/r" || fail "certificates_a, $n discs"
  "$B/certificates_b" $n $p $q "$W/types$n" "$W/cert$n" $k | tee "$W/r"; grep -q "^VERIFIED" "$W/r" || fail "certificates_b, $n discs"
  python3 -I certificates_c.py "$W/types$n" ${C}_low.txt $lo || fail "lower end, second program, $n discs"
  python3 -I making/word2tri.py "$W/types$n" $k | cmp - ${C}_type.txt && echo "the type of the last step is line $k of the list" || fail "last type, $n discs"
  python3 -I exact_a.py ${C}_type.txt ${C}_optimum.json "$W/types$n" $k | tee "$W/r"; grep -q "is line $k of" "$W/r" && grep -q "^VERIFIED" "$W/r" || fail "exact_a, $n discs"
  python3 -I exact_b.py ${C}_type.txt 0 ${C}_optimum.json ${C}_bounds.txt "$W/types$n" $k | tee "$W/r"; grep -q "is line $k of" "$W/r" && grep -q "PROGRAM: VERIFIED" "$W/r" || fail "exact_b, $n discs"
  python3 -I covering_a.py ${C}_up.json $hi $n || fail "covering_a, $n discs"; python3 -I covering_b.py ${C}_up.json ${C}_bounds.txt $n || fail "covering_b, $n discs"
done <<< "11 14106 100000
12 13733 100000
13 13267 100000
14 12752 100000"
echo "== damaged files"; ./damaged.sh "$B" "$W" | tee "$W/damaged.txt" | tail -n 1; grep -q "ALL AS EXPECTED" "$W/damaged.txt" || fail "damaged files"
[ "$sizes" = " 1 2 3 4 5 6 7 8 9 10 11 12 13 14" ] || fail "sizes done:$sizes"
[ $bad = 0 ] && echo "VERIFY: ALL OK" || { echo "VERIFY: NOT ALL OK"; exit 1; }
