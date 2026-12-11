#!/usr/bin/env bash
# Test suite for immanc 5.1.   Usage: tests/run_tests.sh [path/to/immanc]
# (Regression against the 1998 binary is separate: tests/regress_release5.sh.)
set -u
here=$(cd "$(dirname "$0")" && pwd)
prog=$(cd "$(dirname "${1:-$here/../immanc}")" && pwd)/$(basename "${1:-immanc}")
d=$here/data
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
pass=0; fail=0
ok()  { echo "PASS  $1"; pass=$((pass + 1)); }
bad() { echo "FAIL  $1"; fail=$((fail + 1)); }
# paths typed at the interactive prompts must be native (MSYS converts only arguments)
native() { if command -v cygpath >/dev/null 2>&1; then cygpath -m "$1"; else printf '%s' "$1"; fi; }
same() { if cmp -s "$2" "$3"; then ok "$1"; else bad "$1"; diff "$2" "$3" | head -6; fi; }

# expect_error DESCRIPTION 'MESSAGE REGEX' immanc-args...   (input via $tmp/in.txt where used)
expect_error() {
  local desc=$1 re=$2; shift 2
  if "$prog" "$@" >"$tmp/out" 2>"$tmp/err"; then bad "$desc (exit status 0)"; return; fi
  if grep -Eq -e "$re" "$tmp/err"; then ok "$desc: $(head -1 "$tmp/err")"
  else bad "$desc: unexpected message: $(head -1 "$tmp/err")"; fi
}

echo "== input handling"
"$prog" -i "$d/example_crlf.txt" -g 2 -n 1000 -d -c t > "$tmp/crlf.out"
"$prog" -i "$d/example_lf.txt"   -g 2 -n 1000 -d -c t > "$tmp/lf.out"
same "CRLF input gives the same output as LF input" "$tmp/crlf.out" "$tmp/lf.out"
grep -q "Analyses of data for 4 individuals and 2 polymorphisms" "$tmp/crlf.out" \
  && ok "CRLF input: 4 individuals, 2 markers" || bad "CRLF input: counts"

"$prog" -i - -g 1 -n 500 -d < "$d/three_pop_missing.txt" > "$tmp/stdin.out"
"$prog" -i "$d/three_pop_missing.txt" -g 1 -n 500 -d > "$tmp/file.out"
same "data from stdin (-i -) gives the same output as from a file" "$tmp/stdin.out" "$tmp/file.out"

printf '\xef\xbb\xbf' > "$tmp/bom.txt"; cat "$d/example_lf.txt" >> "$tmp/bom.txt"
"$prog" -i "$tmp/bom.txt" -g 2 -n 1000 -d -c t > "$tmp/bom.out"
same "UTF-8 byte-order mark is ignored" "$tmp/bom.out" "$tmp/lf.out"

sed -e 's/^ind1 /individual_with_a_long_name /' -e 's/ pop1 / population_one /' "$d/example_lf.txt" > "$tmp/long.txt"
"$prog" -i "$tmp/long.txt" -n 100 -d > "$tmp/long.out"
if grep -q "individual_with_a_long_name" "$tmp/long.out" && grep -q "^ *population_one  " "$tmp/long.out"; then
  ok "long individual and population names are printed in full"; else bad "long names truncated"; fi

long=$(printf 'x%.0s' $(seq 5000))
printf 'i%s p1 m1 A B\ni2 p2 m1 A A\n' "$long" > "$tmp/longline.txt"
"$prog" -i "$tmp/longline.txt" -n 100 -d > "$tmp/longline.out" && grep -q "i$long" "$tmp/longline.out" \
  && ok "5000-character name read and printed in full" || bad "long line"

printf '%s\n' '% comment' '' '   ' 'i1 p1 m1 A A' '  % indented comment' 'i2 p2 m1 A B' > "$tmp/c.txt"
"$prog" -i "$tmp/c.txt" -n 100 > "$tmp/c.out" && grep -q "data for 2 individuals and 1 polymorphisms" "$tmp/c.out" \
  && ok "comment and blank lines are skipped" || bad "comment and blank lines"

echo "== malformed input and options"
printf 'i1 p1 m1 A\n' > "$tmp/in.txt";               expect_error "4 fields"  "line 1: expected 5 fields.*found 4" -i "$tmp/in.txt"
printf 'i1 p1 m1 A A x\n' > "$tmp/in.txt";           expect_error "6 fields"  "line 1: expected 5 fields.*more than 5" -i "$tmp/in.txt"
printf 'i1 p1 m1 A A\ni2 p2 m1 A A\ni1 p1 m1 B B\n' > "$tmp/in.txt"
expect_error "duplicate genotype"            "line 3: individual i1 has more than one genotype for marker m1" -i "$tmp/in.txt"
printf 'i1 p1 m1 A A\ni2 p2 m1 A A\ni1 p2 m2 B B\n' > "$tmp/in.txt"
expect_error "individual in two populations" "line 3: individual i1 is listed in two populations \(p1 and p2\)" -i "$tmp/in.txt"
printf 'i1 p1 m1 A A\ni2 p1 m1 A B\n' > "$tmp/in.txt"; expect_error "one population" "at least two populations" -i "$tmp/in.txt"
printf '%% nothing\n\n' > "$tmp/in.txt";              expect_error "no data"   "no genotypes found" -i "$tmp/in.txt"
expect_error "missing file"      "can't open data file"           -i "$tmp/does_not_exist.txt"
expect_error "alpha > 1"         "-a must be between 0 and 1"     -i "$d/example_lf.txt" -a 1.5
expect_error "alpha not a number" "invalid significance level"    -i "$d/example_lf.txt" -a five
expect_error "too few replicates" "-n must be between 100"        -i "$d/example_lf.txt" -n 50
expect_error "too many generations" "-g must be between 0 and 4"  -i "$d/example_lf.txt" -g 5
expect_error "seed 0"            "-s must be between 1"           -i "$d/example_lf.txt" -s 0
expect_error "no data file"      "no data file given"             -n 100
expect_error "stray argument"    "unexpected argument"            -i "$d/example_lf.txt" extra

echo "== interactive mode (release 5.0 prompts)"
printf '%s\n' "$(native "$d/example_crlf.txt")" "$(native "$tmp/inter.out")" y t 2 1000 0.05 quit | "$prog" > "$tmp/inter.screen"
status=$?
"$prog" -i "$d/example_crlf.txt" -o "$tmp/cli.out" -g 2 -n 1000 -a 0.05 -d -c t -q
same "interactive answers give the same output as the command line" "$tmp/inter.out" "$tmp/cli.out"
[ $status -eq 0 ] && grep -q "completed its run successfully" "$tmp/inter.screen" \
  && ok "interactive run exits with status 0 (no 'quit' loop)" || bad "interactive exit status $status"
printf '%s\n' "$(native "$d/example_lf.txt")" "" n "" 99 50 2 | "$prog" > "$tmp/clamp.screen" 2>&1
grep -q "maximum number of generations is: 4" "$tmp/clamp.screen" && grep -q "minimum number of replications is: 100" "$tmp/clamp.screen" \
  && ok "interactive limits on generations and replications" || bad "interactive limits"
grep -q "Significance level must be between 0 and 1" "$tmp/clamp.screen" \
  && ok "interactive alpha out of range is reset to 0.05" || bad "interactive alpha check"

echo "== reproducibility"
"$prog" -i "$d/sim2pop.txt" -g 1 -n 300 > "$tmp/s1"; "$prog" -i "$d/sim2pop.txt" -g 1 -n 300 > "$tmp/s2"
same "same seed, same output" "$tmp/s1" "$tmp/s2"
"$prog" -i "$d/sim2pop.txt" -g 1 -n 300 -s 99 > "$tmp/s3"
cmp -s "$tmp/s1" "$tmp/s3" && bad "different seeds give identical output" || ok "different seed, different Monte Carlo values"

echo "== exact enumeration (Monte Carlo, 100000 replicates)"
for args in "example_lf.txt 0 0.05" "example_lf.txt 3 0.05" "small3pop_missing.txt 0 0.05" \
            "small3pop_missing.txt 3 0.05" "small3pop_missing.txt 2 0.3" "small3pop_missing.txt 1 0.01"; do
  set -- $args
  "$prog" -i "$d/$1" -o "$tmp/exact.out" -g "$2" -a "$3" -n 100000 -q
  if res=$(python3 "$here/exact_check.py" "$d/$1" "$tmp/exact.out" "$3" 100000); then ok "$1 -g $2 -a $3:$res"
  else bad "$1 -g $2 -a $3"; echo "$res"; fi
done

echo "== planted immigrants (simulated data, 15 loci)"
"$prog" -i "$d/sim2pop.txt" -g 2 -n 1000 > "$tmp/sim.out"
if awk '$1=="IMMIG" && $6+0 > 0.001 {e=1} END{exit e}' "$tmp/sim.out"; then ok "immigrant IMMIG has alpha 0.000 for generations 0-2"; else bad "IMMIG not detected"; fi
if awk '$1=="HYBF1" && ($4==1 || $4==2) && $6+0 >= 0.01 {e=1} END{exit e}' "$tmp/sim.out"; then ok "F1 hybrid HYBF1 has alpha < 0.01 for generations 1-2"; else bad "HYBF1 not detected"; fi
fp=$(awk '$1 ~ /^[XY][0-9][0-9]$/ && $4==0 && $6+0 < 0.05 {n++} END{print n+0}' "$tmp/sim.out")
[ "$fp" -le 6 ] && ok "residents with alpha < 0.05 at generation 0: $fp of 50 (expected about 2.5)" || bad "false positives: $fp of 50"

echo
echo "$pass passed, $fail failed"
exit $((fail > 0))
