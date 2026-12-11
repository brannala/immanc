#!/usr/bin/env bash
# Regression test against the 1998 release 5.0 binary (32-bit Linux, needs i386 libc).
# Usage: tests/regress_release5.sh /path/to/immanc5 /path/to/immanc-release5
# The second program is `make immanc-release5`: release 5.1 built with release 5.0's
# critical value and strict (tie-sensitive) comparisons; the critical value which must be computed with x87 long double (x86 Linux) to match.
# Outputs must be byte-identical. (CRLF input is excluded: that is a fixed bug.)
set -u
old=$1; new=$2; d=$(cd "$(dirname "$0")" && pwd)/data
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
# input  gens  reps  alpha  print
cases="example_lf.txt 2 1000 0.05 y
sim2pop.txt 4 1000 0.05 n
sim2pop.txt 0 100 0.05 y
three_pop_missing.txt 2 500 0.1 y
three_pop_missing.txt 1 2000 0.01 n
three_pop_missing.txt 3 1000 0.2 n"
while read -r inp g n a p; do
  printf '%s\n%s\ny\nregression\n%s\n%s\n%s\nquit\n' "$d/$inp" "$tmp/old.out" "$g" "$n" "$a" \
    | sed "3s/.*/$p/" | "$old" >/dev/null 2>&1
  flag=; [ "$p" = y ] && flag=-d
  "$new" -i "$d/$inp" -o "$tmp/new.out" -c regression -g "$g" -n "$n" -a "$a" $flag -q
  if cmp -s "$tmp/old.out" "$tmp/new.out"; then
    echo "PASS  $inp -g $g -n $n -a $a $flag: identical to release 5.0"
  else
    echo "FAIL  $inp -g $g -n $n -a $a $flag"; diff "$tmp/old.out" "$tmp/new.out" | head -10; fail=1
  fi
done <<< "$cases"
exit $fail
