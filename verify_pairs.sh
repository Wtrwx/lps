#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
out="$(mktemp -d "${TMPDIR:-/tmp}/lps-pairs.XXXXXXXX")"
printf 'Running two independent ratio sieves in %s\n' "$out"
for code in pair_search pair_verify; do
    "${CXX:-c++}" -std=c++17 -Wall -Wextra -O3 "$code.cpp" -o "$out/$code"
done
python3 pair_check.py
"$out/pair_search" 5000 211 > "$out/control.csv"
test "$(cat "$out/control.csv")" = "2741,4061,1301,2096"
"$out/pair_search" 45000 449 > "$out/first.csv" 2>"$out/first.log" &
a=$!
"$out/pair_verify" 45000 > "$out/second.csv" 2>"$out/second.log" &
b=$!
wait "$a"
wait "$b"
cat "$out/first.log" "$out/second.log"
grep -q '745529  pairs 277907117685' "$out/first.log"
grep -q '745529 ratios, 277907117685 pairs' "$out/second.log"
test ! -s "$out/first.csv"
test ! -s "$out/second.csv"
echo 'No surviving pair.'
