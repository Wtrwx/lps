#!/usr/bin/env bash
# Build into a fresh directory. Keep both the original CSVs and the new run.
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d "${TMPDIR:-/tmp}/lps-recheck.XXXXXXXX")"
printf 'New run in %s\n' "$tmp"
mkdir -p "$tmp/results"
compiler="${CXX:-c++}"
flags=(-std=c++17 -Wall -Wextra -O3)
if [[ -d /opt/homebrew/include ]]; then
    flags+=(-I/opt/homebrew/include -L/opt/homebrew/lib)
fi
for program in box verify_box sieve; do
    "$compiler" "${flags[@]}" -fsanitize=undefined -fno-sanitize-recover=all \
        "$program.cpp" -lgmpxx -lgmp -o "$tmp/$program"
done
cp check.py "$tmp/check.py"
python3 quintic_check.py
python3 degree_check.py
python3 power_check.py
python3 first_check.py
python3 positivity.py
python3 pair_check.py
"$tmp/sieve" --test
"$tmp/box" 23 6 6 6 | grep -x '23,6,6,[0-9]*,1'
"$tmp/verify_box" 23 6 6 6 | grep -x '23,6,6,[0-9]*,1'
box_run() {
    "$tmp/box" 36 > "$tmp/results/box36.csv"
    "$tmp/verify_box" 36 4 185 > "$tmp/results/verify_box36.csv"
}
sieve_run() {
    "$tmp/sieve" > "$tmp/results/sieve.csv"
    "$tmp/sieve" 6 77 --cross > "$tmp/results/cross.csv"
}
python_run() {
    python3 three.py > "$tmp/results/three.csv"
    python3 three.py --independent > "$tmp/results/independent.csv"
    python3 shortest.py > "$tmp/results/shortest.csv"
}
box_run & box_pid=$!
sieve_run & sieve_pid=$!
python_run & py_pid=$!
wait "$box_pid"
wait "$sieve_pid"
wait "$py_pid"
python3 "$tmp/check.py"
for previous in results/*.csv; do
    if ! cmp -s "$previous" "$tmp/$previous"; then
        echo "Inspect differences in $previous. Floating-point ordering or display may depend on platform."
        diff -u "$previous" "$tmp/$previous"
    fi
done
printf 'All results agree with the distributed tables.\n'
