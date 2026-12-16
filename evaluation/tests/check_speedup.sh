#!/bin/bash
## Speedup smoke test: a few simple pipelines that PaSh parallelizes must give bash's output, compile
## every region (no fallback to bash), and run faster than bash.
##
## The compiler tests compare outputs only, and a region that falls back to bash still gives the right
## output, so a change that stops PaSh from parallelizing passes them. This script checks the speedup.
##
## Usage: ./check_speedup.sh            (environment: WIDTH, RUNS, SIZE_MB, MIN_SPEEDUP)
## Exit code 0 if every case reaches MIN_SPEEDUP, 1 otherwise.
set -u
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
export PASH_TOP="$REPO_ROOT/src/pash"
export LC_ALL=C

cores=$(nproc)
WIDTH=${WIDTH:-$(( cores < 8 ? cores : 8 ))}
RUNS=${RUNS:-3}
SIZE_MB=${SIZE_MB:-200}
MIN_SPEEDUP=${MIN_SPEEDUP:-1.3}

work="$(mktemp -d "${TMPDIR:-/tmp}/pash_speedup.XXXXXX")"
trap 'rm -rf "$work"' EXIT

## Input: the tests' 10M.txt repeated to SIZE_MB (no download beyond the usual test input)
(cd "$SCRIPT_DIR/input" && ./setup.sh > /dev/null)
src="$SCRIPT_DIR/input/10M.txt"
export IN="$work/in.txt"
while [ "$(( $(stat -c %s "$IN" 2>/dev/null || echo 0) / 1048576 ))" -lt "$SIZE_MB" ]; do cat "$src" >> "$IN"; done
export IN_SMALL="$work/in_small.txt"   # the regex case does about 2 s of work per MB under bash
head -c "${SMALL_MB:-5}000000" "$src" > "$IN_SMALL"

## name|pipeline. Each is a pipeline PaSh's own annotations split.
## Pipelines whose work is heavy enough per byte to pay for PaSh's start-up on a small machine.
cases=(
    "nfa-regex|cat \$IN_SMALL | tr A-Z a-z | grep '\(.\).*\1\(.\).*\2\(.\).*\3\(.\).*\4'"
    "word-frequencies|cat \$IN | tr -cs A-Za-z '\\n' | tr A-Z a-z | sort | uniq -c | sort -rn"
)

median() { sort -n | awk '{ a[NR] = $1 } END { print a[int((NR + 1) / 2)] }'; }
seconds() { local t0 t1; t0=$(date +%s.%N); "$@"; local ec=$?; t1=$(date +%s.%N); echo "$t1 - $t0" | bc > "$work/t"; return $ec; }

echo "PaSh speedup smoke test: $cores cores, width $WIDTH, $RUNS runs, input $(( $(stat -c %s "$IN") / 1048576 )) MB, required speedup $MIN_SPEEDUP"
printf '%-18s %9s %9s %8s  %s\n' case bash_s pash_s speedup result
failed=0
for c in "${cases[@]}"; do
    name=${c%%|*}; pipeline=${c#*|}
    printf '%s\n' "$pipeline" > "$work/$name.sh"
    bash_t=(); pash_t=(); note=""
    for r in $(seq 1 "$RUNS"); do
        seconds bash "$work/$name.sh" > "$work/$name.bash.out"; bash_t+=("$(cat "$work/t")")
        if ! seconds pash -w "$WIDTH" --assert_compiler_success --assert_all_regions_parallelizable \
                "$work/$name.sh" > "$work/$name.pash.out" 2> "$work/$name.pash.err"; then
            note="PaSh exited non-zero (a region was not parallelized or not compiled)"
        fi
        pash_t+=("$(cat "$work/t")")
        cmp -s "$work/$name.bash.out" "$work/$name.pash.out" || note="output differs from bash"
    done
    b=$(printf '%s\n' "${bash_t[@]}" | median); p=$(printf '%s\n' "${pash_t[@]}" | median)
    s=$(echo "scale=2; $b / $p" | bc)
    if [ -z "$note" ] && [ "$(echo "$s < $MIN_SPEEDUP" | bc)" -eq 1 ]; then note="speedup below $MIN_SPEEDUP"; fi
    [ -n "$note" ] && failed=1
    printf '%-18s %9.2f %9.2f %7sx  %s\n' "$name" "$b" "$p" "$s" "${note:-ok}"
done
exit $failed
