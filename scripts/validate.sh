#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C OMP_DYNAMIC=FALSE
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT

# The supplied implementation itself differs from the published sample output.
# Keep that discrepancy visible; STRICT_STATEMENT=1 makes it a hard failure.
bin/galaxy_original < tests/sample.in > "$tmp/original.stdout"
if ! awk -v atol=0.00001 -v rtol=0 -f tests/compare-state.awk \
    tests/sample.expected "$tmp/original.stdout"; then
    printf 'NOTE: supplied original differs from the statement sample; see README.md\n' >&2
    if [[ ${STRICT_STATEMENT:-0} == 1 ]]; then exit 1; fi
fi
bin/galaxy_seq tests/sample.in > "$tmp/seq.stdout" 2> "$tmp/metrics"
cmp "$tmp/original.stdout" "$tmp/seq.stdout"

# Preserve complete records when taking a smaller case from the official input.
awk 'NR == 1 { print 257; next } NR <= 258 { print } END { print 5 }' \
    original/galaxy/galaxy.in > "$tmp/subset.in"
printf '2\n1 0.25 0.25 0 0\n1 0.75 0.75 0 0\n20\n' > "$tmp/symmetric.in"
printf '2\n1 0.99 0.8 20 0\n1 0.01 0.2 -20 0\n5\n' > "$tmp/bounce.in"

for input in tests/sample.in tests/single.in "$tmp/subset.in" "$tmp/symmetric.in" "$tmp/bounce.in"; do
    bin/galaxy_original < "$input" > "$tmp/original.stdout"
    bin/galaxy_seq --state "$tmp/seq.state" "$input" > "$tmp/seq.stdout" 2> "$tmp/metrics"
    cmp "$tmp/original.stdout" "$tmp/seq.stdout"
    for threads in 1 2 4 8; do
        for schedule in static dynamic,16 guided,64; do
            OMP_NUM_THREADS=$threads OMP_SCHEDULE=$schedule \
                bin/galaxy_omp --state "$tmp/omp.state" "$input" > "$tmp/omp.stdout" 2> "$tmp/metrics"
            cmp "$tmp/seq.stdout" "$tmp/omp.stdout"
            awk -f tests/compare-state.awk "$tmp/seq.state" "$tmp/omp.state"
        done
    done
    printf 'PASS: %s (1, 2, 4, 8 threads; static, dynamic, guided)\n' "$input"
done

# Exercise stdin, zero steps, CLI precedence and profile instrumentation.
bin/galaxy_seq --steps 0 --state "$tmp/zero.seq" < tests/sample.in > "$tmp/seq.stdout" 2> "$tmp/metrics"
OMP_NUM_THREADS=2 bin/galaxy_omp --steps 0 --state "$tmp/zero.omp" tests/sample.in > "$tmp/omp.stdout" 2> "$tmp/metrics"
cmp "$tmp/zero.seq" "$tmp/zero.omp"
grep -q '^3 0$' "$tmp/zero.seq"
bin/galaxy_seq --profile tests/sample.in > "$tmp/profile.stdout" 2> "$tmp/metrics"
bin/galaxy_seq tests/sample.in > "$tmp/seq.stdout" 2> "$tmp/plain.metrics"
cmp "$tmp/profile.stdout" "$tmp/seq.stdout"
grep -q 'profile=1' "$tmp/metrics"

printf '2\n1 0.5 0.5 0 0\n1 0.5 0.5 0 0\n1\n' > "$tmp/coincident.in"
printf '1\n0 0.5 0.5 0 0\n1\n' > "$tmp/zero-mass.in"
printf '1\n1 0.5 0.5 0 0\n' > "$tmp/missing-steps.in"
for invalid in "$tmp/coincident.in" "$tmp/zero-mass.in" "$tmp/missing-steps.in"; do
    if bin/galaxy_seq "$invalid" > "$tmp/output" 2> "$tmp/error"; then
        printf 'FAIL: accepted invalid/unsupported input %s\n' "$invalid" >&2
        exit 1
    fi
done
if bin/galaxy_seq --steps -1 tests/sample.in > "$tmp/output" 2> "$tmp/error"; then
    printf 'FAIL: accepted negative time steps\n' >&2
    exit 1
fi
printf 'PASS: original compatibility, full state, CLI, profile and invalid inputs\n'
