#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=${OMP_PROC_BIND:-close}
export OMP_PLACES=${OMP_PLACES:-cores}
export OMP_SCHEDULE=${OMP_SCHEDULE:-guided,64}
input=${INPUT:-original/galaxy/galaxy.in}
output=${OUTPUT:-results/experiment}
repetitions=${REPETITIONS:-10}
warmups=${WARMUPS:-1}
profile=${PROFILE:-0}
read -r -a thread_counts <<< "${THREADS:-1 2 4 8}"
[[ "$repetitions" =~ ^[0-9]+$ ]] && (( repetitions >= 5 )) || { printf 'REPETITIONS must be >= 5\n' >&2; exit 1; }
[[ "$warmups" =~ ^[0-9]+$ ]] && (( warmups >= 1 )) || { printf 'WARMUPS must be >= 1\n' >&2; exit 1; }
[[ "$profile" == 0 || "$profile" == 1 ]] || { printf 'PROFILE must be 0 or 1\n' >&2; exit 1; }
[[ ${#thread_counts[@]} -gt 0 ]] || { printf 'THREADS is empty\n' >&2; exit 1; }
declare -A seen_threads=()
for threads in "${thread_counts[@]}"; do
    [[ "$threads" =~ ^[1-9][0-9]*$ ]] || { printf 'Invalid THREADS value\n' >&2; exit 1; }
    [[ -z ${seen_threads[$threads]:-} ]] || { printf 'Duplicate THREADS value\n' >&2; exit 1; }
    seen_threads[$threads]=1
done
[[ -f "$input" && ! -e "$output" ]] || { printf 'INPUT must exist and OUTPUT must be a new directory\n' >&2; exit 1; }
options=()
if [[ -n ${STEPS:-} ]]; then
    [[ "$STEPS" =~ ^[0-9]+$ ]] || { printf 'STEPS must be nonnegative\n' >&2; exit 1; }
    options+=(--steps "$STEPS")
fi
if [[ "$profile" == 1 ]]; then options+=(--profile); fi

# Force rebuilding so recorded flags correspond to the measured executables.
make --no-print-directory -B all
mkdir -p -- "$(dirname "$output")"
mkdir -- "$output"
cp -- "$input" "$output/input.in"
input="$output/input.in"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
bash scripts/environment.sh > "$output/environment.txt"
{
    printf 'REPETITIONS=%s\nWARMUPS=%s\nSTEPS=%s\nPROFILE=%s\nTHREADS=%s\n' \
        "$repetitions" "$warmups" "${STEPS:-from-input}" "$profile" "${thread_counts[*]}"
    sha256sum "$input"
    printf 'Ordering: alternating forward/reverse configuration order per repetition\n'
} > "$output/methodology.txt"
printf 'variant,threads,repetition,seconds,n,steps,tree_seconds,aggregate_seconds,force_seconds,integrate_seconds,free_seconds\n' > "$output/raw.csv"

# An untimed full-state reference prevents benchmarking incorrect configurations.
bin/galaxy_seq "${options[@]}" --state "$tmp/reference.state" "$input" \
    > "$tmp/reference.stdout" 2> "$tmp/reference.metrics"
configs=(seq:1)
for threads in "${thread_counts[@]}"; do configs+=("omp:$threads"); done
for config in "${configs[@]}"; do
    IFS=: read -r variant threads <<< "$config"
    for ((warmup=1; warmup<=warmups; ++warmup)); do
        OMP_NUM_THREADS=$threads "bin/galaxy_$variant" "${options[@]}" --state "$tmp/check.state" "$input" \
            > "$tmp/check.stdout" 2> "$tmp/check.metrics"
        cmp "$tmp/reference.stdout" "$tmp/check.stdout"
        awk -f tests/compare-state.awk "$tmp/reference.state" "$tmp/check.state"
    done
done

for ((repeat=1; repeat<=repetitions; ++repeat)); do
    for ((position=0; position<${#configs[@]}; ++position)); do
        index=$position
        if (( repeat % 2 == 0 )); then index=$((${#configs[@]}-1-position)); fi
        IFS=: read -r variant threads <<< "${configs[index]}"
        OMP_NUM_THREADS=$threads "bin/galaxy_$variant" "${options[@]}" "$input" \
            > "$tmp/run.stdout" 2> "$tmp/run.metrics"
        cmp "$tmp/reference.stdout" "$tmp/run.stdout"
        awk -v variant="$variant" -v threads="$threads" -v repetition="$repeat" '
            /^METRICS / {
                for (i=2; i<=NF; i++) { split($i, pair, "="); value[pair[1]]=pair[2] }
                if (value["threads"] != threads || value["seconds"] <= 0) exit 1
                printf "%s,%d,%d,%s,%s,%s,%s,%s,%s,%s,%s\n", variant, threads, repetition,
                    value["seconds"], value["n"], value["steps"], value["tree_seconds"],
                    value["aggregate_seconds"], value["force_seconds"],
                    value["integrate_seconds"], value["free_seconds"]
                found=1
            }
            END { if (!found) exit 1 }
        ' "$tmp/run.metrics" >> "$output/raw.csv"
    done
    printf 'Completed repetition %d/%d\n' "$repeat" "$repetitions"
done
awk -f scripts/summarize.awk "$output/raw.csv" > "$output/summary.csv"
awk -f scripts/plot.awk "$output/summary.csv" > "$output/figures.svg"
printf 'Results saved to %s\n' "$output"
