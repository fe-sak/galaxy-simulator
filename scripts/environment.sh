#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
printf 'Collected at (UTC): %s\n' "$(date -u +%FT%TZ)"
uname -a
if [[ -r /etc/os-release ]]; then cat /etc/os-release; fi
if command -v lscpu > /dev/null; then lscpu; fi
if command -v free > /dev/null; then free -b; fi
printf '\nCompilation configuration:\n'
config=$(make --no-print-directory -s print-config)
printf '%s\n' "$config"
read -r -a compiler <<< "$(printf '%s\n' "$config" | sed -n 's/^CC=//p')"
"${compiler[@]}" --version
printf '\nOpenMP environment:\n'
env | sort | sed -n '/^OMP_/p'
printf '\nGit revision and working tree:\n'
if command -v git > /dev/null; then
    git rev-parse HEAD
    git status --short
else
    printf 'Git unavailable in this environment; use the source checksums below.\n'
fi
printf '\nSource and executable SHA-256 checksums:\n'
sha256sum Makefile src/barnes_hut.c src/barnes_hut.h scripts/* tests/*
for executable in bin/galaxy_seq bin/galaxy_omp; do
    if [[ -f "$executable" ]]; then sha256sum "$executable"; fi
done
