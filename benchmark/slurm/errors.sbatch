#!/usr/bin/env bash
#SBATCH -J kodlink_errors
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 6
#SBATCH -t 01:00:00
#SBATCH -o errors_%j.out
#SBATCH -e errors_%j.err
# List the false-positive calls and the missed junctions of every finished run
# with their distance to the truth.
set -euo pipefail
ROOT=${BENCH_ROOT:?set BENCH_ROOT to the benchmark working directory}
REPO=${KOD_LINK:?set KOD_LINK to the repository root}
python3 "$REPO/benchmark/error_breakdown.py" --runs "$ROOT/${RUNS:-runs}" \
    --out "$ROOT/${OUT:-errors}" --threads "${SLURM_CPUS_PER_TASK:-6}"
