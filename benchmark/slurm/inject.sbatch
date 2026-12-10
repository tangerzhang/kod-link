#!/usr/bin/env bash
#SBATCH -J kodlink_inject
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 06:00:00
#SBATCH -o inject_%A_%a.out
#SBATCH -e inject_%A_%a.err
# Inject switch errors into one ecotype combination at all three densities
# (57 array tasks), or build its zero-injection control with MODE=zero.
#   sbatch --array=1-57 --export=ALL,BENCH_ROOT=$BENCH_ROOT,KOD_LINK=$KOD_LINK benchmark/slurm/inject.sbatch
#   sbatch --array=1-57 --export=ALL,BENCH_ROOT=$BENCH_ROOT,KOD_LINK=$KOD_LINK,MODE=zero benchmark/slurm/inject.sbatch
set -euo pipefail
ROOT=${BENCH_ROOT:?set BENCH_ROOT to the benchmark working directory}
REPO=${KOD_LINK:?set KOD_LINK to the repository root}
export BENCH_ROOT=$ROOT

mapfile -t COMBOS < <(tail -n +2 "$ROOT/data/manifests/combos.tsv" | cut -f1)
COMBO=${COMBOS[$((SLURM_ARRAY_TASK_ID-1))]}
if [[ "${MODE:-inject}" == zero ]]; then
    echo "[$(date)] zero-injection control $COMBO"
    python3 "$REPO/benchmark/inject_zero.py" --combo "$COMBO" --densities 0.0
else
    echo "[$(date)] injecting $COMBO"
    python3 "$REPO/benchmark/inject_switches.py" --combo "$COMBO" --densities 0.2,0.5,1.0
fi
echo "[$(date)] done $COMBO"
