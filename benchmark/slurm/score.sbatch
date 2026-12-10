#!/usr/bin/env bash
#SBATCH -J kodlink_score
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 6
#SBATCH -t 06:00:00
#SBATCH -o score_%j.out
#SBATCH -e score_%j.err
# Score every finished run against the truth and pool the metrics into the
# report tables. EVAL_ARGS holds further arguments of score.py, for example
# --pattern 'C057*' or --alpha 1e-5.
set -euo pipefail
ROOT=${BENCH_ROOT:?set BENCH_ROOT to the benchmark working directory}
REPO=${KOD_LINK:?set KOD_LINK to the repository root}
python3 "$REPO/benchmark/score.py" --runs "$ROOT/${RUNS:-runs}" --out "$ROOT/${OUT:-evaluation}" ${EVAL_ARGS:-}
python3 "$REPO/benchmark/report.py" --evaluation "$ROOT/${OUT:-evaluation}"
