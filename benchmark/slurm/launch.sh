#!/usr/bin/env bash
# Submit the whole benchmark: the arrays of kod link runs, then the scoring and
# the error breakdown. Run it from a shell with sbatch on PATH:
#   export BENCH_ROOT=/path/to/benchmark KOD_LINK=/path/to/kod-link
#   bash benchmark/slurm/launch.sh
# Job tables come from make_jobs.py (jobs/bench_all_jobs.txt). Arrays are split
# into chunks of 1000 tasks; completed runs are skipped, so it can be repeated.
set -euo pipefail
ROOT=${BENCH_ROOT:?set BENCH_ROOT to the benchmark working directory}
REPO=${KOD_LINK:?set KOD_LINK to the repository root}
S="$REPO/benchmark/slurm"
CHUNK=${CHUNK:-1000}
N=$(wc -l < "$ROOT/jobs/bench_all_jobs.txt")

sub () { sbatch "$@" | awk '/[Ss]ubmitted/{print $NF}'; }
ids=()
for ((off=0; off<N; off+=CHUNK)); do
    last=$((off + CHUNK)); (( last > N )) && last=$N
    id=$(sub --array=1-$((last-off)) --export=ALL,BENCH_ROOT=$ROOT,KOD_LINK=$REPO,OFFSET=$off "$S/run.sbatch")
    echo "array $id: tasks $((off+1))-$last"
    ids+=("$id")
done
dep=$(IFS=:; echo "${ids[*]}")
EVAL=$(sub --dependency=afterany:$dep --export=ALL,BENCH_ROOT=$ROOT,KOD_LINK=$REPO "$S/score.sbatch")
ERR=$(sub --dependency=afterany:$EVAL --export=ALL,BENCH_ROOT=$ROOT,KOD_LINK=$REPO "$S/errors.sbatch")
echo "score $EVAL errors $ERR"
