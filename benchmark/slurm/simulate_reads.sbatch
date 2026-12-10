#!/usr/bin/env bash
#SBATCH -J kodlink_sim
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 06:00:00
#SBATCH -o sim_%A_%a.out
#SBATCH -e sim_%A_%a.err
# Simulate ONT reads with Badread for one (ecotype, condition) per array task.
# Reads come from the pristine ecotype assemblies, never from the injected
# targets, so they stay independent evidence. Job tables are written by
# make_design.py: sim_jobs_99.txt (54 tasks, all conditions) and sim_jobs_95.txt
# (18 tasks, the 10x stress set).
#   sbatch --array=1-54 --export=ALL,BENCH_ROOT=$BENCH_ROOT benchmark/slurm/simulate_reads.sbatch
#   sbatch --array=1-18 --export=ALL,BENCH_ROOT=$BENCH_ROOT,JOBS=sim_jobs_95.txt,IDENT=95,99,3,OUTDIR=per_ecotype benchmark/slurm/simulate_reads.sbatch
# IDENT is Badread's --identity mean,max,stdev; 99,100,1 gives a mean identity
# of 99% (the archived 99% libraries were simulated chromosome by chromosome
# with the same models and merged, which is equivalent in distribution).
set -euo pipefail
ROOT=${BENCH_ROOT:?set BENCH_ROOT to the benchmark working directory}
JOBS=${JOBS:-sim_jobs_99.txt}
IDENT=${IDENT:-99,100,1}
OUTDIR=${OUTDIR:-per_ecotype99}

mapfile -t TABLE < "$ROOT/data/manifests/$JOBS"
LINE=${TABLE[$((SLURM_ARRAY_TASK_ID-1))]}
ECO=$(echo "$LINE" | cut -f1)
COND=$(echo "$LINE" | cut -f2)
DEPTH=$(echo "$LINE" | cut -f3)
LEN=$(echo "$LINE" | cut -f4)
SD=$(echo "$LINE" | cut -f5)

mkdir -p "$ROOT/reads/$OUTDIR"
OUT="$ROOT/reads/$OUTDIR/${ECO}_${COND}.fq.gz"
[[ -s "$OUT" ]] && { echo "exists: $OUT"; exit 0; }

echo "[$(date)] badread $ECO depth=$DEPTH len=${LEN}k sd=${SD}k identity=$IDENT -> $OUT"
badread simulate \
    --reference "$ROOT/data/genomes/${ECO}.fa.gz" \
    --quantity "${DEPTH}x" \
    --length "${LEN}000,${SD}000" \
    --identity "$IDENT" \
    --error_model nanopore2020 \
    --qscore_model nanopore2020 \
    --start_adapter 0,0 --end_adapter 0,0 \
    --junk_reads 0 --random_reads 0 --chimeras 0 --glitches 0,0,0 \
    --seed "$((100000 + SLURM_ARRAY_TASK_ID))" \
    | pigz -p 6 > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
echo "[$(date)] done $OUT"
