#!/usr/bin/env bash
#SBATCH -J kodlink_run
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 6
#SBATCH -t 03:00:00
#SBATCH -o run_%A_%a.out
#SBATCH -e run_%A_%a.err
# One array task = one (combination, read condition, switch density): run
# kod link on it. The per-ecotype read libraries are scanned in place as one
# library, so no mixed copy is built. OFFSET is added to the array task index,
# for a job table split over several arrays (see launch.sh).
#   sbatch --array=1-1000 --export=ALL,BENCH_ROOT=$BENCH_ROOT,KOD_LINK=$KOD_LINK benchmark/slurm/run.sbatch
set -euo pipefail
ROOT=${BENCH_ROOT:?set BENCH_ROOT to the benchmark working directory}
TK=${KOD_LINK:?set KOD_LINK to the repository root}
export PATH="$TK/bin:$PATH"

mapfile -t JOBS < "$ROOT/jobs/${JOBS_FILE:-bench_all_jobs.txt}"
LINE=${JOBS[$((SLURM_ARRAY_TASK_ID-1+${OFFSET:-0}))]}
COMBO=$(echo "$LINE" | cut -f1)
COND=$(echo "$LINE" | cut -f2)
DENS=$(echo "$LINE" | cut -f3)
READROOT="$ROOT/reads/$(echo "$LINE" | cut -f4)"

DTAG="d$(echo "$DENS" | sed 's/\./p/')"
HAPS=$(awk -F'\t' -v c="$COMBO" '$1==c{printf "%s%s", (n++?",":""), $3}' "$ROOT/data/manifests/haplotype_map.tsv")
PLOIDY=$(awk -F'\t' -v c="$COMBO" '$1==c{print $2; exit}' "$ROOT/data/manifests/combos.tsv")
ECOS=$(awk -F'\t' -v c="$COMBO" '$1==c{printf "%s%s", (n++?",":""), $4}' "$ROOT/data/manifests/haplotype_map.tsv")

ASM="$ROOT/targets/initial/${COMBO}_${DTAG}.fa.gz"
OUT="$ROOT/runs/${COMBO}_${DTAG}_${COND}"
[[ -s "$ASM" ]] || { echo "missing assembly $ASM" >&2; exit 1; }
READS=""
IFS=',' read -ra ELIST <<< "$ECOS"
for e in "${ELIST[@]}"; do
    f="$READROOT/${e}_${COND}.fq.gz"
    [[ -s "$f" ]] || { echo "missing reads $f" >&2; exit 1; }
    READS+="${READS:+,}$f"
done

if [[ -s "$OUT/COMPLETE" ]]; then
    echo "[$(date)] skip completed $OUT"
    exit 0
fi
mkdir -p "$ROOT/runs"
echo "[$(date)] combo=$COMBO ploidy=$PLOIDY density=$DENS cond=$COND -> $OUT"
"$TK/bin/kod" link \
    --assembly "$ASM" --reads "$READS" --haplotypes "$HAPS" \
    --k "${KS:-21}" --threads "${SLURM_CPUS_PER_TASK:-6}" \
    --hap-jobs "$PLOIDY" --max-mem-gb "${MAX_MEM_GB:-20}" \
    --outdir "$OUT" --force ${KEEP:+--save-intermediates}
echo "[$(date)] done $OUT"
