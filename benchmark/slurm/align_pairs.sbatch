#!/usr/bin/env bash
#SBATCH -J kodlink_align
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 24
#SBATCH -t 24:00:00
#SBATCH -o align_%A_%a.out
#SBATCH -e align_%A_%a.err
# Pairwise whole-genome alignment of the six ecotype assemblies (15 pairs), used
# only to define homologous breakpoint coordinates. Add your site's partition and
# account options; minimap2 and pigz must be on PATH (or set MINIMAP2).
#   sbatch --array=1-15 --export=ALL,BENCH_ROOT=$BENCH_ROOT benchmark/slurm/align_pairs.sbatch
set -euo pipefail
ROOT=${BENCH_ROOT:?set BENCH_ROOT to the benchmark working directory}
MINIMAP2=${MINIMAP2:-minimap2}

mapfile -t PAIRS < "$ROOT/data/manifests/ecotype_pairs.txt"
LINE=${PAIRS[$((SLURM_ARRAY_TASK_ID-1))]}
A=${LINE%% *}
B=${LINE##* }

OUTDIR="$ROOT/data/alignments"
mkdir -p "$OUTDIR"
OUT="$OUTDIR/${A}__${B}.paf.gz"
[[ -s "$OUT" ]] && { echo "exists: $OUT"; exit 0; }

echo "[$(date)] aligning $A vs $B"
"$MINIMAP2" -x asm5 -t "${SLURM_CPUS_PER_TASK:-24}" -c --cs=short \
    "$ROOT/data/genomes/${A}.fa.gz" "$ROOT/data/genomes/${B}.fa.gz" \
    | grep -v '^@' | pigz -p 4 > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
echo "[$(date)] done $OUT"
