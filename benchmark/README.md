# Benchmark scripts

Everything used to build and score the benchmark reported in
[../docs/benchmark.md](../docs/benchmark.md). The result tables are in
[results/](results/).

These are the scripts that produced the archived results, with the cluster-specific
paths, partition names and job names replaced by the two variables below; the read
simulation is written as one job per library instead of per chromosome.

Two environment variables tell the scripts where things live:

```bash
export KOD_LINK=/path/to/kod-link      # this repository
export BENCH_ROOT=/path/to/benchmark   # working directory for data and results
```

`BENCH_ROOT` defaults to `./benchmark_data` in the Python scripts. Layout:

```
$BENCH_ROOT/
  data/genomes/<ecotype>.fa.gz        normalised ecotype assemblies (Chr1-Chr5)
  data/genomes/raw/                   the downloaded assemblies
  data/alignments/<a>__<b>.paf.gz     pairwise minimap2 alignments
  data/manifests/                     design, combinations, collinear blocks, job tables
  targets/initial/<combo>_<density>.fa.gz
  truth/<combo>_<density>.tsv         injected junctions, both contigs of every event
  reads/per_ecotype99/                99% identity libraries, one per ecotype and condition
  reads/per_ecotype/                  95% identity stress libraries (10x only)
  jobs/                               run job tables (make_jobs.py)
  runs/<combo>_<density>_<condition>/ one kod link output directory per run
  evaluation/                         score.py + report.py output
  errors/                             error_breakdown.py output
```

External tools: `minimap2` and `pigz` for the alignments, `Badread` for the read
simulation, `python3` with `numpy` and `pandas` for the scoring and report
scripts. The detector itself needs none of these Python packages. The `.sbatch`
files are Slurm batch scripts; add your site's partition and account options
(`#SBATCH -p ...` is deliberately not set), and run the small Python steps on a
compute node as well.

## 1. Assemblies and design

Download the chromosome-level assemblies of C24, Cvi-0, Kyo, Ler and Sha (Jiao &
Schneeberger 2020) and Col-0 (TAIR10) into `data/genomes/raw/`; the file names
expected are listed in `normalize_genomes.py`. Then:

```bash
python3 benchmark/normalize_genomes.py     # data/genomes/<ecotype>.fa.gz + manifest
python3 benchmark/make_design.py           # 57 combinations, conditions, job tables
```

## 2. Collinear blocks (breakpoint coordinates)

```bash
sbatch --array=1-15 --export=ALL,BENCH_ROOT=$BENCH_ROOT benchmark/slurm/align_pairs.sbatch
python3 benchmark/build_maps.py            # collinear_blocks.tsv, collinear_union.tsv
```

## 3. Inject switch errors

```bash
sbatch --array=1-57 --export=ALL,BENCH_ROOT=$BENCH_ROOT,KOD_LINK=$KOD_LINK benchmark/slurm/inject.sbatch
sbatch --array=1-57 --export=ALL,BENCH_ROOT=$BENCH_ROOT,KOD_LINK=$KOD_LINK,MODE=zero benchmark/slurm/inject.sbatch
python3 benchmark/verify_targets.py C001:d1p0 C057:d1p0   # spot-check junctions against the truth
```

`inject_switches.py` documents the injection rule: paired haplotypes exchange
segments alternately at collinear-block boundaries, at least 100 kb apart and
100 kb from the contig ends, and writes both junctions of every event with
their source labels.

## 4. Simulate reads

```bash
sbatch --array=1-54 --export=ALL,BENCH_ROOT=$BENCH_ROOT benchmark/slurm/simulate_reads.sbatch
sbatch --array=1-18 --export=ALL,BENCH_ROOT=$BENCH_ROOT,JOBS=sim_jobs_95.txt,IDENT=95,99,3,OUTDIR=per_ecotype benchmark/slurm/simulate_reads.sbatch
```

The first command builds the 99% identity set at all nine conditions (54
libraries), the second the 95% stress set at 10x (18 libraries). Reads always
come from the pristine ecotype assemblies.

## 5. Run the detector

```bash
make
python3 benchmark/make_jobs.py             # jobs/bench_all_jobs.txt: 2736 rows
bash benchmark/slurm/launch.sh             # arrays of runs, then scoring and error breakdown
```

`launch.sh` splits the job table into arrays of 1000 tasks, runs `kod link`
with 6 cores per task, and chains the scoring and the error breakdown. Runs
whose output directory contains `COMPLETE` are skipped, so an interrupted
benchmark can simply be resubmitted. Set `KEEP=1` in the environment of
`run.sbatch` to keep markers and scan evidence for individual runs.

## 6. Score, or re-score without re-running

The candidate tables of every run are kept, so the events can be called again
at other settings without repeating the marker discovery and the read scan:

```bash
python3 benchmark/score.py --runs $BENCH_ROOT/runs --out $BENCH_ROOT/evaluation   # + report tables
python3 benchmark/report.py --evaluation $BENCH_ROOT/evaluation
python3 benchmark/score.py --alpha 1e-5 --out $BENCH_ROOT/evaluation_a1e5        # another threshold
python3 benchmark/score.py --pattern 'C057*' --out $BENCH_ROOT/evaluation_c057   # a subset
python3 benchmark/error_breakdown.py --runs $BENCH_ROOT/runs --out $BENCH_ROOT/errors
```

`score.py` writes per-run metrics, the alpha sweep, the event-rule variants and
the per-event matches; `report.py` pools them into `by_*.tsv`, `controls.tsv`,
`rules.tsv`, `acceptance.tsv`, `calibration_by_test_reads.tsv` and
`summary.md`; `error_breakdown.py` lists every false-positive call and every
missed junction with distances to the truth. `acceptance.tsv` checks the
criteria used in the report: precision >= 0.9, recall >= 0.5 and F1 >= 0.6 at
20x and 30x, and recall within 30% across 10x/20x/30x.

## Files

| file | what it does |
|---|---|
| `normalize_genomes.py` | normalise the six assemblies to Chr1–Chr5 |
| `make_design.py` | combinations, ONT conditions, read-simulation job tables |
| `slurm/align_pairs.sbatch` | pairwise minimap2 alignments |
| `build_maps.py` | non-overlapping collinear chains per chromosome pair |
| `inject_switches.py`, `inject_zero.py` | injected targets and truth tables, and controls |
| `verify_targets.py` | check junction sequences against the declared sources |
| `slurm/simulate_reads.sbatch` | Badread ONT libraries |
| `make_jobs.py` | the 2736-row run job table |
| `slurm/run.sbatch`, `slurm/launch.sh` | run the benchmark |
| `score.py`, `report.py`, `slurm/score.sbatch` | score and pool the results |
| `error_breakdown.py`, `slurm/errors.sbatch` | list the remaining errors |
| `results/` | the archived result tables |

`../scripts/dump_region.py` shows the marker hits of individual reads around a
position of a run written with `--save-intermediates`, which is how the error
classes above were looked at read by read.
