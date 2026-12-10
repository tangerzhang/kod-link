# kod-link

Detect **haplotype switch errors** in haplotype-resolved genome assemblies from
the linkage of haplotype-specific k-mers in independent long reads.

A switch error joins two haplotypes with the wrong phase: on one side of the
junction a contig carries the markers of one haplotype, on the other side those
of another. Reads sampled from the true haplotypes do not cross such a
junction, so the markers left and right of it are supported by different reads.
`kod link` tests every gap between consecutive markers for exactly this
signature, and reports each junction with its partner contig and position. It
works for diploid and polyploid (2 or more haplotypes) assemblies and needs no
alignment.

- Independent evidence: the assembly is tested against a separate long-read
  library, not against the reads that built it.
- Every gap between consecutive markers is tested; no candidate block size, no
  tiled groups.
- A per-read null model (empirical-Bayes Poisson binomial) absorbs depth, read
  length and read accuracy, with a built-in calibration table to check it.
- Partner evidence is read-anchored: a read must cross over to the partner
  contig, which also places the breakpoint (median 88 bp from the truth in the
  benchmark below).
- C++17 core, Python 3 standard-library front end.

## Requirements

- Python 3.7 or newer (standard library only).
- A C++17 compiler (g++ or clang++) and zlib development headers.
- GNU `make`.
- Optional: `pigz` for multi-threaded decompression of gzip inputs.

## Installation

```bash
git clone <this-repository> kod-link
cd kod-link
make                       # builds bin/hsk
export PATH="$PWD/bin:$PATH"   # optional; ./bin/kod works too
```

If `make` is unavailable, the Python front end compiles the binary on first use
with the equivalent `g++` command.

## Quick start

```bash
kod link \
  --assembly  assembly.fa.gz \
  --reads     long_reads.fq.gz \
  --haplotypes h1,h2,h3 \
  --k 21 --threads 8 \
  --outdir    results/run
```

- `--assembly`: haplotype-resolved FASTA, plain or gzip. Contig names must end
  in the haplotype suffix given in `--haplotypes` (one suffix per haplotype,
  matched longest first, so `h1` is not shadowed by `h`).
- `--reads`: independent long reads, FASTA/FASTQ, plain or gzip. Several files
  can be given separated by commas; they are scanned as one library without
  building a concatenated copy.
- `--k`: 21 by default, or several values separated by commas. Keep k at 21 or
  above for genomes of Arabidopsis size: with shorter k a read k-mer carrying
  one or two errors now and then equals an unrelated marker, and such chance
  hits pass for one-sided reads.

To see the whole workflow on synthetic data with known switches (takes a
couple of minutes):

```bash
bash tests/run_linktest.sh
```

## How it works

1. **Markers.** A k-mer is a marker of a haplotype when it occurs exactly once
   in that haplotype and is absent from every other one. Candidates are found
   exhaustively over the haplotype set and thinned to a spacing of 300 bp. A
   marker without any supporting read is dropped: it carries no linkage
   information (the novel k-mers across a junction are of this kind).

2. **Splits.** For every split between two consecutive markers of a contig, the
   reads long enough to cover the whole window (W markers or a quarter of the
   mean read length on each side of the split) are classified as

   - `B`, a *bridge*: supports markers on both sides of the split;
   - `LO` / `RO`: supports markers of the left / right side only;
   - `T = B + LO + RO`.

   W follows from the per-site hit rate p of the library: the smallest number
   of markers per side with 1 - (1 - p)^W >= 0.95. Depth, read length and error
   rate are therefore absorbed by the data.

   A read hit with no other hit of the same read within `--iso-dist` (5 kb) on
   the contig is dropped before the classification: a chance hit always stands
   alone, while the true hits of a read lie a few hundred bp apart.

3. **Test.** Without a switch every test read bridges, each with its own
   probability, because the reads of a library differ in accuracy and the
   markers in how easily they are hit. For read *r* and split *s* it is the
   posterior predictive probability under a Beta prior with the mean and
   variance of the library, given the hits of *r* at the markers outside the
   window, with every marker of the window at its own hit rate (reads hitting
   it / reads covering it). Given these probabilities the bridges over the T
   test reads form a Poisson binomial, and its lower tail at the observed B is
   the P-value of the split. A split is significant when its bridge P-value is
   at most `--alpha` (1e-6) and at least half of the bridges are lost.

4. **Partner evidence.** A switch swaps sequence with another haplotype, so the
   reads that stop at the junction go on with the markers of the partner
   contig: the own hits of such a read lie before its hits on the partner
   contig (or after them), the order of a read that crosses a junction. These
   reads are *anchored*; a stray hit on another contig, which a read picks up
   in a repeat, does not count. The same reads bound the junction, from the
   reads that leave the contig (`own_lo`, `own_hi`) and from those that enter
   it (`par_lo`, `par_hi`) apart.

5. **Events.** Consecutive significant splits form a *fragment*, judged at the
   split with the lowest bridge fraction. A read that crosses a junction is
   one-sided at its split and again at a split further on, at the edge of a
   stretch without markers where it ends or begins, so one junction shows up as
   two or more fragments. Fragments form a *run* when the ranges their anchored
   reads place the junction in overlap, or when at most `--max-gap` (0)
   non-significant splits lie between them. A run is an event when one of its
   fragments passes the support filters; it is placed by the fragment whose
   anchored reads place the junction most reliably.

   A fragment passes when both sides are supported by at least two reads
   (`--lo-min`, `--ro-min`) and at least two of its one-sided reads cross over
   to the partner contig (`--partner-min`). Sequence without read support on
   one side of a split (an assembly gap, a collapsed repeat) gives one-sided
   reads too, but they do not continue on any other contig, and such a break is
   another kind of assembly inconsistency, not a switch. Where the junction
   borders a stretch without markers only one side has markers; such a fragment
   passes when at least `--one-side-min` (3) reads support that side and at
   least the fraction `--one-side-frac` (0.5) of them cross over to the
   partner.

   The position of the event is where the anchored reads place it: with both
   directions between the larger lower end and the smaller upper end, with one
   direction in the middle of its bracket. A direction counts from two reads
   on. Where reads support the markers on both sides of a split and none
   bridges it, the junction lies in the marker gap between them, which then
   bounds the wide brackets long reads give. Without anchored reads the middle
   of the marker gap is reported.

A split is *callable* when a complete loss of bridges would be significant
there; the callable fraction of the assembly is reported next to the events.

The model can be checked on an assembly known to be free of switches:
`kod.link.calibration.tsv` counts, by number of test reads, the callable splits
that lost 1 to 8 bridges against the number the model expected, in splits clear
of every split with P <= 0.01. Under the null the two agree; more observed than
expected means the P-values are too small for this library.

## Output

```
outdir/
  run.log                     full timestamped command log
  config.json                 the parameters of the run
  RESULTS_LINK.tsv            per-k window, rates, callable fraction, counts
  05_link/k<K>/
    kod.link.events.tsv       switch-error events
    kod.link.runs.tsv         every significant run, also the rejected ones (with the reason)
    kod.link.summary.json     window, hit rate, bridge rates, callable fraction
    kod.link.summary.tsv      the same as a table
    kod.link.sweep.tsv        number of events at other alpha values
    kod.link.uncallable.tsv.gz  regions in which a complete break could not have been called
    kod.link.unsupported.tsv.gz runs of markers without any supporting read
    kod.link.calibration.tsv  bridges lost against the model, by number of test reads
    kod.link.candidates.*     the candidate splits the events were called from
    markers.kept.tsv.gz       the marker panel used by the test
```

An event carries the counts of its split (`T`, `B`, `LO`, `RO`), the bridge
fraction and P-value, the partner contig with the number of left-only and
right-only reads that carry its markers (`lo_mix`, `ro_mix`) and the number
among them that are anchored (`lo_anchor`, `ro_anchor`), and the read-anchored
bounds of the junction (`anchor_lo`, `anchor_hi`; `own_lo`, `own_hi`, `own_n`
for the reads that leave the contig, `par_lo`, `par_hi`, `par_n` for those that
enter it). `pos` is the reported position, `start` and `end` span the marker
gap and the bounds. `split` is the candidate split the counts come from,
`run_splits` the number of significant splits of the run. `evidence` is
`two_sided` for a run supported from both sides and `one_sided` for a junction
supported from one side only. In `kod.link.runs.tsv` the column `reason` tells
why a run was not called (`low_support`, `one_sided`, `no_partner`).

## Options

| Option | Default | Meaning |
|---|---|---|
| `--assembly` | required | haplotype-resolved FASTA, plain or gzip |
| `--reads` | required | independent long reads, one file or a comma-separated list |
| `--outdir` | required | output directory |
| `--haplotypes` | `A,B` | comma-separated contig-name suffixes, one per haplotype |
| `--platform` | `ont` | free-text label for the read library (used in output names) |
| `--k` | `21` | k-mer size, or several values separated by commas |
| `--marker-spacing` | `300` | target spacing between selected markers |
| `--marker-min-spacing` | `150` | hard minimum spacing |
| `--marker-margin` | `200` | margin kept from contig ends |
| `--cn-max` | `3.0` | maximum read support of a marker relative to the median (repeats) |
| `--max-mem-gb` | `40` | memory cap of marker discovery |
| `--hap-jobs` | `1` | parallel processes for marker discovery |
| `--window` | `auto` | markers on each side of a split, or `auto` |
| `--window-span` | `auto` | bp limit of the window on each side, or `auto` (a quarter of the mean read length) |
| `--alpha` | `1e-6` | bridge P-value of a significant split |
| `--lo-min` | `2` | minimum reads supporting the left markers only |
| `--ro-min` | `2` | minimum reads supporting the right markers only |
| `--ratio-min` | `0` | minimum min/max of the two one-sided supports; 0 = off |
| `--max-gap` | `0` | non-significant splits allowed between two fragments of one run |
| `--no-merge-bounds` | off | do not join fragments whose anchored reads place the junction in overlapping ranges |
| `--partner-min` | `2` | one-sided reads that must continue on the partner contig; 0 = not required |
| `--one-side-min` | `3` | reads supporting the marked side of a junction next to a stretch without markers |
| `--one-side-frac` | `0.5` | fraction of them that must continue on the partner contig |
| `--partner-any-hit` | off | accept any hit of a one-sided read on another contig as partner evidence |
| `--tol-abs`, `--tol-frac` | `20`, `0.075` | tolerance of the implied alignment start of a hit |
| `--iso-dist` | `5000` | a hit with no other hit of the read within this distance on the contig is dropped as a chance match; 0 = off |
| `--threads` | `8` | worker threads |
| `--force` | off | overwrite a non-empty output directory |
| `--save-intermediates` | off | keep the marker tables and the scan evidence |

## Benchmark

The detector was evaluated on simulated polyploid Arabidopsis thaliana
assemblies with injected switch errors: 57 combinations of six ecotype
assemblies (Col-0, C24, Cvi-0, Kyo, Ler, Sha) with 2–6 haplotypes, switch
errors injected at 0.2, 0.5 and 1.0 per Mb, and Badread ONT reads simulated
from the original ecotype assemblies at 10×, 20× and 30× per haplotype with
mean read lengths of 10, 20 and 50 kb. 2736 runs in total, including 684
assemblies without any injected switch. A call counts as recovered when it lies
within 5 kb of either junction of a true event. See
[docs/benchmark.md](docs/benchmark.md) for the design, the scoring rules and
all result tables; the scripts that produced them are in
[benchmark/](benchmark/README.md).

99% mean read identity, 1539 runs with injected switches, pooled over runs:

| depth | runs | true events | precision | recall | F1 |
|---|---|---|---|---|---|
| 10× | 513 | 48,369 | 0.9965 | 0.9663 | 0.9812 |
| 20× | 513 | 48,369 | 0.9961 | 0.9847 | 0.9904 |
| 30× | 513 | 48,369 | 0.9955 | 0.9881 | 0.9918 |

The relative spread of recall over 10×/20×/30× is 0.022.

| ploidy | runs | precision | recall | F1 |
|---|---|---|---|---|
| 2 | 405 | 0.9969 | 0.9940 | 0.9955 |
| 3 | 540 | 0.9976 | 0.9875 | 0.9925 |
| 4 | 405 | 0.9959 | 0.9769 | 0.9863 |
| 5 | 162 | 0.9933 | 0.9632 | 0.9780 |
| 6 | 27 | 0.9939 | 0.9499 | 0.9714 |

| mean read length | precision | recall | F1 |
|---|---|---|---|
| 10 kb | 0.9985 | 0.9597 | 0.9787 |
| 20 kb | 0.9967 | 0.9848 | 0.9907 |
| 50 kb | 0.9931 | 0.9946 | 0.9939 |

Stress set with a mean read identity of 95% (range 67–99%), 10× only:

| read length | precision | recall | F1 |
|---|---|---|---|
| 10 kb | 0.9993 | 0.7367 | 0.8482 |
| 20 kb | 0.9984 | 0.9051 | 0.9495 |
| 50 kb | 0.9910 | 0.9748 | 0.9828 |

In the 684 assemblies without an injected switch the detector makes 12 calls
(5.0e-5 per Mb of testable sequence at 99% identity), all of them with 50 kb
reads. Matched calls lie a median of 88 bp from the true junction; 97.6% lie
within 1 kb.

One run of an Arabidopsis-sized assembly (about 120 Mb per haplotype) takes a
median of 6.5 minutes on 6 cores over the whole benchmark.

## Limitations

- Junctions in stretches without markers, where the haplotypes are locally
  identical or no read spans the region, cannot be placed precisely. The
  callable fraction and the uncallable regions are reported so that such
  regions are not mistaken for error-free sequence. They dominate the missed
  events at low depth and low read identity.
- Two junctions whose anchored reads place them in overlapping ranges are
  reported as one event: typically less than 1 kb apart for junctions with
  reads in both directions, up to a few kb where one side has no markers.
- A direction of the junction bounds counts from two anchored reads on.
- The reads must come from the true haplotypes. Reads simulated or sampled
  from the chimeric assembly itself would agree with it everywhere and no
  switch could be detected.
- The benchmark used k = 21; other k values are available but were not
  evaluated at this scale.
