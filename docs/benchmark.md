# Benchmark

How `kod link` was evaluated, and every result table. The scripts are in
[../benchmark/](../benchmark/README.md); the tables below are also shipped as
files in [../benchmark/results/](../benchmark/results/).

## Design

**Assemblies.** Six Arabidopsis thaliana ecotype assemblies (Col-0, C24, Cvi-0,
Kyo, Ler, Sha), normalised to chromosomes Chr1–Chr5. Every combination of 2 to
6 ecotypes gives one assembly with that many haplotypes, one ecotype per
haplotype: 15 + 20 + 15 + 6 + 1 = **57 combinations**. Each haplotype is about
120 Mb.

**Injected switch errors.** Within each chromosome the haplotypes are randomly
paired, and each pair exchanges segments alternately at boundaries of the
collinear chain between the two ecotypes (minimap2 `-x asm5` pairwise
alignments, chained greedily into non-overlapping blocks of at least 10 kb with
at least 85% identity and mapping quality 10). Breakpoints are therefore exact
alignment endpoints, at least 100 kb apart and 100 kb from the contig ends.
Densities: **0.2, 0.5 and 1.0 exchanges per Mb and haplotype pair**. One
exchange is one event with a junction on each of the two contigs. The truth
table records both junctions in the coordinates of the injected assembly, with
the source ecotype on each side. Zero-injection controls of every combination
are built the same way without any exchange.

**Reads.** Badread (`nanopore2020` error and quality models, no adapters, junk,
random or chimeric reads) simulates ONT reads **from the pristine ecotype
assemblies, never from the injected targets**: a switch error is exactly a
junction that the reads of the true haplotypes do not support, and reads taken
from the chimeric assembly would agree with it everywhere. Per-ecotype
libraries are mixed per combination and scanned as one library.

| read set | mean identity (measured) | identity range | mean read lengths (measured) | depths per haplotype |
|---|---|---|---|---|
| 99% | 98.99% | 93.8–100% | 10.0 / 19.9 / 49.7 kb | 10×, 20×, 30× |
| stress | 95.02% | 67–99.3% | 9.8 / 19.7 / 49.3 kb | 10× |

Read length distributions are lognormal with standard deviations of 5, 10 and
25 kb. Identity and length were measured from the read names of all six
ecotypes, not taken from the file names.

**Runs.** 57 combinations x 3 densities x 9 conditions = **1539** runs at 99%
identity, 57 x 3 x 3 = **513** stress runs, and 57 x 12 = **684** zero-injection
controls: **2736 runs**, each `kod link --k 21` with default settings (alpha
1e-6). Each 99% condition holds 48,369 true events.

**Scoring.** A prediction matches an event when it lies within **5 kb** of
either of its two junctions. Matching is greedy by distance, one prediction per
event and contig: the call on the partner contig is redundant evidence of the
same event, not a false positive, while a further call on a contig that already
matched is a false positive. Precision, recall and F1 are micro-averaged (TP,
FP and FN pooled over the runs of a group). Missed events are classified as
*uncallable* (no complete loss of bridges would be significant at either
junction), *rejected* by a support filter, *merged* with a neighbouring event,
or *no significant split* within 5 kb.

## Results at 99% read identity

| depth | runs | true events | TP | FP | FN | precision | recall | F1 | callable | median distance | FN: uncallable / rejected / no split |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 10x | 513 | 48,369 | 46,738 | 163 | 1,631 | 0.9965 | 0.9663 | 0.9812 | 87.1% | 85 bp | 1631 (79% / 14% / 8%) |
| 20x | 513 | 48,369 | 47,627 | 185 | 742 | 0.9961 | 0.9847 | 0.9904 | 96.1% | 89 bp | 742 (64% / 22% / 18%) |
| 30x | 513 | 48,369 | 47,795 | 214 | 574 | 0.9955 | 0.9881 | 0.9918 | 97.1% | 91 bp | 574 (52% / 28% / 24%) |

Recall changes by 2.2% (relative) between 10× and 30×: the per-read null model
absorbs the depth. What changes is mostly the callable fraction of the
assembly.

| mean read length | TP | FP | FN | precision | recall | F1 | callable | median distance |
|---|---|---|---|---|---|---|---|---|
| 10 kb | 46,419 | 71 | 1,950 | 0.9985 | 0.9597 | 0.9787 | 88.7% | 86 bp |
| 20 kb | 47,633 | 157 | 736 | 0.9967 | 0.9848 | 0.9907 | 94.2% | 89 bp |
| 50 kb | 48,108 | 334 | 261 | 0.9931 | 0.9946 | 0.9939 | 97.4% | 90 bp |

| ploidy | runs | true events | TP | FP | FN | precision | recall | F1 | callable |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 405 | 27,207 | 27,045 | 83 | 162 | 0.9969 | 0.9940 | 0.9955 | 96.9% |
| 3 | 540 | 36,270 | 35,817 | 85 | 453 | 0.9976 | 0.9875 | 0.9925 | 93.7% |
| 4 | 405 | 54,414 | 53,155 | 220 | 1,259 | 0.9959 | 0.9769 | 0.9863 | 91.5% |
| 5 | 162 | 21,762 | 20,962 | 142 | 800 | 0.9933 | 0.9632 | 0.9780 | 89.6% |
| 6 | 27 | 5,454 | 5,181 | 32 | 273 | 0.9939 | 0.9499 | 0.9714 | 88.0% |

| injected switches per Mb | TP | FP | FN | precision | recall | F1 |
|---|---|---|---|---|---|---|
| 0.2 | 17,006 | 27 | 274 | 0.9984 | 0.9841 | 0.9912 |
| 0.5 | 41,990 | 137 | 688 | 0.9967 | 0.9839 | 0.9903 |
| 1.0 | 83,164 | 398 | 1,985 | 0.9952 | 0.9767 | 0.9859 |

| read identity | depth | mean read length | runs | true events | TP | FP | FN | precision | recall | F1 | callable |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 99% | 10x | 10 kb | 171 | 16,123 | 15,033 | 19 | 1,090 | 0.9987 | 0.9324 | 0.9644 | 78.4% |
| 99% | 10x | 20 kb | 171 | 16,123 | 15,703 | 42 | 420 | 0.9973 | 0.9740 | 0.9855 | 88.5% |
| 99% | 10x | 50 kb | 171 | 16,123 | 16,002 | 102 | 121 | 0.9937 | 0.9925 | 0.9931 | 94.4% |
| 99% | 20x | 10 kb | 171 | 16,123 | 15,640 | 23 | 483 | 0.9985 | 0.9700 | 0.9841 | 92.8% |
| 99% | 20x | 20 kb | 171 | 16,123 | 15,941 | 55 | 182 | 0.9966 | 0.9887 | 0.9926 | 96.7% |
| 99% | 20x | 50 kb | 171 | 16,123 | 16,046 | 107 | 77 | 0.9934 | 0.9952 | 0.9943 | 98.8% |
| 99% | 30x | 10 kb | 171 | 16,123 | 15,746 | 29 | 377 | 0.9982 | 0.9766 | 0.9873 | 94.7% |
| 99% | 30x | 20 kb | 171 | 16,123 | 15,989 | 60 | 134 | 0.9963 | 0.9917 | 0.9940 | 97.5% |
| 99% | 30x | 50 kb | 171 | 16,123 | 16,060 | 125 | 63 | 0.9923 | 0.9961 | 0.9942 | 99.1% |

## Stress set (95% identity, 10x)

| mean read length | runs | TP | FP | FN | precision | recall | F1 | callable | FN uncallable | median distance |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 kb | 171 | 11,878 | 8 | 4,245 | 0.9993 | 0.7367 | 0.8482 | 40.1% | 95% | 99 bp |
| 20 kb | 171 | 14,593 | 23 | 1,530 | 0.9984 | 0.9051 | 0.9495 | 59.0% | 92% | 115 bp |
| 50 kb | 171 | 15,717 | 143 | 406 | 0.9910 | 0.9748 | 0.9828 | 72.3% | 79% | 118 bp |

Most missed events here are uncallable: at 95% identity fewer reads hit enough
markers for a complete loss of bridges to be significant, especially with 10 kb
reads (40% of the assembly callable). More depth or longer reads, not a looser
rule, is what recovers them.

## Assemblies without injected switches

| group | runs | calls | calls per Mb |
|---|---|---|---|
| all read sets, depth 10x | 342 | 2 | 1.5e-05 |
| all read sets, depth 20x | 171 | 2 | 3.0e-05 |
| all read sets, depth 30x | 171 | 8 | 1.2e-04 |
| ploidy 2 | 180 | 0 | 0.0e+00 |
| ploidy 3 | 240 | 2 | 2.3e-05 |
| ploidy 4 | 180 | 6 | 7.0e-05 |
| ploidy 5 | 72 | 4 | 9.4e-05 |
| ploidy 6 | 12 | 0 | 0.0e+00 |
| 99% identity, all depths | 513 | 10 | 5.0e-05 |
| 95% identity, 10x | 171 | 2 | 3.0e-05 |

The 12 calls come from six loci, all with 50 kb reads, each shared by two to
four combinations (for example Chr1:382,581 in four of them). They have exactly
the minimum of two anchored reads. 682 of the 684 runs report nothing.

## Positioning

Matched calls lie a median of **88 bp** from the true junction at 99% identity
(55% within 100 bp, 97.6% within 1 kb) and 109 bp in the stress set (96.7%
within 1 kb).

## Where the remaining errors are

**False-positive calls at 99% identity: 562 in 357 of the 1539 runs** (1182
runs have none).

| class | calls | comment |
|---|---|---|
| within 5 kb of a junction already called on the same contig | 11 | repeat reports of one junction |
| 5–50 kb from a true junction of the contig | 343 | 183 of them next to an event detected elsewhere |
| more than 50 kb from any true junction of the contig | 208 | at 51 loci; 164 calls at 19 loci appear in at least 6 of the 12 conditions of the same assembly |

327 of these calls are the only call of an event that is missed at its listed
position: the event is detected, but 5–300 kb away from where the truth places
it (median 68 kb). At 95% identity the same picture: 174 false-positive calls,
3 of them repeat reports.

**A limitation of this benchmark's truth.** The recurring calls of the last two
rows mark real sequence transitions of the target assemblies, not noise of the
detector. At four such loci the sequence on both sides of the listed junction
comes from the same source genome, so there is nothing to detect there, while
at the reported position the sequence changes abruptly from one ecotype to
sequence shared by all of them (checked by matching the k-mers of 2 kb flanks
against the six genomes). These are exchanges whose two sources are locally
indistinguishable, mostly in the last block of a chromosome: the visible
transition is 68–175 kb away from the listed junction. Each one is scored as a
false positive plus a missed event. The truth tables were left unchanged.

**Missed events at 99% identity: 2947 of 145,107.**

| reason | events | share |
|---|---|---|
| uncallable at both junctions | 2071 | 70% |
| rejected by a support filter | 560 | 19% |
| no significant split within 5 kb | 405 | 14% |

By depth the uncallable share falls from 79% (10×) to 52% (30×), and the share
without a significant split rises from 8% to 24%: with more evidence the
remaining misses are junctions inside stretches without markers, where the
split that sees them lies further than 5 kb away.

## Event rules

Variants of the event calling, rescored from the same candidate tables at alpha
1e-6 (pooled over the 1539 runs at 99% identity). `default` joins fragments
whose anchored reads place the junction in overlapping ranges and judges each
fragment on its own; `max_gapN` joins fragments only by split distance, without
range merging; `bounds_gapN` adds split-distance merging on top of range
merging.

| rule | TP | FP | FN | precision | recall | F1 | control calls (99% / 95%) |
|---|---|---|---|---|---|---|---|
| default | 142,160 | 562 | 2,947 | 0.9961 | 0.9797 | 0.9878 | 10 / 2 |
| max_gap0 | 142,161 | 1,936 | 2,946 | 0.9866 | 0.9797 | 0.9831 | 10 / 2 |
| max_gap1 | 142,160 | 1,422 | 2,947 | 0.9901 | 0.9797 | 0.9849 | 10 / 2 |
| max_gap2 | 142,160 | 1,245 | 2,947 | 0.9913 | 0.9797 | 0.9855 | 10 / 2 |
| max_gap3 | 142,160 | 1,112 | 2,947 | 0.9922 | 0.9797 | 0.9859 | 10 / 2 |
| bounds_gap0 | 142,160 | 562 | 2,947 | 0.9961 | 0.9797 | 0.9878 | 10 / 2 |
| bounds_gap1 | 142,160 | 559 | 2,947 | 0.9961 | 0.9797 | 0.9878 | 10 / 2 |
| bounds_gap2 | 142,160 | 558 | 2,947 | 0.9961 | 0.9797 | 0.9878 | 10 / 2 |
| bounds_gap5 | 142,160 | 557 | 2,947 | 0.9961 | 0.9797 | 0.9878 | 10 / 2 |
| two_sided_only | 139,344 | 126 | 5,763 | 0.9991 | 0.9603 | 0.9793 | 10 / 2 |
| no_partner_rule | 139,465 | 30,204 | 5,642 | 0.8220 | 0.9611 | 0.8861 | 10195 / 590 |
| any_hit_partner | 142,162 | 1,653 | 2,945 | 0.9885 | 0.9797 | 0.9841 | 41 / 53 |
| one_side_frac30 | 142,307 | 719 | 2,800 | 0.9950 | 0.9807 | 0.9878 | 15 / 9 |
| one_side_frac0 | 142,385 | 1,585 | 2,722 | 0.9890 | 0.9812 | 0.9851 | 257 / 23 |

Requiring both sides (`two_sided_only`) buys precision 0.9991 at the cost of
recall 0.9603; lowering the one-sided partner fraction to 0.3
(`one_side_frac30`) raises recall to 0.9807 with 719 instead of 562
false-positive calls and 15 instead of 10 control calls.

## Significance threshold

| alpha | 10x: P / R / F1 | 20x: P / R / F1 | 30x: P / R / F1 |
|---|---|---|---|
| 0.001 | 0.9952 / 0.9765 / 0.9857 | 0.9958 / 0.9871 / 0.9914 | 0.9954 / 0.9900 / 0.9927 |
| 0.0001 | 0.9955 / 0.9740 / 0.9846 | 0.9959 / 0.9864 / 0.9911 | 0.9955 / 0.9893 / 0.9924 |
| 1e-05 | 0.9959 / 0.9712 / 0.9834 | 0.9960 / 0.9857 / 0.9908 | 0.9954 / 0.9888 / 0.9921 |
| 1e-06 | 0.9965 / 0.9663 / 0.9812 | 0.9961 / 0.9847 / 0.9904 | 0.9955 / 0.9881 / 0.9918 |
| 1e-07 | 0.9969 / 0.9609 / 0.9785 | 0.9963 / 0.9834 / 0.9898 | 0.9956 / 0.9877 / 0.9916 |
| 1e-08 | 0.9974 / 0.9546 / 0.9755 | 0.9965 / 0.9822 / 0.9893 | 0.9959 / 0.9870 / 0.9914 |

## Model check

On the control assemblies the model should predict how many callable splits
lose bridges. Observed / expected, pooled over the bins of test-read counts:

| read set | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| 99% controls | 1.03 | 1.06 | 1.06 | 1.00 | 0.89 | 0.77 | 0.73 | 0.74 |
| 99% injected | 1.02 | 1.03 | 1.02 | 0.97 | 0.87 | 0.78 | 0.82 | 0.88 |
| stress controls | 1.08 | 1.13 | 1.12 | 1.04 | 0.90 | 0.75 | 0.60 | 0.47 |

The null model is calibrated where it matters and conservative in the far tail:
slightly more splits than expected lose one to four bridges, fewer than
expected lose five or more.

## Runtime

2736 runs of 6 cores each: median 392 s per run (range 311–629 s), 75 minutes of
wall time for the whole benchmark on a shared partition. Marker discovery
dominates; it is capped at 20 GB of memory in these runs.

## Scope

- One k-mer size (21) was evaluated at this scale.
- The stress set has 10× only; its recall is bounded by the callable fraction.
- Two junctions closer than the ranges their anchored reads give are reported
  as one event (typically under 1 kb with reads in both directions).
- Reads were simulated without chimeras; chimeric reads of a real library can
  look like reads that cross a junction, which is why partner evidence requires
  at least two anchored reads and a direction of the bounds counts from two
  reads on.
