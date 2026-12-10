#!/usr/bin/env python3
"""Build one non-overlapping collinear chain per chromosome pair.

Using every alignments as mapping substrate lets repeat-derived short blocks
act as "homologous" anchors, which can map a breakpoint megabases away and
duplicate sequence in the chimeric contig. Instead we keep a single greedy
non-overlapping chain per (ecotype pair, chromosome), so mapping is monotonic
and coordinate drift stays small.

Outputs
  collinear_blocks.tsv : chain blocks used for coordinate mapping
  collinear_union.tsv  : merged chain intervals, where breakpoints may be placed
"""
import glob
import gzip
import os
import sys

ROOT = os.environ.get("BENCH_ROOT", os.path.abspath("benchmark_data"))
ALN = os.path.join(ROOT, "data/alignments")
OUT = os.path.join(ROOT, "data/manifests")

MIN_BLOCK = 10_000
MIN_IDENT = 0.85
MIN_MAPQ = 10
MAX_OVERLAP = 0.10


def merge(intervals):
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def main():
    blocks, unions = [], []
    for paf in sorted(glob.glob(os.path.join(ALN, "*.paf.gz"))):
        base = os.path.basename(paf)[:-len(".paf.gz")]
        a, b = base.split("__")
        per_chr = {}
        with gzip.open(paf, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12:
                    continue
                q, t = f[0], f[5]
                if q != t or f[4] != "+":
                    continue
                qs, qe, ts, te = int(f[2]), int(f[3]), int(f[7]), int(f[8])
                nmatch, alen, mapq = int(f[9]), int(f[10]), int(f[11])
                if alen < MIN_BLOCK or mapq < MIN_MAPQ:
                    continue
                ident = nmatch / float(alen) if alen else 0.0
                if ident < MIN_IDENT:
                    continue
                per_chr.setdefault(q, []).append((alen, qs, qe, ts, te, ident, mapq))

        for chrom, lst in sorted(per_chr.items()):
            # greedy non-overlapping chain, longest anchors first
            lst.sort(reverse=True)
            chosen = []
            for alen, qs, qe, ts, te, ident, mapq in lst:
                ok = True
                for c in chosen:
                    ov = min(qe, c[2]) - max(qs, c[1])
                    if ov > MAX_OVERLAP * min(qe - qs, c[2] - c[1]):
                        ok = False
                        break
                if ok:
                    chosen.append((alen, qs, qe, ts, te, ident, mapq))
            chosen.sort(key=lambda x: x[1])
            for i, (alen, qs, qe, ts, te, ident, mapq) in enumerate(chosen):
                blocks.append((a, chrom, qs, qe, b, chrom, ts, te, i, alen,
                               round(ident, 4), mapq))
            u = merge([(x[1], x[2]) for x in chosen])
            for s, e in u:
                unions.append((a, chrom, b, chrom, s, e))
            ur = merge([(x[3], x[4]) for x in chosen])
            for s, e in ur:
                unions.append((b, chrom, a, chrom, s, e))
            span = max([x[2] for x in chosen], default=1)
            usum = sum(e - s for s, e in u)
            print("%s-%s %s chain_blocks=%d union=%d/%d (%.1f%%)" %
                  (a, b, chrom, len(chosen), usum, span,
                   100.0 * usum / max(1, span)), flush=True)

    path = os.path.join(OUT, "collinear_blocks.tsv")
    with open(path, "w") as fh:
        fh.write("eco_a\tchr_a\ta_start\ta_end\teco_b\tchr_b\tb_start\tb_end\t"
                 "chain\taln_len\tidentity\tmapq\n")
        for r in blocks:
            fh.write("\t".join(str(x) for x in r) + "\n")
    upath = os.path.join(OUT, "collinear_union.tsv")
    with open(upath, "w") as fh:
        fh.write("eco_a\tchr_a\teco_b\tchr_b\tstart\tend\n")
        for r in unions:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("blocks:", len(blocks), "union:", len(unions))


if __name__ == "__main__":
    main()
