#!/usr/bin/env python3
"""Sanity-check injected target assemblies against their truth tables.

Verifies that (1) each junction really switches from the declared left ecotype
to the declared right ecotype, and (2) contig lengths stay within the range
spanned by the contributing haplotypes.
"""
import gzip
import os
import sys
from collections import Counter, defaultdict

ROOT = os.environ.get("BENCH_ROOT", os.path.abspath("benchmark_data"))


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if name:
            seqs[name] = "".join(buf)
    return seqs


def check(combo, dtag, win=100):
    tgt = read_fasta(os.path.join(ROOT, "targets/initial", "%s_%s.fa.gz" % (combo, dtag)))
    rows = [l.rstrip("\n").split("\t") for l in
            open(os.path.join(ROOT, "truth", "%s_%s.tsv" % (combo, dtag)))][1:]
    ecos = {r[5]: r[11] for r in rows if r[11]}
    # haplotype -> ecotype from the truth labels is ambiguous; use haplotype map
    hmap = {}
    with open(os.path.join(ROOT, "data/manifests/haplotype_map.tsv")) as fh:
        fh.readline()
        for line in fh:
            cid, pl, hap, eco = line.rstrip("\n").split("\t")
            if cid == combo:
                hmap[hap] = eco
    src = {e: read_fasta(os.path.join(ROOT, "data/genomes", e + ".fa.gz"))
           for e in set(hmap.values())}
    ok = bad = 0
    for r in rows:
        chr_, hap, contig, pos = r[4], r[5], r[6], int(r[7])
        sl, sr = r[11], r[12]
        s = tgt[contig]
        left = s[max(0, pos - win):pos]
        right = s[pos:pos + win]
        good = (left in src[sl][chr_]) and (right in src[sr][chr_])
        if good:
            ok += 1
        else:
            bad += 1
            if bad <= 5:
                print("  BAD", r[0], contig, pos, sl, sr)
    print("%s %s: junctions ok=%d bad=%d (%.1f%%)" % (combo, dtag, ok, bad,
                                                      100.0 * ok / max(1, ok + bad)))
    for contig in sorted(tgt):
        c, h = contig.rsplit("_", 1)
        own = len(src[hmap[h]][c])
        L = len(tgt[contig])
        flag = "OK" if abs(L - own) <= 0.15 * own else "LEN_OUT"
        print("  %-10s len=%d own=%d diff=%+d %s" % (contig, L, own, L - own, flag))


if __name__ == "__main__":
    # e.g. python verify_targets.py C001:d1p0 C057:d1p0; without arguments a few examples
    pairs = [a.split(":") for a in sys.argv[1:]] or [("C001", "d1p0"), ("C030", "d1p0"), ("C057", "d1p0")]
    for combo, dtag in pairs:
        if os.path.exists(os.path.join(ROOT, "truth", "%s_%s.tsv" % (combo, dtag))):
            check(combo, dtag)
