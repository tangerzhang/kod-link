#!/usr/bin/env python3
"""Normalize the six Arabidopsis assemblies to Chr1-Chr5 only.

Raw assemblies come from two naming conventions:
  - Jiao & Schneeberger 2020 chromosome-level assemblies (C24, Cvi-0, Kyo, Ler, Sha)
  - Ensembl Plants TAIR10 (Col-0): chromosome names "1".."5", plus Mt/Pt

Output: data/genomes/<ecotype>.fa.gz with headers >Chr1 .. >Chr5
"""
import gzip
import hashlib
import os
import re
import sys

ROOT = os.environ.get("BENCH_ROOT", os.path.abspath("benchmark_data"))
RAW = os.path.join(ROOT, "data/genomes/raw")
OUT = os.path.join(ROOT, "data/genomes")
MANI = os.path.join(ROOT, "data/manifests")

RAW_FILES = {
    "C24": "C24.chr.all.v2.0.fasta.gz",
    "Cvi-0": "Cvi-0.chr.all.v2.0.fasta.gz",
    "Kyo": "Kyo.chr.all.v2.0.fasta.gz",
    "Ler": "Ler.chr.all.v2.0.fasta.gz",
    "Sha": "Sha.chr.all.v2.0.fasta.gz",
    "Col-0": "Col-0.TAIR10.fa.gz",
}

WANT = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]


def open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def canon(name):
    """Map a header's first token to Chr1..Chr5, or None if not a nuclear chromosome."""
    tok = name.split()[0].lstrip(">")
    t = tok
    for pref in ("Chr", "chr", "CHR"):
        if t.startswith(pref):
            t = t[len(pref):]
            break
    t = t.split(":")[0].split("_")[0].split(".")[0]
    if t in ("1", "2", "3", "4", "5"):
        return "Chr" + t
    return None


def md5(path, chunk=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(MANI, exist_ok=True)
    rows = []
    for eco, fname in RAW_FILES.items():
        raw = os.path.join(RAW, fname)
        if not os.path.exists(raw):
            sys.exit("missing raw file: " + raw)
        seqs = {}
        name = None
        buf = []
        with open_maybe_gz(raw) as fh:
            for line in fh:
                if line.startswith(">"):
                    if name is not None and canon(name):
                        c = canon(name)
                        if c in seqs:
                            sys.exit("duplicate %s in %s" % (c, raw))
                        seqs[c] = "".join(buf)
                    name = line.rstrip("\n")
                    buf = []
                else:
                    buf.append(line.strip())
            if name is not None and canon(name):
                c = canon(name)
                if c in seqs:
                    sys.exit("duplicate %s in %s" % (c, raw))
                seqs[c] = "".join(buf)
        missing = [c for c in WANT if c not in seqs]
        if missing:
            sys.exit("%s missing %s (found %s)" % (eco, missing, list(seqs)))
        out = os.path.join(OUT, eco + ".fa.gz")
        with gzip.open(out, "wt", compresslevel=6) as fh:
            for c in WANT:
                s = seqs[c]
                fh.write(">%s\n" % c)
                for i in range(0, len(s), 60):
                    fh.write(s[i:i + 60] + "\n")
        total = sum(len(seqs[c]) for c in WANT)
        n_bases = sum(seqs[c].upper().count("N") for c in WANT)
        rows.append((eco, fname, md5(out), total, n_bases,
                     ",".join(str(len(seqs[c])) for c in WANT)))
        print("%s total=%d N=%d" % (eco, total, n_bases), flush=True)

    with open(os.path.join(MANI, "genome_manifest.tsv"), "w") as fh:
        fh.write("ecotype\traw_file\tmd5\tbases\tN_bases\tchr_lengths\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
