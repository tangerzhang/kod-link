#!/usr/bin/env python3
"""Generate a haplotype-resolved assembly with switch errors and reads from the
true haplotypes.

``--ploidy`` haplotypes are created from random sequences by substitutions, so
they stand for the homologues of one individual. Reads are sampled from these
true haplotypes with substitution and indel errors. ``--switches`` times a
segment is exchanged between two random haplotypes at a random breakpoint; each
exchange is one switch error with a breakpoint on each of the two contigs. The
chimeric haplotypes are written as the assembly and the breakpoints as a truth
table.
"""
import argparse
import gzip
import os
import random

_COMP = bytes.maketrans(b"ACGT", b"TGCA")
_ALT = {65: b"CGT", 67: b"AGT", 71: b"ACT", 84: b"ACG"}


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


def random_seq(rng, length):
    return bytes(rng.choice(b"ACGT") for _ in range(length))


def diverge(seq, rng, rate):
    out = bytearray(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice(_ALT[out[i]])
    return bytes(out)


def short_len(rng):
    return 1 + int(rng.expovariate(0.5))


def mutate(seq, rng, sub, indel):
    """Apply substitutions and short indels at the given per-base rates."""
    out = bytearray()
    last, i, n = 0, 0, len(seq)
    while True:
        i += int(rng.expovariate(sub + indel))
        if i >= n:
            break
        out += seq[last:i]
        r = rng.random() * (sub + indel)
        if r < sub:
            out.append(rng.choice(_ALT[seq[i]]))
            i += 1
        elif r < sub + indel / 2:
            i += short_len(rng)
        else:
            out += bytes(rng.choice(b"ACGT") for _ in range(short_len(rng)))
        last = min(i, n)
    out += seq[last:]
    return bytes(out)


def write_fasta(path, records):
    with gzip.open(path, "wt") as fh:
        for name, seq in records:
            fh.write(">%s\n" % name)
            text = seq.decode()
            for i in range(0, len(text), 60):
                fh.write(text[i:i + 60] + "\n")


def write_fastq(path, reads):
    with gzip.open(path, "wt") as fh:
        for name, seq in reads:
            text = seq.decode()
            fh.write("@%s\n%s\n+\n%s\n" % (name, text, "I" * len(text)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--ploidy", type=int, default=2)
    parser.add_argument("--contigs", type=int, default=3)
    parser.add_argument("--length", type=int, default=300_000)
    parser.add_argument("--divergence", type=float, default=0.01)
    parser.add_argument("--coverage", type=float, default=10.0)
    parser.add_argument("--read-len", type=int, default=10_000)
    parser.add_argument("--read-sd", type=int, default=3_000)
    parser.add_argument("--error-rate", type=float, default=0.01)
    parser.add_argument("--switches", type=int, default=6)
    parser.add_argument("--min-switch-gap", type=int, default=30_000)
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()
    if args.ploidy < 2:
        raise SystemExit("--ploidy must be at least 2")
    os.makedirs(args.outdir, exist_ok=True)
    rng = random.Random(args.seed)
    haps = ["h%d" % (i + 1) for i in range(args.ploidy)]

    # true haplotypes, then the switch errors that turn them into the assembly
    true_hap = []
    for c in range(args.contigs):
        base = random_seq(rng, args.length)
        true_hap.append([base] + [diverge(base, rng, args.divergence)
                                  for _ in range(args.ploidy - 1)])
    # Each assembled haplotype is a list of (source haplotype, sequence) pieces,
    # so the truth is read off the final pieces: exchanging with an already
    # chimeric partner can move an earlier breakpoint onto another contig.
    pieces = [[[(h, true_hap[c][h])] for h in range(args.ploidy)]
              for c in range(args.contigs)]

    def split_at(pieces_list, pos):
        """Make a piece boundary at pos; return its index."""
        offset = 0
        for i, (src, seq) in enumerate(pieces_list):
            if offset == pos:
                return i
            if offset < pos < offset + len(seq):
                cut = pos - offset
                pieces_list[i:i + 1] = [(src, seq[:cut]), (src, seq[cut:])]
                return i + 1
            offset += len(seq)
        return len(pieces_list)

    breaks = [[] for _ in range(args.contigs)]
    placed = 0
    attempts = 0
    while placed < args.switches and attempts < 1000 * max(1, args.switches):
        attempts += 1
        c = rng.randrange(args.contigs)
        pos = rng.randint(2 * args.read_len, args.length - 2 * args.read_len)
        if any(abs(pos - p) < args.min_switch_gap for p in breaks[c]):
            continue
        a, b = rng.sample(range(args.ploidy), 2)
        breaks[c].append(pos)
        ia, ib = split_at(pieces[c][a], pos), split_at(pieces[c][b], pos)
        pieces[c][a][ia:], pieces[c][b][ib:] = pieces[c][b][ib:], pieces[c][a][ia:]
        placed += 1

    junctions = []      # (event_id, contig, haplotype, pos, partner haplotype or "")
    for c in range(args.contigs):
        found = {}
        for h in range(args.ploidy):
            offset = 0
            for i, (src, seq) in enumerate(pieces[c][h]):
                if i > 0 and src != pieces[c][h][i - 1][0]:
                    found.setdefault(offset, []).append((h, pieces[c][h][i - 1][0], src))
                offset += len(seq)
        for pos, entries in sorted(found.items()):
            for h, left, right in entries:
                partner = [e[0] for e in entries if e[0] != h]
                junctions.append(("%d_%d" % (c, pos), c, h, pos, left, right,
                                  haps[partner[0]] if partner else ""))

    with open(os.path.join(args.outdir, "truth.tsv"), "w") as fh:
        fh.write("event_id\tcontig\thaplotype\ttarget_contig\ttarget_pos\t"
                 "partner_haplotype\tpartner_contig\tpartner_pos\n")
        for eid, c, h, pos, left, right, partner in junctions:
            fh.write("%s\tc%d\t%s\tc%d_%s\t%d\t%s\t%s\t%d\n" %
                     (eid, c, haps[h], c, haps[h], pos, partner,
                      "c%d_%s" % (c, partner) if partner else "", pos))

    write_fasta(os.path.join(args.outdir, "switch.asm.fa.gz"),
                [("c%d_%s" % (c, h), b"".join(seq for _, seq in pieces[c][h_i]))
                 for c in range(args.contigs)
                 for h_i, h in enumerate(haps)])

    # reads from the true haplotypes
    sub, indel = args.error_rate * 0.5, args.error_rate * 0.5
    reads = []
    for c in range(args.contigs):
        for h_i in range(args.ploidy):
            seq = true_hap[c][h_i]
            for _ in range(int(round(args.coverage * len(seq) / float(args.read_len)))):
                start = rng.randint(0, len(seq) - 500)
                length = max(500, min(int(rng.gauss(args.read_len, args.read_sd)),
                                      len(seq) - start))
                piece = mutate(seq[start:start + length], rng, sub, indel)
                if rng.random() < 0.5:
                    piece = revcomp(piece)
                reads.append(("r%d_c%d_%s_%d" % (len(reads), c, haps[h_i], start), piece))
    write_fastq(os.path.join(args.outdir, "switch.reads.fq.gz"), reads)
    print("assembly: %d contigs x %d haplotypes, %d bp" % (args.contigs, args.ploidy, args.length))
    print("reads: %d, %s per haplotype" % (len(reads), args.coverage))
    print("junctions (contig, haplotype, breakpoint):",
          sorted((j[1], j[2], j[3]) for j in junctions))


if __name__ == "__main__":
    main()
