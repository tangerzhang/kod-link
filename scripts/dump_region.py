#!/usr/bin/env python3
"""Dump the marker hits of the reads over one region of a run with saved intermediates.

A diagnostic for looking at a call read by read: which reads carry markers of
the contig around a junction, where they stop, and which other contigs they
hit. Reads one (run, region) from ``01_markers/k*/markers.k*.tsv.gz``,
``03_scan/k*/scan.evidence.bin`` and ``scan.names.tsv.gz``; hits on other
contigs are marked with ``*``.

  python scripts/dump_region.py --run results/run --k 21 \
      --contig Chr2_h3 --from 18195000 --to 18240000 [--pad 15000]

The run directory must have been written with ``--save-intermediates``.
"""
import argparse
import gzip
import os
import struct
import sys



def read_markers(path):
    """marker index -> (contig, pos)"""
    out = []
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ic, ip = hdr.index("contig_name"), hdr.index("pos")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > ip:
                out.append((f[ic], int(f[ip])))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True, help="run directory with saved intermediates")
    ap.add_argument("--k", type=int, default=21)
    ap.add_argument("--contig", required=True)
    ap.add_argument("--from", type=int, required=True, dest="start")
    ap.add_argument("--to", type=int, required=True, dest="end")
    ap.add_argument("--pad", type=int, default=15000, help="shown region is widened by this on both sides")
    ap.add_argument("--compact", action="store_true",
                    help="one block per contig per read (contig:first-last(n) in read order) instead of every hit")
    ap.add_argument("--min-hits", type=int, default=1,
                    help="show reads with at least this many hits on other contigs (1: every read)")
    args = ap.parse_args()
    run = os.path.abspath(args.run)
    kdir = os.path.join(run, "01_markers", "k%d" % args.k)
    markers = read_markers(os.path.join(kdir, "markers.k%d.tsv.gz" % args.k))
    names = {}
    with gzip.open(os.path.join(run, "03_scan", "k%d" % args.k, "scan.names.tsv.gz"), "rt") as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            names[int(f[0])] = f[1]
    lo, hi = args.start - args.pad, args.end + args.pad
    print("markers: %d; reads with a name: %d" % (len(markers), len(names)))
    print("markers on %s in [%d, %d):" % (args.contig, args.start, args.end))
    print("  " + " ".join(str(pos) for c, pos in markers
                          if c == args.contig and args.start <= pos < args.end))

    shown = 0
    with open(os.path.join(run, "03_scan", "k%d" % args.k, "scan.evidence.bin"), "rb") as fh:
        magic, k, nmark = struct.unpack("<III", fh.read(12))     # file header: magic, k, markers
        if magic != 0x48534B31 or k != args.k or nmark != len(markers):
            sys.exit("evidence file does not match the marker table (magic %x, k %d, %d markers)"
                     % (magic, k, nmark))
        idx = 0
        while True:
            head = fh.read(12)
            if len(head) < 12:
                break
            _, rlen, nh = struct.unpack("<III", head)
            hits = fh.read(9 * nh)
            if len(hits) < 9 * nh:
                break
            recs = [struct.unpack_from("<IIB", hits, 9 * j) for j in range(nh)]   # marker, offset, strand
            on_target = [m for m, o, d in recs
                         if m < len(markers) and markers[m][0] == args.contig and lo <= markers[m][1] < hi]
            if on_target and args.start - args.pad <= max(markers[m][1] for m in on_target) \
                    and min(markers[m][1] for m in on_target) < args.end + args.pad:
                recs.sort(key=lambda x: (x[1], x[2]))       # by offset in the read
                hits = [(markers[m], off) for m, off, d in recs if m < len(markers)]
                if sum(1 for (c, _), _ in hits if c != args.contig) < args.min_hits:
                    idx += 1
                    continue
                name = names.get(idx, "?")
                where, _, rest = name.partition(" length=")
                if args.compact:
                    blocks = []                            # contig, first and last pos, hits, first and last offset
                    for (c, pos), off in hits:
                        if blocks and blocks[-1][0] == c:
                            b = blocks[-1]; b[2] = pos; b[3] += 1; b[5] = off
                        else:
                            blocks.append([c, pos, pos, 1, off, off])
                    parts = ["%s:%d-%d(%d)@%d-%d" % tuple(b) for b in blocks]
                else:
                    parts = ["%s%s:%d@%d%s" % ("+" if d else "-", c, pos, off, "" if c == args.contig else "*")
                             for m, off, d in recs if m < len(markers)
                             for c, pos in [markers[m]] if lo <= pos < hi]
                print("%d\tlen=%d\tnh=%d\t%s\tlength=%s\t| %s" % (idx, rlen, nh, where, rest, " ".join(parts)))
                shown += 1
            idx += 1
    print("reads shown:", shown)


if __name__ == "__main__":
    sys.exit(main())
