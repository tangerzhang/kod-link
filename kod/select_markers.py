"""Select spacing-constrained markers from a candidate table.

Input candidate columns: ``canon countA countB side contig_id pos asm_fwd``
(``side`` may be a letter such as ``A``/``B`` or an integer haplotype index).

Output marker columns:
``marker_id side contig_id pos asm_fwd canon contig_name gap_prev``.
Marker identifiers are reassigned consecutively and ``side`` is normalized to
an integer haplotype index.
"""
import argparse
import collections
import gzip

from bisect import bisect_left


def _open(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def side_index(token):
    """Normalize a haplotype label to an integer index (A/B -> 0/1)."""
    text = token.strip()
    if not text:
        return -1
    if text[0].isdigit():
        return int(text)
    if text.isalpha():
        return ord(text[0].upper()) - ord("A")
    return -1


def percentile(values, q):
    if not values:
        return 0.0
    values = sorted(values)
    return values[min(len(values) - 1, max(0, int(q * len(values))))]


def select_markers(cand, contigs, k, out, spacing=500,
                   min_spacing=300, margin=200):
    """Thin the candidate table into a spaced marker panel.

    Returns a statistics dictionary.
    """
    contig_names = {}
    contig_lengths = {}
    with _open(contigs) as fh:
        fh.readline()
        for line in fh:
            hap, contig_id, name, length = line.rstrip("\n").split("\t")
            contig_names.setdefault(int(hap), {})[int(contig_id)] = name
            contig_lengths[(int(hap), int(contig_id))] = int(length)

    candidates = collections.defaultdict(list)
    with _open(cand) as fh:
        fh.readline()
        for line in fh:
            canon, count_a, count_b, side, contig_id, pos, fwd = \
                line.rstrip("\n").split("\t")[:7]
            hap = side_index(side)
            if hap < 0:
                continue
            candidates[(hap, int(contig_id))].append(
                (int(pos), int(canon), int(fwd)))

    selected_count = 0
    gaps = []
    per_hap = collections.Counter()
    with _open(out, "wt") as out_fh:
        out_fh.write("marker_id\tside\tcontig_id\tpos\tasm_fwd\tcanon\tcontig_name\tgap_prev\n")
        for (hap, contig_id) in sorted(candidates):
            name = contig_names.get(hap, {}).get(contig_id, "NA")
            length = contig_lengths.get((hap, contig_id), 0)
            positions = []
            for pos, canon, fwd in sorted(candidates[(hap, contig_id)]):
                if pos < margin:
                    continue
                if length and pos + k + margin > length:
                    continue
                positions.append((pos, canon, fwd))

            kept = []
            if positions:
                coords = [p[0] for p in positions]
                last = -10 ** 9
                while True:
                    target = last + spacing
                    lo = bisect_left(coords, max(last + min_spacing, 0))
                    if lo >= len(coords):
                        break
                    hi = bisect_left(coords, target)
                    choices = [j for j in (hi - 1, hi) if lo <= j < len(coords)]
                    if not choices:
                        chosen = lo
                    else:
                        chosen = min(choices,
                                     key=lambda x: abs(coords[x] - target))
                    kept.append(positions[chosen])
                    last = coords[chosen]

            gaps.extend(kept[i][0] - kept[i - 1][0] for i in range(1, len(kept)))
            previous = None
            for pos, canon, fwd in kept:
                gap_prev = 0 if previous is None else pos - previous
                out_fh.write("%d\t%d\t%d\t%d\t%d\t%d\t%s\t%d\n" %
                             (selected_count, hap, contig_id, pos, fwd,
                              canon, name, gap_prev))
                selected_count += 1
                previous = pos
                per_hap[hap] += 1

    stats = {
        "k": k,
        "spacing": spacing,
        "min_spacing": min_spacing,
        "margin": margin,
        "markers": selected_count,
        "n_haplotypes": len(per_hap),
        "per_haplotype": dict(per_hap),
        "gap_median": percentile(gaps, 0.5),
        "gap_p95": percentile(gaps, 0.95),
        "gap_max": max(gaps) if gaps else 0,
    }
    return stats


def write_stats(stats, path):
    with open(path, "w") as fh:
        fh.write("metric\tvalue\n")
        fh.write("k\t%d\nspacing\t%d\nmin_spacing\t%d\nmargin\t%d\n" %
                 (stats["k"], stats["spacing"], stats["min_spacing"], stats["margin"]))
        fh.write("markers\t%d\nnhaps\t%d\n" %
                 (stats["markers"], stats["n_haplotypes"]))
        for hap in sorted(stats["per_haplotype"]):
            fh.write("hap%d_markers\t%d\n" %
                     (hap, stats["per_haplotype"][hap]))
        fh.write("gap_median\t%.0f\ngap_p95\t%.0f\ngap_max\t%.0f\n" %
                 (stats["gap_median"], stats["gap_p95"], stats["gap_max"]))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cand", required=True)
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--k", type=int, required=True)
    parser.add_argument("--spacing", type=int, default=500)
    parser.add_argument("--min-spacing", type=int, default=300)
    parser.add_argument("--margin", type=int, default=200)
    parser.add_argument("--out", required=True)
    parser.add_argument("--stats", required=True)
    args = parser.parse_args(argv)
    stats = select_markers(args.cand, args.contigs, args.k, args.out,
                           args.spacing, args.min_spacing, args.margin)
    write_stats(stats, args.stats)
    print("markers:", stats["markers"],
          "per haplotype:", stats["per_haplotype"])


if __name__ == "__main__":
    main()
