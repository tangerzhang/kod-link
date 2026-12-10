#!/usr/bin/env python3
"""Score ``kod link`` events against a switch-error truth table.

An event counts as recovered when a prediction lies within ``--tol`` bp of
either of its two breakpoints; predictions that fall on a recovered event's
other breakpoint are not false positives. Exits non-zero when recall or
precision drops below the expected values.
"""
import argparse
import collections
import csv
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", required=True)
    parser.add_argument("--events", required=True)
    parser.add_argument("--tol", type=int, default=1000)
    parser.add_argument("--expect-recall", type=float, default=1.0)
    parser.add_argument("--expect-precision", type=float, default=1.0)
    args = parser.parse_args()

    loci = collections.defaultdict(list)     # event_id -> [(contig, pos)]
    with open(args.truth) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            loci[row["event_id"]].append((row["target_contig"], int(row["target_pos"])))
    with open(args.events) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        predictions = [(row["contig"], int(float(row["pos"])), row)
                       for row in reader] if "contig" in (reader.fieldnames or []) else []

    recovered, matched = set(), []
    for contig, pos, _ in predictions:
        best = None
        for eid, junctions in loci.items():
            for j_contig, j_pos in junctions:
                distance = abs(pos - j_pos) if j_contig == contig else None
                if distance is not None and distance <= args.tol and (best is None or distance < best[0]):
                    best = (distance, eid)
        if best:
            recovered.add(best[1])
            matched.append(best)
    false_positives = len(predictions) - len(matched)
    recall = len(recovered) / len(loci) if loci else 1.0
    precision = (len(predictions) - false_positives) / len(predictions) if predictions else 1.0
    print("truth=%d predicted=%d TP=%d FP=%d recall=%.4f precision=%.4f" %
          (len(loci), len(predictions), len(recovered), false_positives, recall, precision))
    for eid in sorted(loci, key=lambda e: tuple(int(x) for x in e.split("_"))):
        if eid not in recovered:
            print("  MISSED event %s at %s" % (eid, loci[eid]))
    ok = recall >= args.expect_recall and precision >= args.expect_precision
    if not ok:
        print("  FAILED: expected recall >= %.2f and precision >= %.2f" %
              (args.expect_recall, args.expect_precision))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
