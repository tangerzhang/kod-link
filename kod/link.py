"""Switch-error calling from k-mer linkage statistics.

The native ``hsk link`` command counts, for every split between consecutive
markers, the reads that bridge the split and the reads that support only one
side; ``hsk linkmix`` adds the contigs those one-sided reads also carry and
bounds the junction from their hits. This module turns candidate splits into
events: consecutive significant splits form a fragment, judged at the split
with the fewest bridges; fragments whose anchored reads place the junction
in overlapping ranges form a run, which is an event when one of its
fragments passes the filters. A fragment passes when both sides are
supported by enough reads and the one-sided reads continue on another
contig, the signature of a switch. A junction next to a stretch without
markers is kept when its marked side is supported and its one-sided reads
continue on the partner contig.
"""
import argparse
import collections
import gzip
import json
import math

_INT_COLUMNS = ("split", "marker_left", "marker_right", "pos_left", "pos_right",
                "nL", "nR", "T", "B", "LO", "RO")
_OPTIONAL_COLUMNS = ("lo_total", "ro_total", "lo_mix", "ro_mix", "lo_mix2",
                     "ro_mix2", "n_partners", "anchor_lo", "anchor_hi", "anchor_n",
                     "lo_anchor", "ro_anchor", "own_lo", "own_hi", "own_n",
                     "par_lo", "par_hi", "par_n")
_FLOAT_COLUMNS = ("frac", "q", "pval")


def _open(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def binom_lower_tail(n, b, q):
    """P(X <= b) for X ~ Binomial(n, q)."""
    if n <= 0:
        return 1.0
    if b < 0:
        return 0.0
    if b >= n:
        return 1.0
    if q <= 0.0:
        return 1.0
    if q >= 1.0:
        return 0.0
    ratio = q / (1.0 - q)
    term = math.exp(n * math.log1p(-q))
    total = 0.0
    for i in range(b + 1):
        total += term
        term = term * (n - i) / (i + 1) * ratio
    return min(1.0, total)


def read_candidates(path):
    """Read a candidate table written by ``hsk link`` / ``hsk linkmix``.

    Tables of an earlier ``hsk linkmix`` have no anchored counts; there every
    one-sided read that hit another contig counted as partner evidence, and
    the generic counts are used in place of the anchored ones.
    """
    rows = []
    with _open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            for key in _INT_COLUMNS + _FLOAT_COLUMNS:
                if key in row:
                    row[key] = float(row[key]) if key in _FLOAT_COLUMNS else int(row[key])
            for key in _OPTIONAL_COLUMNS:
                row[key] = int(row[key]) if row.get(key, "-") not in ("", "-") else 0
            if "lo_anchor" not in header:
                row["lo_anchor"], row["ro_anchor"] = row.get("lo_mix", 0), row.get("ro_mix", 0)
            rows.append(row)
    return rows


def _pvalue(row, q):
    """Bridge P-value: with the rate ``q`` of the run, else the one ``hsk link`` wrote
    for the split (the Poisson binomial of its test reads), else with its mean rate."""
    if q > 0:
        return binom_lower_tail(row["T"], row["B"], q)
    if "pval" in row:
        return row["pval"]
    return binom_lower_tail(row["T"], row["B"], row["q"])


def judge_run(best, lo_min, ro_min, ratio_min, partner_min, one_min, one_frac,
              partner_any_hit=False):
    """Reason a significant run is rejected, ``"-"`` when it is an event.

    A switch joins two haplotypes, so a junction is supported from both sides
    (reads ending at it and reads starting at it) and its one-sided reads
    continue on the partner contig. Sequence without read support on one side
    of a split (an assembly gap, a collapsed repeat) gives one-sided reads
    too, but they do not continue on any other contig; a stray hit on another
    contig does not count, the own and the partner hits of the read must lie
    in the order of a read that crosses a junction (anchored reads).
    ``partner_any_hit`` drops that requirement. Where the markers of one
    side of a true junction are too far away for the window, the junction is
    supported from one side only and the partner reads are the remaining
    evidence; they must then make up ``one_frac`` of that side.
    """
    lo, ro = best["LO"], best["RO"]
    if partner_any_hit:
        lmix, rmix = best.get("lo_mix", 0), best.get("ro_mix", 0)
    else:
        lmix, rmix = best.get("lo_anchor", 0), best.get("ro_anchor", 0)
    has_partner = best.get("partner", "-") != "-"
    if lo >= lo_min and ro >= ro_min:
        if ratio_min > 0 and min(lo, ro) < ratio_min * max(lo, ro):
            return "one_sided", ""
        if partner_min > 0 and (not has_partner or max(lmix, rmix) < partner_min):
            return "no_partner", ""
        return "-", "two_sided"
    if partner_min > 0 and max(lo, ro) >= one_min and has_partner:
        n, mix = (lo, lmix) if lo >= ro else (ro, rmix)
        if mix >= max(partner_min, math.ceil(one_frac * n)):
            return "-", "one_sided"
    if lo < lo_min and ro < ro_min:
        return "low_support", ""
    return "one_sided", ""


def junction_bounds(row, k):
    """Where the anchored reads place the junction on their contig: ``(lo, hi, pos)``, or None.

    A read that leaves this contig (own hits, then partner hits) follows the
    contig up to the junction and the partner contig from there on, so the
    junction lies between the end of its last own k-mer and the place its
    first partner k-mer takes on this contig. A read that enters the contig
    brackets the junction the same way from the other side. An end of a
    bracket is narrow only where the markers are dense next to the junction
    on the contig it comes from: the end at the last own k-mer needs them on
    this contig, the end at the first partner k-mer on the partner. With both
    directions the junction lies between the larger lower end and the smaller
    upper end, which stays narrow as long as one of the two contigs has
    markers there. With one direction only its bracket is all there is and
    the junction is taken in its middle: next to a stretch without markers
    the partner contig usually lacks them too, so neither end is the narrow
    one. A direction counts from two reads on; the bracket of a lone read is
    weak evidence and is used only when there is nothing else. ``pos`` is the
    middle of the bracket.
    """
    own, par = row.get("own_n", 0), row.get("par_n", 0)
    if not (own or par):
        return None
    if own < 2 and par < 2:                      # lone reads only: the direction that has one
        own, par = (1, 0) if own >= par else (0, 1)
    elif own < 2:
        own = 0
    elif par < 2:
        par = 0
    if own and par:
        lo, hi = max(row["own_lo"], row["par_lo"]), min(row["own_hi"], row["par_hi"])
        if lo > hi:                      # the two brackets do not meet (few reads): the direction with more of them
            if own >= par:
                lo, hi = row["own_lo"], row["own_hi"]
            else:
                lo, hi = row["par_lo"], row["par_hi"]
    elif own:
        lo, hi = row["own_lo"], row["own_hi"]
    else:
        lo, hi = row["par_lo"], row["par_hi"]
    return lo, hi, (lo + hi) // 2


def _bounds(row, k):
    """``(lo, hi)`` between which the anchored reads of a split place the junction, or None"""
    bounds = junction_bounds(row, k)
    if bounds is None and row.get("anchor_n", 0) > 0:      # candidate table of an earlier linkmix
        bounds = (row["anchor_lo"], row["anchor_hi"])
    return None if bounds is None else bounds[:2]


def _best_split(fragment):
    """The split of a fragment that stands for it: the fewest bridging reads, then the most one-sided"""
    return min(fragment, key=lambda r: (r["frac"], -(r["LO"] + r["RO"]), -r["T"]))


def _placement(record):
    """Sort key of the accepted fragments of a run: the one whose anchored reads place
    the junction most reliably comes first. Reads leaving and reads entering the contig
    together confine it from both sides; one direction alone gives a bracket that is wide
    next to a stretch without markers, however many reads there are."""
    both = record.get("own_n", 0) >= 2 and record.get("par_n", 0) >= 2
    return (not both, -(record.get("lo_anchor", 0) + record.get("ro_anchor", 0)),
            record["frac"], -(record["LO"] + record["RO"]), -record["T"])


def call_events(rows, alpha, k, lo_min=2, ro_min=2, ratio_min=0.0, max_gap=0,
                q=0.0, partner_min=2, one_min=3, one_frac=0.5, partner_any_hit=False,
                merge_bounds=True):
    """Merge significant candidate splits into events.

    ``q`` > 0 re-evaluates the bridge P-values with that rate instead of the
    P-values written by ``hsk link``. Consecutive significant splits form a
    fragment, judged by the split with the lowest bridge fraction. Up to
    ``max_gap`` non-significant splits may lie between the fragments of one
    run: next to a stretch without markers a junction loses its bridges over
    two fragments, the one at the edge of the stretch and the one next to it.
    Fragments are also joined when the ranges their anchored reads place the
    junction in overlap (``merge_bounds``): a read that crosses a junction
    is one-sided at its split and again at a split further on where it ends
    inside a stretch without markers, and the same reads would report the
    junction twice. A run is an event when one of its fragments passes the
    filters, and the event is the accepted fragment whose anchored reads
    place the junction most reliably (``_placement``); the position is where
    they place it (``junction_bounds``), inside the marker gap when reads
    support markers on both sides of it, else the middle of the marker gap.
    ``partner_min`` is the number of one-sided reads that must continue on
    the partner contig (0: no partner evidence required, and only two-sided
    runs are events); ``partner_any_hit`` accepts any hit on another contig
    as continuing. Returns ``(events, runs)``: ``events`` pass the support
    filters, ``runs`` lists every significant run including the rejected
    ones.
    """
    by_contig = collections.defaultdict(list)
    for row in rows:
        if row["T"] > 0 and _pvalue(row, q) <= alpha:
            by_contig[row["contig"]].append(row)

    def judge(fragment):
        best = _best_split(fragment)
        reason, evidence = judge_run(best, lo_min, ro_min, ratio_min,
                                     partner_min, one_min, one_frac, partner_any_hit)
        start, end = best["pos_left"] + k, best["pos_right"]
        pos = (start + end) // 2                    # the middle of the marker gap
        anchored = junction_bounds(best, k)
        if anchored is not None:                   # the event spans the gap and the bounds
            lo, hi = anchored[0], anchored[1]
            if evidence == "two_sided" and lo <= end and start <= hi:
                # reads support the markers left of this gap and others those right of it, none both:
                # the junction lies in the gap, which bounds the wide brackets of long reads
                lo, hi = max(lo, start), min(hi, end)
            start, end, pos = min(start, lo), max(end, hi), (lo + hi) // 2
        elif best.get("anchor_n", 0) > 0:          # candidate table of an earlier linkmix
            pos = min(end, max(start, (best["anchor_lo"] + best["anchor_hi"]) // 2))
        record = dict(best)
        record.update({
            "pval": _pvalue(best, q), "reason": reason, "evidence": evidence,
            "pos_split": best["split"], "start": start, "end": end, "pos": pos,
            "run_splits": len(fragment), "run_start": fragment[0]["pos_left"],
            "run_end": fragment[-1]["pos_right"]})
        return record

    events, runs = [], []
    for contig in sorted(by_contig):
        contig_rows = sorted(by_contig[contig], key=lambda r: r["split"])
        fragments = []
        for row in contig_rows:
            if not fragments or row["split"] != fragments[-1][-1]["split"] + 1:
                fragments.append([])              # a new fragment: a split is missing in between
            fragments[-1].append(row)
        judged = [judge(f) for f in fragments]
        ranges = []                                  # where the anchored reads of a fragment place the junction
        for f in fragments:
            lo = hi = None
            for row in f:
                b = _bounds(row, k)
                if b is not None:
                    lo, hi = b[0] if lo is None else min(lo, b[0]), b[1] if hi is None else max(hi, b[1])
            ranges.append(None if lo is None else (lo, hi))
        begins, run = [], None                      # run: the range of the fragments joined so far
        for i, f in enumerate(fragments):
            near = i > 0 and f[0]["split"] - fragments[i - 1][-1]["split"] <= 1 + max_gap
            same = (merge_bounds and run is not None and ranges[i] is not None
                    and ranges[i][0] <= run[1] and run[0] <= ranges[i][1])
            if not (near or same):
                begins.append(i)
                run = ranges[i]
            elif ranges[i] is not None:
                run = (ranges[i][0] if run is None else min(run[0], ranges[i][0]),
                       ranges[i][1] if run is None else max(run[1], ranges[i][1]))
        for a, b in zip(begins, begins[1:] + [len(fragments)]):
            group = judged[a:b]
            accepted = [r for r in group if r["reason"] == "-"]
            record = min(accepted, key=_placement) if accepted else _best_split(group)
            if b - a > 1:                          # the run is more than its representing fragment
                record.update({"run_splits": sum(r["run_splits"] for r in group),
                               "run_start": group[0]["run_start"], "run_end": group[-1]["run_end"]})
            runs.append(record)
            if accepted:
                events.append(record)
    key = lambda r: (r["contig"], r["pos"])
    events.sort(key=key)
    runs.sort(key=key)
    return events, runs


EVENT_COLUMNS = [
    "event_id", "platform", "contig", "start", "end", "pos", "split", "pos_split",
    "marker_left", "marker_right", "T", "B", "LO", "RO", "frac", "pval",
    "run_splits", "run_start", "run_end", "lo_total", "ro_total", "partner",
    "lo_mix", "ro_mix", "lo_anchor", "ro_anchor", "partner_frac", "anchor_lo",
    "anchor_hi", "anchor_n", "own_lo", "own_hi", "own_n", "par_lo", "par_hi",
    "par_n", "evidence"]
RUN_COLUMNS = EVENT_COLUMNS + ["reason"]


def _fmt(value):
    if isinstance(value, float):
        return "%.6g" % value
    return str(value)


def _write_table(path, columns, records, platform, with_id):
    with open(path, "w") as fh:
        fh.write("\t".join(columns) + "\n")
        for i, record in enumerate(records):
            row = dict(record)
            row["platform"] = platform
            if with_id:
                row["event_id"] = "%s_%d" % (platform, i)
            fh.write("\t".join(_fmt(row.get(c, "-")) for c in columns) + "\n")


def _partner(record):
    """Fraction of the one-sided reads of the run that continue on the partner contig"""
    lo, ro = record.get("lo_total", 0), record.get("ro_total", 0)
    mixed = record.get("lo_anchor", 0) + record.get("ro_anchor", 0)
    return mixed / (lo + ro) if lo + ro else 0.0


def write_outputs(out_prefix, platform, events, runs, summary):
    for record in events + runs:
        record["partner_frac"] = _partner(record)
    _write_table(out_prefix + ".events.tsv", EVENT_COLUMNS, events, platform, True)
    _write_table(out_prefix + ".runs.tsv", RUN_COLUMNS, runs, platform, False)
    with open(out_prefix + ".summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False)
    with open(out_prefix + ".summary.tsv", "w") as fh:
        fh.write("metric\tvalue\n")
        for key, value in summary.items():
            if not isinstance(value, dict):
                fh.write("%s\t%s\n" % (key, _fmt(value)))


def read_stats(path):
    stats = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            key, value = line.rstrip("\n").split("\t")
            stats[key] = value
    return stats


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--stats", required=True)
    parser.add_argument("--k", type=int, required=True)
    parser.add_argument("--platform", default="ont")
    parser.add_argument("--alpha", type=float, default=1e-6)
    parser.add_argument("--alphas", default="1e-3,1e-4,1e-5,1e-6,1e-7,1e-8",
                        help="alpha values tabulated in the sweep output")
    parser.add_argument("--q", type=float, default=0.0,
                        help="bridge rate under no switch; 0 = use the P-values of hsk link")
    parser.add_argument("--lo-min", type=int, default=2)
    parser.add_argument("--ro-min", type=int, default=2)
    parser.add_argument("--ratio-min", type=float, default=0.0,
                        help="minimum min/max of the two one-sided supports; 0 = off")
    parser.add_argument("--max-gap", type=int, default=0,
                        help="non-significant splits allowed between two fragments of one run")
    parser.add_argument("--no-merge-bounds", dest="merge_bounds", action="store_false",
                        help="do not join fragments whose anchored reads place the junction "
                             "in overlapping ranges")
    parser.add_argument("--partner-min", type=int, default=2,
                        help="one-sided reads that must continue on the partner contig; "
                             "0 = no partner evidence required")
    parser.add_argument("--one-side-min", type=int, default=3,
                        help="one-sided reads of a junction supported from one side only")
    parser.add_argument("--one-side-frac", type=float, default=0.5,
                        help="fraction of them that must continue on the partner contig")
    parser.add_argument("--partner-any-hit", action="store_true",
                        help="accept any hit of a one-sided read on another contig as partner "
                             "evidence; by default the read must cross over to the partner")
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args(argv)

    rows = read_candidates(args.candidates)
    options = {"lo_min": args.lo_min, "ro_min": args.ro_min, "ratio_min": args.ratio_min,
               "max_gap": args.max_gap, "q": args.q, "partner_min": args.partner_min,
               "one_min": args.one_side_min, "one_frac": args.one_side_frac,
               "partner_any_hit": args.partner_any_hit, "merge_bounds": args.merge_bounds}

    def call(alpha, **override):
        return call_events(rows, alpha, args.k, **dict(options, **override))

    events, runs = call(args.alpha)
    summary = read_stats(args.stats)
    summary.update({
        "platform": args.platform, "k": args.k, "alpha": args.alpha,
        "lo_min": args.lo_min, "ro_min": args.ro_min, "ratio_min": args.ratio_min,
        "max_gap": args.max_gap, "merge_bounds": args.merge_bounds,
        "events": len(events), "runs": len(runs),
        "runs_rejected": sum(1 for r in runs if r["reason"] != "-"),
        "events_with_partner": sum(1 for r in events if r["partner"] != "-"),
        "events_anchored": sum(1 for r in events if r["anchor_n"] > 0),
        "events_two_sided": sum(1 for r in events if r["evidence"] == "two_sided"),
        "events_one_sided": sum(1 for r in events if r["evidence"] == "one_sided"),
        "rejected_no_partner": sum(1 for r in runs if r["reason"] == "no_partner"),
        "rejected_one_sided": sum(1 for r in runs if r["reason"] in ("one_sided", "low_support"))})
    for key in ("window", "window_span", "markers_kept", "splits_testable",
                "splits_callable", "t_min_full_window"):
        summary[key] = int(float(summary[key]))
    for key in ("q_model", "q_observed", "p_site", "callable"):
        summary[key] = float(summary[key])
    write_outputs(args.out_prefix, args.platform, events, runs, summary)

    sweep_path = args.out_prefix + ".sweep.tsv"
    with open(sweep_path, "w") as fh:
        fh.write("alpha\tevents\ttwo_sided\tone_sided\tevents_two_sided_only\n")
        for text in [x.strip() for x in args.alphas.split(",") if x.strip()]:
            alpha = float(text)
            kept, _ = call(alpha)
            strict, _ = call(alpha, ratio_min=0.0, one_min=1 << 30, one_frac=0.0)
            fh.write("%g\t%d\t%d\t%d\t%d\n" % (
                alpha, len(kept),
                sum(1 for r in kept if r["evidence"] == "two_sided"),
                sum(1 for r in kept if r["evidence"] == "one_sided"), len(strict)))
    print(json.dumps({key: summary[key] for key in
                      ("k", "window", "q_model", "q_observed", "callable", "events", "runs")}))
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
