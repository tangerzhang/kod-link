#!/usr/bin/env python3
"""Score ``kod link`` runs against the injected switch-error truth.

The truth lists every junction of the chimeric target assemblies; the junctions
created by one injection share an event_id. An event counts as recovered when a
prediction on one of its contigs lies within TOL bp of one of its junctions.
Predictions that fall on a junction of a recovered event are redundant evidence,
not false positives; every other prediction is a false positive (a second call
at a junction already reported on the same contig included, counted apart).

Besides the calls at the run's own alpha, the candidate table is re-called at
several alpha values and under three event rules, so that the precision /
recall trade-off can be read off without rerunning anything:
  default            two-sided runs, or one-sided runs confirmed by the partner
                     contig (the defaults of ``kod link``)
  two_sided_only     two-sided runs only
  no_partner_rule    two-sided runs without partner evidence (the earlier rule)
  any_hit_partner    as default, but any hit of a one-sided read on another contig
                     counts as partner evidence (the rule before anchored reads)
  one_side_frac30    as default, but 30% of the reads of a one-sided junction
                     must continue on the partner contig (50% by default)
  one_side_frac0     as default, with only the two partner reads required

Every event that is not recovered gets a reason:
  rejected_<rule>    a significant run lies at a junction but the event rules
                     turned it down (low_support, one_sided, no_partner)
  merged             the call at the junction was matched to another event
  uncallable         every junction lies in a region where a complete break
                     could not have been called
  not_significant    no significant split at the junction

Outputs (in --out)
  metrics_per_run.tsv     one row per (run, k) at the run alpha (or --alpha)
  sweep.tsv               one row per (run, k, alpha), default rule
  variants.tsv            one row per (run, k, alpha, rule)
  matched_events.tsv      event-level matching detail (run alpha)
  fn_events.tsv           the missed events with their reason (run alpha)
  calibration_losses.tsv  the model-check tables of the runs (22_link_report.py pools them)

Run directories are scored in parallel processes (``--threads``).
"""
import argparse
import bisect
import collections
import glob
import gzip
import json
import multiprocessing
import os
import sys

ROOT = os.environ.get("BENCH_ROOT", os.path.abspath("benchmark_data"))
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # this repository
TOL = 5000          # bp tolerance for calling a prediction a match
DEFAULT_ALPHAS = "1e-3,1e-4,1e-5,1e-6,1e-7,1e-8"
RULES = {                      # keyword arguments of kod.link.call_events
    "default": {},
    "max_gap0": {"max_gap": 0, "merge_bounds": False},   # neighbouring significant splits only (the rule before range merging)
    "max_gap1": {"max_gap": 1, "merge_bounds": False},   # non-significant splits allowed between the fragments of a run
    "max_gap2": {"max_gap": 2, "merge_bounds": False},
    "max_gap3": {"max_gap": 3, "merge_bounds": False},
    "bounds_gap0": {"max_gap": 0},                       # fragments joined when their anchored reads place the junction in overlapping ranges
    "bounds_gap1": {"max_gap": 1},
    "bounds_gap2": {"max_gap": 2},
    "bounds_gap5": {"max_gap": 5},
    "two_sided_only": {"one_min": 1 << 30},
    "no_partner_rule": {"partner_min": 0},
    "any_hit_partner": {"partner_any_hit": True},
    "one_side_frac30": {"one_frac": 0.3},
    "one_side_frac0": {"one_frac": 0.0},
}
COLS = ["run_id", "combo_id", "ploidy", "density", "condition", "depth", "mean_len_kb",
        "k", "alpha", "window", "p_site", "q_bridge", "t_min", "callable", "genome_mb",
        "n_truth", "n_junction", "n_pred", "TP", "FP", "FN", "precision", "recall", "f1",
        "junction_recall", "fn_uncallable", "fn_rejected", "fn_merged", "fn_not_significant",
        "median_dist", "max_dist", "events_with_partner", "fp_per_mb", "fp_duplicate"]
kodlink = None


def read_truth(path):
    """event_id -> [(contig, pos)]"""
    events = collections.defaultdict(list)
    if not os.path.exists(path):
        return events
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr):
                continue
            events[f[ix["event_id"]]].append(
                (f[ix["target_contig"]], int(float(f[ix["target_pos"]]))))
    return events


def index_truth(events):
    idx = collections.defaultdict(list)
    for eid, junctions in events.items():
        for contig, pos in junctions:
            idx[contig].append((pos, eid))
    for contig in idx:
        idx[contig].sort()
    return idx


def read_table(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(hdr):
                rows.append(dict(zip(hdr, f)))
    return rows


def index_runs(path):
    """contig -> (sorted positions, records) of the significant runs, the rejected ones included"""
    out = {}
    for r in read_table(path):
        out.setdefault(r["contig"], ([], []))[0].append(int(r["pos"]))
        out[r["contig"]][1].append(r)
    for contig in out:
        pos, recs = out[contig]
        order = sorted(range(len(pos)), key=lambda i: pos[i])
        out[contig] = ([pos[i] for i in order], [recs[i] for i in order])
    return out


def runs_near(runs_idx, contig, pos, tol=TOL):
    """The significant runs of a contig within tol bp of a position"""
    if contig not in runs_idx:
        return []
    starts, recs = runs_idx[contig]
    i = bisect.bisect_left(starts, pos - tol)
    j = bisect.bisect_right(starts, pos + tol)
    return recs[i:j]


def read_uncallable(path):
    """contig -> sorted [(start, end)] of regions a complete break could not be called in"""
    out = collections.defaultdict(list)
    if not os.path.exists(path):
        return out
    with gzip.open(path, "rt") as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                out[f[0]].append((int(f[1]), int(f[2])))
    for contig in out:
        out[contig].sort()
    return out


def in_intervals(intervals, pos):
    i = bisect.bisect_right(intervals, (pos, float("inf"))) - 1
    return i >= 0 and pos <= intervals[i][1]


def near_truth(pred, tidx, tol=TOL):
    """Whether a prediction lies within tol bp of any junction on its contig"""
    arr = tidx.get(pred["contig"])
    if not arr:
        return False
    i = bisect.bisect_left(arr, (pred["pos"] - tol, ""))
    return i < len(arr) and arr[i][0] <= pred["pos"] + tol


def score(predictions, tidx, events, tol=TOL):
    """Greedy event-level matching by distance. Returns (matched, unmatched)."""
    cands = []
    for j, p in enumerate(predictions):
        arr = tidx.get(p["contig"])
        if not arr:
            continue
        i = bisect.bisect_left(arr, (p["pos"] - tol, ""))
        while i < len(arr) and arr[i][0] <= p["pos"] + tol:
            cands.append((abs(arr[i][0] - p["pos"]), j, arr[i][1]))
            i += 1
    cands.sort()
    matched, unmatched = [], []
    used = set()
    for dist, j, eid in cands:
        # one prediction per event and contig: the partner junction is
        # redundant evidence, a second call on the same contig is not
        key = (eid, predictions[j]["contig"])
        if key in used:
            continue
        used.add(key)
        matched.append((j, eid, dist))
    matched_j = set(j for j, _, _ in matched)
    for j, p in enumerate(predictions):
        if j not in matched_j:
            unmatched.append(j)
    return matched, unmatched


def missed_reason(junctions, runs_idx, uncall, tol=TOL):
    """Why an event has no call of its own: (reason, the rejected run at its junction or None)"""
    called = False
    for contig, pos in junctions:
        for rec in runs_near(runs_idx, contig, pos, tol):
            if rec["reason"] != "-":
                return "rejected_" + rec["reason"], rec
            called = True
    if called:
        return "merged", None
    if all(in_intervals(uncall.get(c, []), p) for c, p in junctions):
        return "uncallable", None
    return "not_significant", None


def read_text(path):
    if not os.path.exists(path):
        return ""
    with open(path) as fh:
        return fh.read()


def num(summary, key, default=0.0):
    """Summary values are read from the stats table and come back as text."""
    try:
        return float(summary.get(key, default))
    except (TypeError, ValueError):
        return default


def prf(tp, fp, fn):
    p = tp / (tp + fp) if (tp + fp) else 0.0
    r = tp / (tp + fn) if (tp + fn) else 0.0
    f = (2 * tp / (2 * tp + fp + fn)) if (2 * tp + fp + fn) else 0.0
    return p, r, f


def parse_run(run_id):
    parts = run_id.split("_")
    combo, dtag = parts[0], parts[1]
    cond = "_".join(parts[2:])
    dep = ln = ""
    for tok in parts[2:]:
        if tok.startswith("d") and tok.endswith("x") and tok[1:-1].isdigit():
            dep = tok[1:-1]
        if tok.startswith("l") and tok.endswith("kb"):
            ln = tok[1:-2]
    return combo, dtag, cond, dep, ln


def load_ploidy():
    ploidy = {}
    with open(os.path.join(ROOT, "data/manifests/combos.tsv")) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            ploidy[f[0]] = int(f[1])
    return ploidy


def score_run(task):
    """Everything the evaluator computes for one run directory: (run_id, its (run, k) cells)"""
    global kodlink
    if kodlink is None:          # a spawned worker process starts without the import of main()
        sys.path.insert(0, os.environ.get("KOD_TOOLKIT", REPO))
        from kod import link as kodlink
    rd, alphas, tol, alpha_override = task
    run_id = os.path.basename(rd)
    combo, dtag, cond, dep, ln = parse_run(run_id)
    truth_path = os.path.join(ROOT, "truth", "%s_%s.tsv" % (combo, dtag))
    if not os.path.exists(truth_path):
        return run_id, None
    events = read_truth(truth_path)
    tidx = index_truth(events)
    cells = []
    for kdir in sorted(glob.glob(os.path.join(rd, "05_link", "k*"))):
        k = int(os.path.basename(kdir)[1:])
        summary_path = os.path.join(kdir, "kod.link.summary.json")
        cand_path = os.path.join(kdir, "candidates.mix.tsv")
        if not (os.path.exists(summary_path) and os.path.exists(cand_path)):
            continue
        with open(summary_path) as fh:
            summary = json.load(fh)
        uncall = read_uncallable(os.path.join(kdir, "kod.link.uncallable.tsv.gz"))
        runs_idx = index_runs(os.path.join(kdir, "kod.link.runs.tsv"))
        rows = kodlink.read_candidates(cand_path)
        run_alpha = alpha_override if alpha_override else num(summary, "alpha")
        calib_path = os.path.join(kdir, "kod.link.calibration.tsv")
        cell = {"run_id": run_id, "combo": combo, "dtag": dtag, "cond": cond, "depth": dep,
                "len": ln, "k": k, "summary": summary, "n_truth": len(events),
                "n_junction": sum(len(v) for v in events.values()),
                "calib": read_text(calib_path),
                "variants": [], "sweep": []}
        for alpha in alphas:
            for rule, kwargs in RULES.items():
                called, _ = kodlink.call_events(rows, alpha, k, **kwargs)
                matched, unmatched = score(called, tidx, events, tol)
                tp_events = set(eid for _, eid, _ in matched)
                fn_events = [eid for eid in events if eid not in tp_events]
                fn_uncall = sum(
                    1 for eid in fn_events
                    if all(in_intervals(uncall.get(c, []), p) for c, p in events[eid]))
                p, r, f = prf(len(tp_events), len(unmatched), len(fn_events))
                rec = {"alpha": alpha, "rule": rule, "n_pred": len(called),
                       "TP": len(tp_events), "FP": len(unmatched), "FN": len(fn_events),
                       "precision": p, "recall": r, "f1": f,
                       "junction_recall": (len(matched) / cell["n_junction"]
                                           if cell["n_junction"] else 0.0),
                       "fn_uncallable": fn_uncall}
                cell["variants"].append(rec)
                if rule != "default":
                    continue
                cell["sweep"].append(rec)
                if abs(alpha - run_alpha) > 1e-12:
                    continue
                # detail of the default rule at the scored alpha
                reasons = collections.Counter()
                missed = []
                for eid in fn_events:
                    reason, run = missed_reason(events[eid], runs_idx, uncall, tol)
                    reasons[reason] += 1
                    missed.append((eid, events[eid], reason, run))
                dists = sorted(d for _, _, d in matched)
                cell["detail"] = {
                    "rec": rec,
                    "matched": [(called[j], eid, dist) for j, eid, dist in matched],
                    "unmatched": [called[j] for j in unmatched],
                    "missed": missed, "dists": dists,
                    "fn_rejected": sum(n for r, n in reasons.items() if r.startswith("rejected_")),
                    "fn_merged": reasons.get("merged", 0),
                    "fn_not_significant": reasons.get("not_significant", 0),
                    "with_partner": sum(1 for c in called if c.get("partner", "-") != "-"),
                    "fp_duplicate": sum(1 for j in unmatched
                                        if near_truth(called[j], tidx, tol))}
        cells.append(cell)
    return run_id, cells


def main():
    global kodlink
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", default=os.path.join(ROOT, "runs"))
    ap.add_argument("--out", default=os.path.join(ROOT, "evaluation"))
    ap.add_argument("--pattern", default="*")
    ap.add_argument("--alphas", default=DEFAULT_ALPHAS)
    ap.add_argument("--tol", type=int, default=TOL)
    ap.add_argument("--alpha", type=float, default=None,
                    help="score every run at this alpha instead of the one it was run with "
                         "(the candidate tables hold every split with P <= 0.01)")
    ap.add_argument("--threads", type=int, default=min(16, os.cpu_count() or 1))
    args = ap.parse_args()
    alphas = [float(x) for x in args.alphas.split(",") if x.strip()]
    if kodlink is None:          # the matched events are written in this process
        sys.path.insert(0, os.environ.get("KOD_TOOLKIT", REPO))
        from kod import link as kodlink
    os.makedirs(args.out, exist_ok=True)
    ploidy_map = load_ploidy()
    run_dirs = sorted(d for d in glob.glob(os.path.join(args.runs, args.pattern))
                      if os.path.isdir(d))
    tasks = [(rd, alphas, args.tol, args.alpha) for rd in run_dirs]
    if args.threads > 1 and len(tasks) > 1:
        with multiprocessing.Pool(args.threads) as pool:
            results = pool.map(score_run, tasks, chunksize=4)
    else:
        results = [score_run(t) for t in tasks]

    n_cells = 0
    calib_header = False
    with open(os.path.join(args.out, "metrics_per_run.tsv"), "w") as out, \
            open(os.path.join(args.out, "sweep.tsv"), "w") as sw, \
            open(os.path.join(args.out, "variants.tsv"), "w") as vr, \
            open(os.path.join(args.out, "matched_events.tsv"), "w") as mf, \
            open(os.path.join(args.out, "fn_events.tsv"), "w") as ff, \
            open(os.path.join(args.out, "calibration_losses.tsv"), "w") as cf:
        out.write("\t".join(COLS) + "\n")
        sw.write("run_id\tk\talpha\tn_pred\tTP\tFP\tFN\tprecision\trecall\tf1\tfn_uncallable\n")
        vr.write("run_id\tk\talpha\trule\tn_pred\tTP\tFP\tFN\tprecision\trecall\tf1\t"
                 "junction_recall\tfn_uncallable\n")
        mf.write("run_id\tk\tcontig\tpred_pos\tpred_start\tpred_end\ttruth_event\tdistance\t"
                 "T\tB\tLO\tRO\tpval\tpartner\tpartner_frac\n")
        ff.write("run_id\tk\tevent_id\tjunctions\treason\trun_contig\trun_pos\tT\tB\tLO\tRO\t"
                 "pval\tpartner\tlo_mix\tro_mix\tanchor_lo\tanchor_hi\n")
        for run_id, cells in results:
            if cells is None:
                print("no truth for", run_id, file=sys.stderr)
                continue
            for cell in cells:
                n_cells += 1
                summary, d, k = cell["summary"], cell["detail"], cell["k"]
                if cell["calib"]:         # model check of the run, one row per test-read count
                    head, _, body = cell["calib"].partition("\n")
                    if not calib_header:
                        cf.write("run_id\tk\t" + head + "\n")
                        calib_header = True
                    cf.write("".join("%s\t%d\t%s\n" % (run_id, k, line)
                                     for line in body.splitlines()))
                for rec in cell["variants"]:
                    vr.write("%s\t%d\t%g\t%s\t%d\t%d\t%d\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%d\n" % (
                        run_id, k, rec["alpha"], rec["rule"], rec["n_pred"], rec["TP"],
                        rec["FP"], rec["FN"], rec["precision"], rec["recall"], rec["f1"],
                        rec["junction_recall"], rec["fn_uncallable"]))
                for rec in cell["sweep"]:
                    sw.write("%s\t%d\t%g\t%d\t%d\t%d\t%d\t%.4f\t%.4f\t%.4f\t%d\n" % (
                        run_id, k, rec["alpha"], rec["n_pred"], rec["TP"], rec["FP"],
                        rec["FN"], rec["precision"], rec["recall"], rec["f1"], rec["fn_uncallable"]))
                for c, eid, dist in d["matched"]:
                    mf.write("%s\t%d\t%s\t%d\t%d\t%d\t%s\t%d\t%d\t%d\t%d\t%d\t%g\t%s\t%.3f\n" % (
                        run_id, k, c["contig"], c["pos"], c["start"], c["end"], eid, dist,
                        c["T"], c["B"], c["LO"], c["RO"], c["pval"], c.get("partner", "-"),
                        kodlink._partner(c)))
                for eid, junctions, reason, run in d["missed"]:
                    ff.write("%s\t%d\t%s\t%s\t%s\t%s\n" % (
                        run_id, k, eid, ";".join("%s:%d" % j for j in junctions), reason,
                        "" if run is None else "\t".join(str(run[x]) for x in (
                            "contig", "pos", "T", "B", "LO", "RO", "pval", "partner", "lo_mix",
                            "ro_mix", "anchor_lo", "anchor_hi"))))
                rec = d["rec"]
                dists = d["dists"]
                row = {
                    "run_id": run_id, "combo_id": cell["combo"],
                    "ploidy": ploidy_map.get(cell["combo"], 0),
                    "density": cell["dtag"][1:].replace("p", "."), "condition": cell["cond"],
                    "depth": cell["depth"], "mean_len_kb": cell["len"], "k": k,
                    "window": summary.get("window"), "p_site": "%.5f" % num(summary, "p_site"),
                    "q_bridge": "%.5f" % num(summary, "q_model"),
                    "t_min": summary.get("t_min_full_window"),
                    "callable": "%.5f" % num(summary, "callable"),
                    "genome_mb": "%.1f" % (num(summary, "bp_testable") / 1e6),
                    "n_truth": cell["n_truth"], "n_junction": cell["n_junction"],
                    "alpha": "%g" % rec["alpha"], "n_pred": rec["n_pred"], "TP": rec["TP"],
                    "FP": rec["FP"], "FN": rec["FN"], "precision": "%.4f" % rec["precision"],
                    "recall": "%.4f" % rec["recall"], "f1": "%.4f" % rec["f1"],
                    "junction_recall": "%.4f" % rec["junction_recall"],
                    "fn_uncallable": rec["fn_uncallable"],
                    "fn_rejected": d["fn_rejected"], "fn_merged": d["fn_merged"],
                    "fn_not_significant": d["fn_not_significant"],
                    "median_dist": dists[len(dists) // 2] if dists else "",
                    "max_dist": dists[-1] if dists else "",
                    "events_with_partner": d["with_partner"],
                    "fp_per_mb": "%.4f" % (rec["FP"] / max(1.0, num(summary, "bp_testable") / 1e6)),
                    "fp_duplicate": d["fp_duplicate"]}
                out.write("\t".join(str(row.get(c, "")) for c in COLS) + "\n")
    print("scored %d (run, k) cells from %d run directories" % (n_cells, len(run_dirs)))


if __name__ == "__main__":
    main()
