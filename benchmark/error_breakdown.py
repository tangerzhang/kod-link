#!/usr/bin/env python3
"""Where the remaining errors of the k-mer linkage detector lie.

Calls the events of every finished run exactly as ``score.py`` scores
them (default rule, one alpha) and writes four tables to ``--out``:

  fp_events.tsv     every false-positive call: distance to the nearest true
                    junction of its contig, to the nearest other call of the
                    contig and to the nearest true junction of the partner contig
  fn_junctions.tsv  every junction of a missed event: distance to the nearest
                    uncallable region, marker, significant run and call
  runs.tsv          every significant run (the rejected ones included) with the
                    distance to the nearest true junction of its contig
  run_counts.tsv    calls, TP, FP and FN per run, to compare with the evaluation

  python error_breakdown.py --runs link_eval/runs_bench --out link_eval/errors_bench
"""
import argparse
import bisect
import collections
import glob
import importlib
import json
import multiprocessing
import os
import sys

import pandas as pd

ROOT = os.environ.get("BENCH_ROOT", os.path.abspath("benchmark_data"))
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # this repository
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ev = importlib.import_module("score")      # the scoring of the evaluation
kodlink = None

BASE_COLS = ["run_id", "combo", "dtag", "condition", "depth", "len"]
CALL_COLS = ["contig", "pos", "start", "end", "split", "pos_split", "T", "B", "LO", "RO", "frac", "pval",
             "run_splits", "run_start", "run_end", "partner", "lo_mix", "ro_mix", "lo_anchor",
             "ro_anchor", "lo_total", "ro_total", "anchor_lo", "anchor_hi", "anchor_n", "own_lo",
             "own_hi", "own_n", "par_lo", "par_hi", "par_n", "evidence"]
FP_COLS = BASE_COLS + CALL_COLS + ["partner_frac", "dist_truth", "near_event", "near_event_tp",
                                   "near_event_partner", "dist_truth_partner", "near_partner_event",
                                   "dist_other_call", "other_call_truth"]
RUN_VALUES = ["reason", "T", "B", "LO", "RO", "pval", "partner", "lo_mix", "ro_mix", "lo_anchor",
              "ro_anchor", "lo_total", "ro_total"]
FN_COLS = BASE_COLS + ["event_id", "contig", "pos", "reason", "dist_uncallable", "marker_left",
                       "marker_right", "window_span", "dist_run"] + \
    ["run_" + c for c in RUN_VALUES] + \
    ["dist_call", "cand_dist", "cand_pval", "cand_T", "cand_B"]
RUN_COLS = BASE_COLS + ["contig", "pos", "T", "B", "LO", "RO", "pval", "partner", "lo_mix",
                        "ro_mix", "lo_anchor", "ro_anchor", "lo_total", "ro_total", "evidence",
                        "reason", "dist_truth", "near_event", "near_event_tp"]
COUNT_COLS = BASE_COLS + ["n_truth", "n_calls", "TP", "FP", "FN", "n_runs"]


def nearest(sorted_pos, pos):
    """(distance, index) of the entry of a sorted list nearest to pos; (None, None) when empty"""
    i = bisect.bisect_left(sorted_pos, pos)
    best = (None, None)
    for j in (i - 1, i):
        if 0 <= j < len(sorted_pos):
            d = abs(sorted_pos[j] - pos)
            if best[0] is None or d < best[0]:
                best = (d, j)
    return best


def dist_to_intervals(intervals, pos):
    """0 inside one of the sorted [(start, end)], else the distance to the nearest"""
    i = bisect.bisect_right(intervals, (pos, float("inf"))) - 1
    if i >= 0 and pos <= intervals[i][1]:
        return 0
    best = None
    for j in (i, i + 1):
        if 0 <= j < len(intervals):
            d = max(intervals[j][0] - pos, pos - intervals[j][1], 0)
            if best is None or d < best:
                best = d
    return best


def read_truth_rows(path):
    """contig -> sorted [(pos, event, partner contig)] of the true junctions"""
    rows = collections.defaultdict(list)
    if os.path.exists(path):
        df = pd.read_csv(path, sep="\t")
        for c, p, eid, pc in zip(df.target_contig, df.target_pos, df.event_id, df.partner_contig):
            rows[c].append((int(p), str(eid), pc))
    for c in rows:
        rows[c].sort()
    return rows


def read_markers(path):
    """contig -> sorted positions of the markers the test used"""
    df = pd.read_csv(path, sep="\t", usecols=["contig", "pos"])
    return {c: g.pos.tolist() for c, g in df.groupby("contig", sort=False)}


def one(task):
    """The four tables of one run directory"""
    global kodlink
    if kodlink is None:
        sys.path.insert(0, os.environ.get("KOD_TOOLKIT", REPO))
        from kod import link as kodlink
    rd, alpha, tol, k = task
    run_id = os.path.basename(rd)
    combo, dtag, cond, dep, ln = ev.parse_run(run_id)
    kdir = os.path.join(rd, "05_link", "k%d" % k)
    cand = os.path.join(kdir, "candidates.mix.tsv")
    if not os.path.exists(cand):
        return run_id, None
    base = {"run_id": run_id, "combo": combo, "dtag": dtag, "condition": cond, "depth": dep, "len": ln}

    truth_path = os.path.join(ROOT, "truth", "%s_%s.tsv" % (combo, dtag))
    events = ev.read_truth(truth_path)                 # event -> [(contig, pos)], as the evaluation
    tidx = ev.index_truth(events)
    truth = read_truth_rows(truth_path)
    tpos = {c: [p for p, _, _ in v] for c, v in truth.items()}
    rows = kodlink.read_candidates(cand)
    called, runs = kodlink.call_events(rows, alpha, k)
    matched, unmatched = ev.score(called, tidx, events, tol)
    tp = set(eid for _, eid, _ in matched)

    calls_on = collections.defaultdict(list)           # contig -> [(pos, index in called)]
    for i, c in enumerate(called):
        calls_on[c["contig"]].append((c["pos"], i))
    for c in calls_on:
        calls_on[c].sort()
    cand_on = collections.defaultdict(list)            # contig -> [(middle of the split, row)]
    for r in rows:
        cand_on[r["contig"]].append(((r["pos_left"] + k + r["pos_right"]) // 2, r))
    uncall = ev.read_uncallable(os.path.join(kdir, "kod.link.uncallable.tsv.gz"))
    runs_idx = ev.index_runs(os.path.join(kdir, "kod.link.runs.tsv"))
    with open(os.path.join(kdir, "kod.link.summary.json")) as fh:
        span = ev.num(json.load(fh), "window_span")

    fp = []
    for j in unmatched:
        c = called[j]
        rec = dict(base)
        rec.update({col: c.get(col, "") for col in CALL_COLS})
        rec["partner_frac"] = "%.4f" % kodlink._partner(c)
        v = truth.get(c["contig"], [])
        d, i = nearest(tpos.get(c["contig"], []), c["pos"])
        rec["dist_truth"] = "" if d is None else d
        rec["near_event"] = "" if d is None else v[i][1]
        rec["near_event_tp"] = "" if d is None else v[i][1] in tp
        rec["near_event_partner"] = "" if d is None else v[i][2]
        rec["dist_truth_partner"] = rec["near_partner_event"] = ""
        partner = c.get("partner", "-")
        if partner != "-":
            d2, i2 = nearest(tpos.get(partner, []), c["pos"])
            if d2 is not None:
                rec["dist_truth_partner"] = d2
                rec["near_partner_event"] = truth[partner][i2][1]
        rec["dist_other_call"] = rec["other_call_truth"] = ""
        if len(calls_on[c["contig"]]) > 1:             # the nearest other call of the contig
            o = min((x for x in calls_on[c["contig"]] if x[1] != j),
                    key=lambda x: abs(x[0] - c["pos"]))
            rec["dist_other_call"] = abs(o[0] - c["pos"])
            m = next((e for jj, e, _ in matched if jj == o[1]), None)
            rec["other_call_truth"] = "" if m is None else m
        fp.append(rec)

    fn = []
    missed = [eid for eid in events if eid not in tp]
    markers = read_markers(os.path.join(kdir, "markers.kept.tsv.gz")) if missed else {}
    for eid in missed:
        reason, run = ev.missed_reason(events[eid], runs_idx, uncall, tol)
        for contig, pos in events[eid]:
            rec = dict(base)
            rec.update(event_id=eid, contig=contig, pos=pos, reason=reason,
                       dist_uncallable=dist_to_intervals(uncall.get(contig, []), pos), window_span=span)
            mp = markers.get(contig, [])
            i = bisect.bisect_right(mp, pos)
            rec["marker_left"] = pos - mp[i - 1] if i > 0 else ""
            rec["marker_right"] = mp[i] - pos if i < len(mp) else ""
            rec.update({"run_" + c: run.get(c, "") if run is not None else "" for c in RUN_VALUES})
            rec["dist_run"] = ""
            rp = runs_idx[contig][0] if contig in runs_idx else []
            d, _ = nearest(rp, pos)
            if d is not None:
                rec["dist_run"] = d
            rec["dist_call"] = ""
            d, _ = nearest([p for p, _ in calls_on.get(contig, [])], pos)
            if d is not None:
                rec["dist_call"] = d
            best = None                                  # the most significant candidate within 20 kb
            for mid, r in cand_on.get(contig, []):
                dd = abs(mid - pos)
                if dd <= 20000 and (best is None or r["pval"] < best[1]["pval"]):
                    best = (dd, r)
            rec.update(cand_dist="", cand_pval="", cand_T="", cand_B="")
            if best is not None:
                rec.update(cand_dist=best[0], cand_pval="%.3g" % best[1]["pval"],
                           cand_T=best[1]["T"], cand_B=best[1]["B"])
            fn.append(rec)

    run_rows = []
    for r in runs:
        v = truth.get(r["contig"], [])
        d, i = nearest(tpos.get(r["contig"], []), r["pos"])
        rec = dict(base)
        rec.update({col: r.get(col, "") for col in RUN_COLS[len(BASE_COLS):]})
        rec.update(dist_truth="" if d is None else d, near_event="" if d is None else v[i][1],
                   near_event_tp="" if d is None else v[i][1] in tp)
        run_rows.append(rec)

    counts = dict(base, n_truth=len(events), n_calls=len(called), TP=len(tp),
                  FP=len(unmatched), FN=len(missed), n_runs=len(runs))
    return run_id, (fp, fn, run_rows, [counts])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", default=os.path.join(ROOT, "runs"))
    ap.add_argument("--out", default=os.path.join(ROOT, "errors"))
    ap.add_argument("--pattern", default="*")
    ap.add_argument("--alpha", type=float, default=1e-6)
    ap.add_argument("--k", type=int, default=21)
    ap.add_argument("--tol", type=int, default=ev.TOL)
    ap.add_argument("--threads", type=int, default=min(6, os.cpu_count() or 1))
    args = ap.parse_args()
    run_dirs = sorted(d for d in glob.glob(os.path.join(args.runs, args.pattern)) if os.path.isdir(d))
    tasks = [(rd, args.alpha, args.tol, args.k) for rd in run_dirs]
    if args.threads > 1 and len(tasks) > 1:
        with multiprocessing.Pool(args.threads) as pool:
            results = pool.map(one, tasks, chunksize=8)
    else:
        results = [one(t) for t in tasks]

    names = (("fp_events", FP_COLS), ("fn_junctions", FN_COLS), ("runs", RUN_COLS),
             ("run_counts", COUNT_COLS))
    tables = {name: [] for name, _ in names}
    for run_id, r in results:
        if r is None:
            print("no candidates:", run_id, file=sys.stderr)
            continue
        for (name, _), rows in zip(names, r):
            tables[name].extend(rows)
    os.makedirs(args.out, exist_ok=True)
    for name, cols in names:
        pd.DataFrame(tables[name], columns=cols).to_csv(
            os.path.join(args.out, name + ".tsv"), sep="\t", index=False)
        print(name, len(tables[name]))
    counts = pd.DataFrame(tables["run_counts"])
    for label, part in (("injected", counts[counts.n_truth > 0]), ("controls", counts[counts.n_truth == 0])):
        print("%s: runs %d calls %d TP %d FP %d FN %d significant runs %d" % (
            label, len(part), part.n_calls.sum(), part.TP.sum(), part.FP.sum(), part.FN.sum(),
            part.n_runs.sum()))


if __name__ == "__main__":
    main()
