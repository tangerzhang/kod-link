#!/usr/bin/env python3
"""Pool the per-run metrics of the k-mer linkage evaluation into report tables.

A run holds few events, so its own precision and recall are noisy; TP / FP / FN
are therefore pooled (micro-averaged) inside every group before P / R / F1 are
formed. The acceptance lines of the re-evaluation are checked on the pooled
numbers: at 20x and 30x precision >= 0.9, recall >= 0.5, F1 >= 0.6, and the
recall of 10x / 20x / 30x within 30% of each other.

Outputs (in --evaluation)
  by_<group>.tsv        pooled metrics per group (default event rule)
  sweep_by_depth.tsv    pooled metrics per alpha and depth
  rules.tsv             pooled metrics per event rule and alpha
  controls.tsv          false positives of the zero-injection assemblies
  acceptance.tsv        the acceptance lines, evaluated
  calibration_by_test_reads.tsv  bridges lost against the model, pooled per run group
  summary.md            the same numbers as text
"""
import argparse
import os

import numpy as np
import pandas as pd

ROOT = os.environ.get("BENCH_ROOT", os.path.abspath("benchmark_data"))
GROUPS = ["depth", "ploidy", "mean_len_kb", "density", "k", "condition",
          "identity", "ploidy_depth"]
ACCEPT = {"precision": 0.9, "recall": 0.5, "f1": 0.6}


def pooled(df):
    tp, fp, fn = df.TP.sum(), df.FP.sum(), df.FN.sum()
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f = 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else 0.0
    return pd.Series({
        "runs": len(df), "truth": df.n_truth.sum(), "pred": df.n_pred.sum(),
        "TP": tp, "FP": fp, "FN": fn, "precision": p, "recall": r, "f1": f,
        "callable": df.callable.mean(),
        "fn_uncallable": df.fn_uncallable.sum(),
        "fn_uncallable_frac": df.fn_uncallable.sum() / fn if fn else 0.0,
        "fp_per_mb": fp / df.genome_mb.sum() if df.genome_mb.sum() else 0.0,
        "fp_duplicate": df.fp_duplicate.sum() if "fp_duplicate" in df else 0,
        "fn_rejected": df.fn_rejected.sum() if "fn_rejected" in df else 0,
        "fn_merged": df.fn_merged.sum() if "fn_merged" in df else 0,
        "fn_not_significant": df.fn_not_significant.sum() if "fn_not_significant" in df else 0,
        "median_dist": df.median_dist.median() if "median_dist" in df else np.nan})


def pooled_table(df, key):
    rows = []
    for value, part in df.groupby(key, sort=True):
        row = pooled(part).to_dict()
        row[key] = value
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--evaluation", default=os.path.join(ROOT, "evaluation"))
    args = ap.parse_args()
    ev = args.evaluation
    df = pd.read_csv(os.path.join(ev, "metrics_per_run.tsv"), sep="\t")
    num = ["TP", "FP", "FN", "n_truth", "n_junction", "n_pred", "callable", "genome_mb",
           "fn_uncallable", "ploidy", "depth", "mean_len_kb", "k"]
    for c in num + ["fp_duplicate", "fn_rejected", "fn_merged", "fn_not_significant"]:
        df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0)
    df["median_dist"] = pd.to_numeric(df.median_dist, errors="coerce")
    df["identity"] = np.where(df.condition.str.endswith("_99"), "99", "low")
    df["density"] = df.density.astype(str)
    df["ploidy_depth"] = df.ploidy.astype(int).astype(str) + "x" + df.depth.astype(int).astype(str)
    main99 = df[(df.identity == "99") & (df.density != "0.0")]
    lines = ["# k-mer linkage re-evaluation", ""]
    tables = {}
    for key in GROUPS:
        g = pooled_table(main99, key)
        tables[key] = g
        g.to_csv(os.path.join(ev, "by_%s.tsv" % key), sep="\t", index=False)
    overall = pooled(main99)
    stress = df[(df.identity != "99") & (df.density != "0.0")]
    stress_by_depth = pooled_table(stress, "depth") if len(stress) else None
    if stress_by_depth is not None:
        stress_by_depth.to_csv(os.path.join(ev, "by_depth_identity95.tsv"), sep="\t", index=False)

    # alpha sweep, pooled over the 99% identity runs
    sweep = pd.read_csv(os.path.join(ev, "sweep.tsv"), sep="\t")
    sweep = sweep[sweep.run_id.isin(main99.run_id)]
    sweep["depth"] = sweep.run_id.map(dict(zip(df.run_id, df.depth)))
    # sweep.tsv has one row per alpha per (run, k): the run alpha may repeat it
    sweep = sweep.drop_duplicates(["run_id", "k", "alpha"])
    rows = []
    for (alpha, depth), part in sweep.groupby(["alpha", "depth"]):
        tp, fp, fn = part.TP.sum(), part.FP.sum(), part.FN.sum()
        rows.append({"alpha": alpha, "depth": depth, "TP": tp, "FP": fp, "FN": fn,
                     "precision": tp / (tp + fp) if tp + fp else 0.0,
                     "recall": tp / (tp + fn) if tp + fn else 0.0,
                     "f1": 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else 0.0})
    pd.DataFrame(rows).to_csv(os.path.join(ev, "sweep_by_depth.tsv"), sep="\t", index=False)

    # event rules, pooled over the 99% identity runs
    var_path = os.path.join(ev, "variants.tsv")
    rules = None
    if os.path.exists(var_path):
        var = pd.read_csv(var_path, sep="\t")
        var = var[var.run_id.isin(main99.run_id) & (var.alpha == float(os.environ.get("KOD_ALPHA", 1e-6)))]
        rows = []
        for rule, part in var.groupby("rule"):
            tp, fp, fn = part.TP.sum(), part.FP.sum(), part.FN.sum()
            rows.append({"rule": rule, "runs": len(part), "TP": tp, "FP": fp, "FN": fn,
                         "precision": tp / (tp + fp) if tp + fp else 0.0,
                         "recall": tp / (tp + fn) if tp + fn else 0.0,
                         "f1": 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else 0.0})
        rules = pd.DataFrame(rows)
        rules.to_csv(os.path.join(ev, "rules.tsv"), sep="\t", index=False)

    # zero-injection controls
    ctl = df[df.density == "0.0"]
    rows = []
    for key in ["depth", "ploidy", "condition"]:
        for name, part in ctl.groupby(key, sort=True):
            rows.append({"group": key, "value": name, "runs": len(part), "FP": part.FP.sum(),
                         "pred": part.n_pred.sum(), "genome_mb": part.genome_mb.sum(),
                         "fp_per_mb": part.FP.sum() / part.genome_mb.sum() if part.genome_mb.sum() else 0.0,
                         "runs_with_fp": int((part.FP > 0).sum())})
    pd.DataFrame(rows).to_csv(os.path.join(ev, "controls.tsv"), sep="\t", index=False)

    # model check: bridges lost against the expectation of the model
    cal_path = os.path.join(ev, "calibration_losses.tsv")
    cal_groups = None
    if os.path.exists(cal_path):
        cal = pd.read_csv(cal_path, sep="\t")
        identity = dict(zip(df.run_id, df.identity.astype(str)))
        density = dict(zip(df.run_id, df.density.astype(str)))
        def group_of(run_id):
            if density.get(run_id) == "0.0":
                return "controls"
            return "injected" if identity.get(run_id) == "99" else "low identity"
        cal["group"] = cal.run_id.map(group_of)
        rows = []
        for (group, t), part in cal.groupby(["group", "test_reads"]):
            row = {"group": group, "test_reads": t, "n": part.n.sum()}
            for k in range(1, 9):
                o, e = part["obs_%dloss" % k].sum(), part["exp_%dloss" % k].sum()
                row["obs_%d" % k], row["exp_%d" % k] = o, e
                row["ratio_%d" % k] = o / e if e else np.nan
            rows.append(row)
        pd.DataFrame(rows).to_csv(os.path.join(ev, "calibration_by_test_reads.tsv"), sep="\t", index=False)
        cal_groups = []
        for group, part in cal.groupby("group"):
            r = {"group": group, "runs": part.run_id.nunique()}
            for k in range(1, 9):
                o, e = part["obs_%dloss" % k].sum(), part["exp_%dloss" % k].sum()
                r["obs_%d" % k], r["exp_%d" % k] = o, e
                r["ratio_%d" % k] = o / e if e else np.nan
            cal_groups.append(r)

    # acceptance lines
    by_depth = tables["depth"].set_index("depth")
    acc = []
    for depth in (20, 30):
        if depth not in by_depth.index:
            continue
        for metric, limit in ACCEPT.items():
            value = by_depth.loc[depth, metric]
            acc.append({"line": "%dx %s >= %.2f" % (depth, metric, limit), "value": value,
                        "pass": bool(value >= limit)})
    recalls = [by_depth.loc[d, "recall"] for d in (10, 20, 30) if d in by_depth.index]
    if len(recalls) == 3 and max(recalls) > 0:
        spread = (max(recalls) - min(recalls)) / max(recalls)
        acc.append({"line": "recall spread (max-min)/max over 10x/20x/30x <= 0.30",
                    "value": spread, "pass": bool(spread <= 0.30)})
    pd.DataFrame(acc).to_csv(os.path.join(ev, "acceptance.tsv"), sep="\t", index=False)

    fmt = lambda s: "P=%.3f R=%.3f F1=%.3f (TP=%d FP=%d FN=%d, callable=%.1f%%, FP/Mb=%.4f)" % (
        s.precision, s.recall, s.f1, s.TP, s.FP, s.FN, 100 * s.callable, s.fp_per_mb)
    lines.append("## Overall (99%% identity, injected): %s" % fmt(overall))
    lines.append("")
    lines.append("| depth | runs | truth | P | R | F1 | callable | FN uncallable | FP | FP repeated call | FP/Mb |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for d, r in by_depth.iterrows():
        lines.append("| %dx | %d | %d | %.3f | %.3f | %.3f | %.1f%% | %d (%.0f%%) | %d | %d | %.4f |" % (
            d, r.runs, r.truth, r.precision, r.recall, r.f1, 100 * r.callable, r.fn_uncallable,
            100 * r.fn_uncallable_frac, r.FP, r.fp_duplicate, r.fp_per_mb))
    lines.append("")
    # why events are missed (99% identity, injected, pooled over the depths)
    miss = [("all depths", main99)]
    for d in (10, 20, 30):
        if (main99.depth == d).any():
            miss.append(("%dx" % d, main99[main99.depth == d]))
    lines.append("### Missed events by reason (99% identity, injected, pooled)")
    lines.append("")
    lines.append("| group | missed | uncallable | rejected by a rule | merged with a neighbouring event | no significant split |")
    lines.append("|---|---|---|---|---|---|")
    for name, part in miss:
        fn = int(part.FN.sum())
        if not fn:
            continue
        rejected, merged, silent = (int(part.fn_rejected.sum()), int(part.fn_merged.sum()),
                                    int(part.fn_not_significant.sum()))
        counts = [fn - rejected - merged - silent, rejected, merged, silent]   # a partition of the missed
        lines.append("| %s | %d | %s |" % (name, fn, " | ".join(
            "%d (%.0f%%)" % (c, 100 * c / fn) for c in counts)))
    lines.append("")
    for key, title in (("ploidy", "by ploidy"), ("mean_len_kb", "by mean read length (kb)"),
                       ("density", "by switch density (events/Mb)"), ("k", "by k")):
        lines.append("### %s" % title)
        lines.append("")
        lines.append("| %s | truth | P | R | F1 | callable |" % key)
        lines.append("|---|---|---|---|---|---|")
        show = (lambda v: "%g" % v) if key in ("k", "mean_len_kb", "ploidy") else str
        for _, r in tables[key].iterrows():
            lines.append("| %s | %d | %.3f | %.3f | %.3f | %.1f%% |" % (
                show(r[key]), r.truth, r.precision, r.recall, r.f1, 100 * r.callable))
        lines.append("")
    if rules is not None and len(rules) > 1:
        lines.append("### Event rules (pooled, alpha = %g)" % float(os.environ.get("KOD_ALPHA", 1e-6)))
        lines.append("")
        lines.append("| rule | TP | FP | FN | P | R | F1 |")
        lines.append("|---|---|---|---|---|---|---|")
        for _, r in rules.iterrows():
            lines.append("| %s | %d | %d | %d | %.4f | %.4f | %.4f |" % (
                r.rule, r.TP, r.FP, r.FN, r.precision, r.recall, r.f1))
        lines.append("")
    if len(ctl):
        lines.append("### Zero-injection controls: %d runs, %d false positives (%.4f per Mb), %d runs with any" % (
            len(ctl), ctl.FP.sum(), ctl.FP.sum() / ctl.genome_mb.sum() if ctl.genome_mb.sum() else 0.0,
            int((ctl.FP > 0).sum())))
        lines.append("")
    if stress_by_depth is not None:
        lines.append("### Stress: the low-identity library (mean identity 95%)")
        lines.append("")
        for _, r in stress_by_depth.iterrows():
            lines.append("- %dx: %s" % (r.depth, fmt(r)))
        lines.append("")
    if cal_groups:
        lines.append("### Model check: splits losing k bridges, observed / expected (clear of features)")
        lines.append("")
        lines.append("| runs | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        for r in cal_groups:
            lines.append("| %s (%d) | %s |" % (r["group"], r["runs"], " | ".join(
                "%.2f" % r["ratio_%d" % k] if np.isfinite(r["ratio_%d" % k]) and r["exp_%d" % k] >= 20 else "-"
                for k in range(1, 9))))
        lines.append("")
    lines.append("### Acceptance")
    lines.append("")
    for a in acc:
        lines.append("- %s: %.3f %s" % (a["line"], a["value"], "PASS" if a["pass"] else "FAIL"))
    with open(os.path.join(ev, "summary.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
