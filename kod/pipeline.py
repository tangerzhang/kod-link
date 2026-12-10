"""End-to-end switch-error detection built from reusable stage functions.

The Python stages are called in-process; only the native ``hsk`` commands run
as subprocesses, so the workflow can be embedded as a library or driven from
the command line.
"""
import gzip
import json
import os
import shutil
import subprocess
import time

from . import util
from .select_markers import select_markers, write_stats as write_marker_stats
from .split import split_assembly

def run_native(args, description, log):
    """Run a native ``hsk`` subcommand and check its return code."""
    cmd = [util.HSK_BINARY] + [str(a) for a in args]
    log.write("RUN " + description + ": " + " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.stdout:
        for line in result.stdout.rstrip("\n").split("\n")[-25:]:
            log.write("  out: " + line)
    if result.returncode != 0:
        for line in (result.stderr or "").rstrip("\n").split("\n")[-40:]:
            log.write("  err: " + line)
        raise RuntimeError("native command failed: " + " ".join(cmd))
    if result.stderr:
        for line in result.stderr.rstrip("\n").split("\n")[-10:]:
            log.write("  log: " + line)
    return result


def prepare(assembly, outdir, haplotypes, log):
    """Decompress the assembly and split it into per-haplotype FASTAs."""
    inputs_dir = os.path.join(outdir, "00_inputs")
    os.makedirs(inputs_dir, exist_ok=True)
    assembly_fa = os.path.join(inputs_dir, "assembly.fa")
    util.decompress(assembly, assembly_fa, log)
    contigs_tsv = split_assembly(assembly_fa, inputs_dir, haplotypes)
    contigs = []
    with open(contigs_tsv) as fh:
        fh.readline()
        for line in fh:
            contigs.append(line.rstrip("\n").split("\t"))
    asm_bp = sum(int(c[3]) for c in contigs)
    k = len(haplotypes)
    return {
        "contigs_tsv": contigs_tsv, "asm_bp": asm_bp, "contigs": contigs,
        "hap_fa": [os.path.join(inputs_dir, "hap%d.fa" % i) for i in range(k)],
        "n_haplotypes": k, "assembly_fa": assembly_fa}

def discover(hap_fa, contigs_tsv, k, marker_dir, spacing,
             min_spacing, margin, max_mem_gb, hap_jobs, log):
    """Discover haplotype-specific candidates and thin them to a marker panel."""
    os.makedirs(marker_dir, exist_ok=True)
    markers = os.path.join(marker_dir, "markers.k%d.tsv.gz" % k)

    cand = os.path.join(marker_dir, "cand.k%d.tsv.gz" % k)
    n_hap = len(hap_fa)
    fa_list = os.path.join(marker_dir, "haps.list")
    with open(fa_list, "w") as fh:
        for path in hap_fa:
            fh.write(path + "\n")
    jobs = max(1, min(hap_jobs if hap_jobs > 0 else n_hap, n_hap))
    if jobs == 1:
        run_native(["hapkmers", "--fa-list", fa_list, "--k", k,
                    "--out", cand,
                    "--stats", os.path.join(marker_dir, "cand.stats.txt"),
                    "--max-mem-gb", max_mem_gb],
                   "exhaustive haplotype-specific k-mers", log)
    else:
        parts, procs = [], []
        for i in range(n_hap):
            part = os.path.join(marker_dir, "cand.hap%d.tsv.gz" % i)
            parts.append(part)
            cmd = [util.HSK_BINARY, "hapkmers", "--fa-list", fa_list,
                   "--k", str(k), "--out", part,
                   "--stats", os.path.join(marker_dir,
                                           "cand.stats.hap%d.txt" % i),
                   "--max-mem-gb", str(max_mem_gb),
                   "--only-hap", str(i)]
            log.write("RUN hapkmers haplotype %d: %s" % (i, " ".join(cmd)))
            procs.append(subprocess.Popen(
                cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE))
        for i, proc in enumerate(procs):
            err = proc.communicate()[1].decode("utf-8", "replace")
            if proc.returncode != 0:
                raise RuntimeError(
                    "hapkmers haplotype %d failed: %s" % (i, err[-1500:]))
        with gzip.open(cand, "wt") as out:
            out.write("canon\tcountA\tcountB\tside\tcontig_id\tpos\tasm_fwd\n")
            for part in parts:
                with gzip.open(part, "rt") as fh:
                    fh.readline()
                    for line in fh:
                        out.write(line)
        for part in parts:
            try:
                os.remove(part)
            except OSError:
                pass

    stats = select_markers(cand, contigs_tsv, k, markers, spacing,
                           min_spacing, margin)
    write_marker_stats(stats, os.path.join(marker_dir, "markers.stats.txt"))
    return markers


def scan_reads(reads, markers, k, prefix, threads, log):
    """Stream the reads once and return the scan statistics."""
    util.stream_scan(reads, markers, k, prefix, threads, log)
    return util.read_scan_stats(prefix + ".scan_stats.tsv")

LINK_COLUMNS = [
    "platform", "k", "window", "window_span", "lambda_hap", "mean_read_len",
    "markers_kept", "p_site", "q_model", "q_observed", "alpha", "t_min",
    "splits_testable", "splits_callable", "callable", "candidates", "events",
    "runs", "events_with_partner", "events_anchored", "events_one_sided",
    "bp_per_event"]


def run_link(assembly, reads, outdir, haplotypes, ks=(21,), platform="ont",
             spacing=300, min_spacing=150, margin=200,
             max_mem_gb=40, hap_jobs=1, cn_max=3.0, window="auto",
             window_span="auto", alpha=1e-6,
             cand_p=1e-2, lo_min=2, ro_min=2, ratio_min=0.0, max_gap=0,
             partner_min=2, one_side_min=3, one_side_frac=0.5, partner_any_hit=False,
             merge_bounds=True, alphas="1e-3,1e-4,1e-5,1e-6,1e-7,1e-8", tol_abs=20.0,
             tol_frac=0.075, cap_abs=0.0, cap_frac=0.0, iso_dist=5000,
             threads=8, force=False, keep=False):
    """Detect switch errors by k-mer linkage for every k in ``ks``.

    ``reads`` is one file or a list of files scanned as one library. Unless
    ``keep`` is set, the decompressed assembly, the marker tables and the scan
    evidence are deleted once the linkage tables are written.
    """
    from . import link

    if os.path.exists(outdir) and os.listdir(outdir):
        if not force:
            raise RuntimeError("outdir not empty (use force=True): " + outdir)
        shutil.rmtree(outdir)
    os.makedirs(outdir, exist_ok=True)
    config = dict(locals())
    read_files = [reads] if isinstance(reads, str) else list(reads)
    with util.Log(os.path.join(outdir, "run.log")) as log:
        util.ensure_binary()
        info = prepare(assembly, outdir, haplotypes, log)
        all_rows = []
        for k in ks:
            marker_dir = os.path.join(outdir, "01_markers", "k%d" % k)
            markers = discover(
                info["hap_fa"], info["contigs_tsv"], k, marker_dir,
                spacing, min_spacing, margin, max_mem_gb, hap_jobs, log)
            scan_prefix = os.path.join(outdir, "03_scan", "k%d" % k, "scan")
            os.makedirs(os.path.dirname(scan_prefix), exist_ok=True)
            stats = scan_reads(read_files, markers, k, scan_prefix, threads, log)
            n_reads = stats.get("reads", 0)
            bases = stats.get("bases", 1)
            if n_reads == 0:
                raise RuntimeError("no reads were scanned for k=%d" % k)
            mean_read_len = bases / n_reads
            lambda_hap = bases / info["asm_bp"]

            link_dir = os.path.join(outdir, "05_link", "k%d" % k)
            os.makedirs(link_dir, exist_ok=True)
            prefix = os.path.join(link_dir, "kod.link")
            cand = os.path.join(link_dir, "candidates.tsv.gz")
            kept = os.path.join(link_dir, "markers.kept.tsv.gz")
            mixed = os.path.join(link_dir, "candidates.mix.tsv")
            stats_path = os.path.join(link_dir, "link.stats.txt")
            tolerances = ["--tol-abs", tol_abs, "--tol-frac", tol_frac,
                          "--cap-abs", cap_abs, "--cap-frac", cap_frac,
                          "--iso-dist", iso_dist]
            run_native(["link", "--markers", markers,
                        "--evidence", scan_prefix + ".evidence.bin", "--k", k,
                        "--window", window, "--window-span", window_span,
                        "--cn-max", cn_max,
                        "--cand-p", cand_p, "--alpha", alpha] + tolerances +
                       ["--out-cand", cand, "--out-kept", kept,
                        "--out-uncallable", prefix + ".uncallable.tsv.gz",
                        "--out-unsupported", prefix + ".unsupported.tsv.gz",
                        "--out-calib", prefix + ".calibration.tsv",
                        "--stats", stats_path, "--threads", threads],
                       "k-mer linkage (k=%d)" % k, log)
            link_stats = link.read_stats(stats_path)
            run_native(["linkmix", "--kept", kept, "--cand", cand,
                        "--evidence", scan_prefix + ".evidence.bin", "--k", k,
                        "--window", link_stats["window"],
                        "--window-span", link_stats["window_span"]] + tolerances +
                       ["--out", mixed, "--threads", threads],
                       "partner evidence (k=%d)" % k, log)
            link.main([str(a) for a in [
                "--candidates", mixed, "--stats", stats_path, "--k", k,
                "--platform", platform, "--alpha", alpha, "--alphas", alphas,
                "--lo-min", lo_min, "--ro-min", ro_min, "--ratio-min", ratio_min,
                "--max-gap", max_gap, "--partner-min", partner_min,
                "--one-side-min", one_side_min, "--one-side-frac", one_side_frac,
                "--out-prefix", prefix] + (["--partner-any-hit"] if partner_any_hit else [])
                + ([] if merge_bounds else ["--no-merge-bounds"])])
            summary = util.load_json(prefix + ".summary.json")
            callable_bp = float(summary.get("bp_callable", 0))
            row = {c: "" for c in LINK_COLUMNS}
            row.update({
                "platform": platform, "k": k, "window": summary["window"],
                "window_span": summary["window_span"],
                "lambda_hap": round(lambda_hap, 3),
                "mean_read_len": round(mean_read_len, 1),
                "markers_kept": summary["markers_kept"],
                "p_site": round(summary["p_site"], 5),
                "q_model": round(summary["q_model"], 5),
                "q_observed": round(summary["q_observed"], 5),
                "alpha": alpha, "t_min": summary["t_min_full_window"],
                "splits_testable": summary["splits_testable"],
                "splits_callable": summary["splits_callable"],
                "callable": round(summary["callable"], 5),
                "candidates": summary["candidates"],
                "events": summary["events"], "runs": summary["runs"],
                "events_with_partner": summary["events_with_partner"],
                "events_anchored": summary["events_anchored"],
                "events_one_sided": summary.get("events_one_sided", ""),
                "bp_per_event": (int(round(callable_bp / summary["events"]))
                                 if summary["events"] else "")})
            all_rows.append(row)
            log.write("k=%d done: window=%s span=%s q_model=%.4f q_observed=%.4f callable=%.4f events=%d" % (
                k, summary["window"], summary["window_span"], summary["q_model"],
                summary["q_observed"], summary["callable"], summary["events"]))
            if not keep:
                shutil.rmtree(marker_dir)
                shutil.rmtree(os.path.dirname(scan_prefix))

        with open(os.path.join(outdir, "RESULTS_LINK.tsv"), "w") as fh:
            fh.write("\t".join(LINK_COLUMNS) + "\n")
            for row in all_rows:
                fh.write("\t".join(str(row.get(c, "")) for c in LINK_COLUMNS) + "\n")
        with open(os.path.join(outdir, "config.json"), "w") as fh:
            json.dump(config, fh, indent=2, default=str)
        if not keep:
            shutil.rmtree(os.path.join(outdir, "00_inputs"))
        with open(os.path.join(outdir, "COMPLETE"), "w") as fh:
            fh.write("done %s\n" % time.strftime("%Y-%m-%dT%H:%M:%S"))
    return outdir
