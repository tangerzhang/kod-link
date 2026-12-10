"""Shared helpers: logging, subprocess execution, binary management and I/O.

Everything in this module is independent of any particular dataset or species;
paths are resolved relative to the installed package, never hard-coded.
"""
import gzip
import json
import os
import shlex
import shutil
import subprocess
import sys
import time

PACKAGE_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIN_DIR = os.path.join(PACKAGE_ROOT, "bin")
HSK_BINARY = os.path.join(BIN_DIR, "hsk")
HSK_SOURCE = os.path.join(PACKAGE_ROOT, "src", "hsk.cpp")


def eprint(*args):
    print(*args, file=sys.stderr, flush=True)


class Log:
    """Minimal timestamped logger that mirrors messages to stderr."""

    def __init__(self, path):
        self.path = path
        self._fh = open(path, "a")

    def write(self, message):
        line = "[%s] %s" % (time.strftime("%H:%M:%S"), message)
        self._fh.write(line + "\n")
        self._fh.flush()
        eprint(line)

    def close(self):
        self._fh.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()


def ensure_binary(skip_compile=False):
    """Compile the native ``hsk`` binary if it is missing or out of date."""
    need = (not os.path.exists(HSK_BINARY)) or (
        os.path.exists(HSK_SOURCE)
        and os.path.getmtime(HSK_BINARY) < os.path.getmtime(HSK_SOURCE)
    )
    if need and not skip_compile:
        os.makedirs(BIN_DIR, exist_ok=True)
        cmd = ["g++", "-O3", "-std=c++17", "-pthread",
               "-o", HSK_BINARY, HSK_SOURCE, "-lz"]
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            raise RuntimeError("native binary build failed: "
                               + (result.stderr or result.stdout)[-2000:])
    if not os.path.exists(HSK_BINARY):
        raise RuntimeError(
            "native binary not found at %s; run 'make' first" % HSK_BINARY)
    return HSK_BINARY


def _decompress_command(reads, threads):
    """Command that writes the plain reads of one or several files to stdout."""
    files = [reads] if isinstance(reads, str) else [f for f in reads if f]
    if len(files) == 1:
        if files[0].endswith(".gz"):
            if shutil.which("pigz"):
                return ["pigz", "-dc", "-p", str(max(1, min(4, threads))), files[0]]
            return ["gzip", "-dc", files[0]]
        return ["cat", files[0]]
    parts = []
    for path in files:
        if path.endswith(".gz"):
            base = "pigz -dc %s" % shlex.quote(path) if shutil.which("pigz") else "gzip -dc %s" % shlex.quote(path)
        else:
            base = "cat %s" % shlex.quote(path)
        parts.append(base)
    return ["bash", "-c", "; ".join(parts)]


def stream_scan(reads, markers, k, out_prefix, threads, log):
    """Stream (optionally compressed) reads into ``hsk scan``.

    ``reads`` is one FASTA/FASTQ file or a list; several files are scanned as
    one library without building a concatenated copy.

    Produces ``<out_prefix>.evidence.bin``, ``.names.tsv.gz`` and
    ``.scan_stats.tsv``.
    """
    binary = ensure_binary()
    decompress_cmd = _decompress_command(reads, threads)
    scan_cmd = [binary, "scan", "--markers", markers, "--k", str(k),
                "--threads", str(threads),
                "--out", out_prefix + ".evidence.bin",
                "--names", out_prefix + ".names.tsv.gz",
                "--stats", out_prefix + ".scan_stats.tsv"]
    log.write("RUN scan: " + " ".join(decompress_cmd) + " | " + " ".join(scan_cmd))
    with open(out_prefix + ".scan.log", "w") as err_fh:
        decomp = subprocess.Popen(decompress_cmd, stdout=subprocess.PIPE, stderr=err_fh)
        scan = subprocess.Popen(scan_cmd, stdin=decomp.stdout,
                                stdout=err_fh, stderr=err_fh)
        decomp.stdout.close()
        scan_rc = scan.wait()
        decomp_rc = decomp.wait()
    if scan_rc != 0 or decomp_rc not in (0, -13):
        raise RuntimeError("read scan failed for " + str(reads))
    return out_prefix


def read_scan_stats(path):
    stats = {}
    with open(path) as fh:
        header = fh.readline()
        for line in fh:
            key, value = line.rstrip("\n").split("\t")
            stats[key] = int(value)
    return stats


def decompress(src, dst, log):
    """Decompress/copy an assembly into a plain FASTA working file."""
    if src.endswith(".gz"):
        log.write("decompressing assembly ...")
        with gzip.open(src, "rb") as src_fh, open(dst, "wb") as dst_fh:
            shutil.copyfileobj(src_fh, dst_fh, 1 << 22)
    elif os.path.abspath(src) != os.path.abspath(dst):
        shutil.copyfile(src, dst)


def load_json(path):
    with open(path) as fh:
        return json.load(fh)
