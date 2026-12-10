#!/usr/bin/env python3
"""Write the job table of the full k-mer linkage benchmark.

Writes bench_jobs.txt (injected), bench_ctl_jobs.txt (zero-injection controls)
and bench_all_jobs.txt (both, for one array): one row per (combo, ONT
condition, switch density) over the 57 ecotype combinations at the 9
conditions of about 99% identity (10-30x, 10-50 kb) and at the three
low-identity conditions that exist (10x, mean identity 95%). The largest jobs
come first so that the array packs well.
"""
import os
import re

ROOT = os.environ.get("BENCH_ROOT", os.path.abspath("benchmark_data"))
OUT = os.path.join(ROOT, "jobs")
CONDITIONS = [("d%dx_l%dkb_99" % (d, l), "per_ecotype99", 99)
              for d in (10, 20, 30) for l in (10, 20, 50)]
CONDITIONS += [("d10x_l%dkb" % l, "per_ecotype", 95) for l in (10, 20, 50)]
DENSITIES = ["0.2", "0.5", "1.0"]


def main():
    os.makedirs(OUT, exist_ok=True)
    combos = []
    with open(os.path.join(ROOT, "data/manifests/combos.tsv")) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            combos.append((f[0], int(f[1])))
    rows, controls = [], []
    for combo, ploidy in combos:
        for cond, readroot, identity in CONDITIONS:
            depth, length = map(int, re.match(r"d(\d+)x_l(\d+)kb", cond).groups())
            size = ploidy * depth * length
            for dens in DENSITIES:
                rows.append((size, combo, cond, dens, readroot, identity))
            controls.append((size, combo, cond, "0.0", readroot, identity))
    rows.sort(reverse=True)
    controls.sort(reverse=True)
    with open(os.path.join(OUT, "bench_jobs.txt"), "w") as fh:
        for _, combo, cond, dens, readroot, _ in rows:
            fh.write("%s\t%s\t%s\t%s\n" % (combo, cond, dens, readroot))
    with open(os.path.join(OUT, "bench_ctl_jobs.txt"), "w") as fh:
        for _, combo, cond, dens, readroot, _ in controls:
            fh.write("%s\t%s\t%s\t%s\n" % (combo, cond, dens, readroot))
    with open(os.path.join(OUT, "bench_all_jobs.txt"), "w") as fh:
        for _, combo, cond, dens, readroot, _ in rows + controls:
            fh.write("%s\t%s\t%s\t%s\n" % (combo, cond, dens, readroot))
    print("injected runs:", len(rows), "controls:", len(controls))


if __name__ == "__main__":
    main()
