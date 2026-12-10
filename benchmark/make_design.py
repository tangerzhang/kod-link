#!/usr/bin/env python3
"""Build the 57 ecotype combinations for ploidy 2-6 and the ONT condition table."""
import itertools
import json
import os
import random

ROOT = os.environ.get("BENCH_ROOT", os.path.abspath("benchmark_data"))
OUT = os.path.join(ROOT, "data/manifests")

ECOTYPES = ["Col-0", "C24", "Cvi-0", "Kyo", "Ler", "Sha"]
DEPTHS = [10, 20, 30]
LENGTHS = [10, 20, 50]  # kb, mean
LEN_SD = {10: 5, 20: 10, 50: 25}
DENSITIES = [0.2, 0.5, 1.0]  # events per Mb, per haplotype pair
KS = [21]


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    i = 0
    for ploidy in range(2, 7):
        for combo in itertools.combinations(ECOTYPES, ploidy):
            i += 1
            cid = "C%03d" % i
            rng = random.Random(1000 + i)
            order = list(combo)
            rng.shuffle(order)
            rows.append((cid, ploidy, ",".join(order),
                         ",".join("h%d" % (j + 1) for j in range(ploidy))))
    with open(os.path.join(OUT, "combos.tsv"), "w") as fh:
        fh.write("combo_id\tploidy\thaplotype_ecotypes\thaplotype_names\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("combos:", len(rows))

    with open(os.path.join(OUT, "haplotype_map.tsv"), "w") as fh:
        fh.write("combo_id\tploidy\thaplotype\tecotype\n")
        for cid, ploidy, ecos, haps in rows:
            for h, e in zip(haps.split(","), ecos.split(",")):
                fh.write("%s\t%d\t%s\t%s\n" % (cid, ploidy, h, e))

    conditions = []
    for d in DEPTHS:
        for L in LENGTHS:
            conditions.append(("d%dx_l%dkb" % (d, L), d, L, LEN_SD[L]))
    with open(os.path.join(OUT, "ont_conditions.tsv"), "w") as fh:
        fh.write("condition\tdepth\tmean_len_kb\tlen_sd_kb\n")
        for c in conditions:
            fh.write("%s\t%d\t%d\t%d\n" % c)

    # read simulation jobs, one per (ecotype, condition), for the two read sets:
    # 99% identity at all nine conditions, and the 95% stress set at 10x only
    with open(os.path.join(OUT, "sim_jobs_99.txt"), "w") as fh:
        for e in ECOTYPES:
            for cond, dep, L, sd in conditions:
                fh.write("%s\t%s\t%d\t%d\t%d\n" % (e, cond + "_99", dep, L, sd))
    with open(os.path.join(OUT, "sim_jobs_95.txt"), "w") as fh:
        for e in ECOTYPES:
            for cond, dep, L, sd in conditions:
                if dep == 10:
                    fh.write("%s\t%s\t%d\t%d\t%d\n" % (e, cond, dep, L, sd))

    # alignment pairs
    pairs = list(itertools.combinations(ECOTYPES, 2))
    with open(os.path.join(OUT, "ecotype_pairs.txt"), "w") as fh:
        for a, b in pairs:
            fh.write("%s %s\n" % (a, b))
    print("sim jobs:", len(ECOTYPES) * len(conditions), "pairs:", len(pairs))

    cfg = {
        "ecotypes": ECOTYPES,
        "depths": DEPTHS,
        "mean_len_kb": LENGTHS,
        "len_sd_kb": LEN_SD,
        "densities_events_per_Mb": DENSITIES,
        "k_values": KS,
        "n_combos": len(rows),
        "n_conditions": len(conditions),
    }
    with open(os.path.join(OUT, "design.json"), "w") as fh:
        json.dump(cfg, fh, indent=2)

    # run manifest: one row per (combo, density, condition)
    with open(os.path.join(OUT, "runs.tsv"), "w") as fh:
        fh.write("run_id\tcombo_id\tploidy\tdensity\tcondition\tdepth\tmean_len_kb\n")
        n = 0
        for cid, ploidy, ecos, haps in rows:
            for dens in DENSITIES:
                dtag = ("%.1f" % dens).replace(".", "p")
                for cond, dep, L, sd in conditions:
                    n += 1
                    rid = "%s_%s_%s" % (cid, dtag, cond)
                    fh.write("%s\t%s\t%d\t%s\t%s\t%d\t%d\n" %
                             (rid, cid, ploidy, dens, cond, dep, L))
    print("runs:", n)


if __name__ == "__main__":
    main()
