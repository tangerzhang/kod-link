#!/usr/bin/env python3
"""Inject known switch errors into artificial 2-6 ploid assemblies.

Within each chromosome, haplotypes are randomly paired. Each pair exchanges
segments alternately at homologous breakpoints, producing a chain of switch
breakpoints. Breakpoints are placed at boundaries of the collinear chain, so the
partner coordinate is an exact alignment endpoint rather than an interpolated
one; this keeps junctions clean and prevents length artefacts.

One event_id is shared by the two junctions it creates, so every truth row is a
haplotype-specific breakpoint that can be matched independently.
"""
import argparse
import gzip
import hashlib
import os
import random
import sys

ROOT = os.environ.get("BENCH_ROOT", os.path.abspath("benchmark_data"))
MANI = os.path.join(ROOT, "data/manifests")
GEN = os.path.join(ROOT, "data/genomes")
TGT = os.path.join(ROOT, "targets/initial")
TRUTH = os.path.join(ROOT, "truth")

CHRS = ["Chr1", "Chr2", "Chr3", "Chr4", "Chr5"]
END_MARGIN = 100_000
MIN_GAP = 100_000


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if name:
            seqs[name] = "".join(buf)
    return seqs


def load_blocks():
    """Chain blocks per (eco_a, eco_b, chr), ascending in a-coordinate."""
    path = os.path.join(MANI, "collinear_blocks.tsv")
    fwd = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            a, ca, a0, a1 = f[0], f[1], int(f[2]), int(f[3])
            b, cb, b0, b1 = f[4], f[5], int(f[6]), int(f[7])
            if ca != cb:
                continue
            fwd.setdefault((a, b, ca), []).append((a0, a1, b0, b1))
    both = {}
    for (a, b, c), lst in fwd.items():
        lst.sort(key=lambda x: x[0])
        both[(a, b, c)] = lst
        both[(b, a, c)] = sorted(((b0, b1, a0, a1) for a0, a1, b0, b1 in lst),
                                 key=lambda x: x[0])
    return both


def select_cuts(blocks, n, length, length_p):
    """Choose n block boundaries, evenly spread, at least MIN_GAP apart."""
    cands = []
    for a0, a1, b0, b1 in blocks:
        if a0 < END_MARGIN or a0 > length - END_MARGIN:
            continue
        if b0 < END_MARGIN or b0 > length_p - END_MARGIN:
            continue
        cands.append((a0, b0))
    cands = sorted(set(cands))
    if not cands:
        return []
    out = []
    for k in range(n):
        idx = min(len(cands) - 1, int((k + 0.5) * len(cands) / n))
        for step in range(0, 60):
            hit = None
            for j in (idx - step, idx + step):
                if 0 <= j < len(cands):
                    p, q = cands[j]
                    if all(abs(p - x) >= MIN_GAP for x, _ in out) and \
                       all(abs(q - y) >= MIN_GAP for _, y in out):
                        hit = (p, q)
                        break
            if hit:
                out.append(hit)
                break
    return sorted(out)


def build_contig(genome, chr_name, h, cuts, eco):
    """Return chimeric sequence, junction offsets, event ids and source labels.

    cuts: sorted (pos_in_h, partner_haplotype, pos_in_partner, event_id).
    """
    pieces, junctions, events, labels = [], [], [], []
    cur, src, off = 0, h, 0
    for p, partner_h, partner_p, eid in cuts:
        if src == h:
            pieces.append(genome[h][chr_name][cur:p])
            off += p - cur
            cur = partner_p
            left, right = eco[h], eco[partner_h]
            src = partner_h
        else:
            pieces.append(genome[src][chr_name][cur:partner_p])
            off += partner_p - cur
            cur = p
            left, right = eco[src], eco[h]
            src = h
        junctions.append(off)
        events.append(eid)
        labels.append((left, right))
    pieces.append(genome[src][chr_name][cur:])
    return "".join(pieces), junctions, events, labels


def seed_of(*parts):
    s = "|".join(str(p) for p in parts)
    return int(hashlib.md5(s.encode()).hexdigest()[:8], 16)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--combo", required=True)
    ap.add_argument("--densities", default="0.2,0.5,1.0")
    args = ap.parse_args()

    ecos, ploidy = {}, None
    with open(os.path.join(MANI, "haplotype_map.tsv")) as fh:
        fh.readline()
        for line in fh:
            cid, pl, hap, eco = line.rstrip("\n").split("\t")
            if cid == args.combo:
                ploidy = int(pl)
                ecos[hap] = eco
    if not ecos:
        sys.exit("unknown combo " + args.combo)
    haps = ["h%d" % (i + 1) for i in range(ploidy)]
    genome = {h: read_fasta(os.path.join(GEN, ecos[h] + ".fa.gz")) for h in haps}
    blocks = load_blocks()
    densities = [float(x) for x in args.densities.split(",")]

    os.makedirs(TGT, exist_ok=True)
    os.makedirs(TRUTH, exist_ok=True)

    for dens in densities:
        dtag = ("%.1f" % dens).replace(".", "p")
        tpath = os.path.join(TGT, "%s_d%s.fa.gz" % (args.combo, dtag))
        truth_path = os.path.join(TRUTH, "%s_d%s.tsv" % (args.combo, dtag))
        if os.path.exists(tpath) and os.path.exists(truth_path):
            print("skip", tpath)
            continue

        new_seqs, truth_rows, juncs = {}, [], {}
        eid = 0
        for chr_name in CHRS:
            length = len(genome[haps[0]][chr_name])
            rng = random.Random(seed_of(args.combo, chr_name, dtag))
            order = haps[:]
            rng.shuffle(order)
            pairs = [(order[i], order[i + 1]) for i in range(0, ploidy - 1, 2)]
            cuts = {h: [] for h in haps}

            for hi, hj in pairs:
                blocks_ij = blocks.get((ecos[hi], ecos[hj], chr_name), [])
                if not blocks_ij:
                    continue
                length_p = len(genome[hj][chr_name])
                n = max(1, int(round(dens * length / 1e6)))
                chosen = select_cuts(blocks_ij, n, length, length_p)
                if os.environ.get("KOD_DEBUG"):
                    print("  dbg %s %s-%s want=%d got=%d cand=%d" %
                          (chr_name, hi, hj, n, len(chosen), len(blocks_ij)),
                          flush=True)
                for p, q in chosen:
                    if any(abs(p - c[0]) < MIN_GAP for c in cuts[hi]):
                        continue
                    if any(abs(q - c[0]) < MIN_GAP for c in cuts[hj]):
                        continue
                    eid += 1
                    cuts[hi].append((p, hj, q, eid))
                    cuts[hj].append((q, hi, p, eid))

            for h in haps:
                cuts[h].sort()
                seq, j, evs, labs = build_contig(genome, chr_name, h, cuts[h], ecos)
                new_seqs[(chr_name, h)] = seq
                juncs[(chr_name, h)] = dict(zip(evs, zip(j, labs)))

            for h in haps:
                for p, partner_h, partner_p, e in cuts[h]:
                    off, (sl, sr) = juncs[(chr_name, h)][e]
                    truth_rows.append((e, args.combo, ploidy, dens, chr_name,
                                       h, "%s_%s" % (chr_name, h), off,
                                       partner_h, "%s_%s" % (chr_name, partner_h),
                                       juncs[(chr_name, partner_h)][e][0],
                                       sl, sr,
                                       len(new_seqs[(chr_name, h)])))

        truth_rows.sort(key=lambda r: (r[4], r[7], r[5]))
        with gzip.open(tpath, "wt", compresslevel=6) as fh:
            for chr_name in CHRS:
                for h in haps:
                    s = new_seqs[(chr_name, h)]
                    fh.write(">%s_%s\n" % (chr_name, h))
                    for i in range(0, len(s), 80):
                        fh.write(s[i:i + 80] + "\n")
        with open(truth_path, "w") as fh:
            fh.write("event_id\tcombo_id\tploidy\tdensity\tchr\thaplotype\t"
                     "target_contig\ttarget_pos\tpartner_haplotype\tpartner_contig\t"
                     "partner_pos\tsource_left\tsource_right\ttarget_length\n")
            for r in truth_rows:
                fh.write("\t".join(str(x) for x in r) + "\n")
        print("%s d=%s events=%d rows=%d" % (args.combo, dtag, eid, len(truth_rows)),
              flush=True)


if __name__ == "__main__":
    main()
