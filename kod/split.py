"""Split a haplotype-resolved assembly FASTA into one FASTA per haplotype.

Contigs are assigned to a haplotype by a suffix found in their header, e.g.
``contig_001_A`` / ``contig_001_B`` for suffixes ``A,B``. Longer suffixes are
matched first so that ``h1`` is not shadowed by ``h``. Contig identifiers are
assigned per haplotype (restarting at 0), matching the identifier space used
by the native marker-discovery commands.
"""
import argparse
import gzip
import os


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def split_assembly(assembly, outdir, suffixes):
    """Split ``assembly`` into ``hap<i>.fa`` files.

    Returns the path of the ``contigs.tsv`` manifest.
    """
    suffixes = [s.strip() for s in suffixes if s.strip()]
    if len(suffixes) < 2:
        raise ValueError("at least two haplotype suffixes are required")
    ordered = sorted(suffixes, key=len, reverse=True)
    index = {s: i for i, s in enumerate(suffixes)}
    os.makedirs(outdir, exist_ok=True)

    out_paths = [os.path.join(outdir, "hap%d.fa" % i)
                 for i in range(len(suffixes))]
    handles = [open(p, "w") for p in out_paths]
    per_hap_contigs = [[] for _ in suffixes]
    current = None
    name = None
    length = 0

    def flush():
        if current is not None:
            per_hap_contigs[current].append((name, length))

    try:
        with _open(assembly) as src:
            for raw in src:
                line = raw.rstrip("\n")
                if line.startswith(">"):
                    flush()
                    header = line[1:].split()[0]
                    match = next((s for s in ordered if header.endswith(s)), None)
                    if match is None:
                        raise ValueError(
                            "no haplotype suffix matched contig header: " + header)
                    current = index[match]
                    name = header
                    length = 0
                    handles[current].write(line + "\n")
                else:
                    if current is None:
                        raise ValueError("sequence data before any header")
                    length += len(line)
                    handles[current].write(line + "\n")
            flush()
    finally:
        for fh in handles:
            fh.close()

    manifest = os.path.join(outdir, "contigs.tsv")
    with open(manifest, "w") as manifest_fh:
        manifest_fh.write("hap\tcontig_id\tname\tlength\n")
        for hap, contigs in enumerate(per_hap_contigs):
            for contig_id, (contig_name, contig_length) in enumerate(contigs):
                manifest_fh.write("%d\t%d\t%s\t%d\n" %
                                  (hap, contig_id, contig_name, contig_length))
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True,
                        help="input FASTA (optionally gzipped)")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--suffixes", required=True,
                        help="comma-separated contig-name suffixes, e.g. A,B or h1,h2,h3")
    args = parser.parse_args(argv)
    suffixes = [s.strip() for s in args.suffixes.split(",") if s.strip()]
    manifest = split_assembly(args.assembly, args.outdir, suffixes)
    print("wrote", manifest)


if __name__ == "__main__":
    main()
