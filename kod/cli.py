"""Command-line interface.

Subcommands:
  link     detect switch errors from k-mer linkage
  version  print the version
"""
import argparse
import sys

from . import __version__


def _split_csv(text):
    return [item.strip() for item in text.split(",") if item.strip()]


def _build_parser():
    parser = argparse.ArgumentParser(
        prog="kod",
        description="Detect haplotype switch errors from the linkage of "
                    "haplotype-specific k-mers in long reads")
    sub = parser.add_subparsers(dest="command")

    link = sub.add_parser("link", help="switch errors from k-mer linkage")
    link.add_argument("--assembly", required=True)
    link.add_argument("--reads", required=True,
                      help="FASTA/FASTQ file, or several files separated by commas")
    link.add_argument("--outdir", required=True)
    link.add_argument("--haplotypes", default="A,B",
                      help="comma-separated contig-name suffixes, one per haplotype")
    link.add_argument("--platform", default="ont",
                      help="label for the read library (used only in output names)")
    link.add_argument("--k", default="21", help="comma-separated k values")
    link.add_argument("--marker-spacing", type=int, default=300)
    link.add_argument("--marker-min-spacing", type=int, default=150)
    link.add_argument("--marker-margin", type=int, default=200)
    link.add_argument("--max-mem-gb", type=float, default=40)
    link.add_argument("--hap-jobs", type=int, default=1)
    link.add_argument("--cn-max", type=float, default=3.0)
    link.add_argument("--window", default="auto",
                      help="markers on each side of a split, or auto")
    link.add_argument("--window-span", default="auto",
                      help="bp limit of the window on each side, or auto (a quarter of the mean read length)")
    link.add_argument("--alpha", type=float, default=1e-6,
                      help="bridge P-value threshold of a significant split")
    link.add_argument("--lo-min", type=int, default=2,
                      help="minimum reads supporting the left markers only")
    link.add_argument("--ro-min", type=int, default=2,
                      help="minimum reads supporting the right markers only")
    link.add_argument("--ratio-min", type=float, default=0.0,
                      help="minimum min/max of the two one-sided supports; 0 = off")
    link.add_argument("--max-gap", type=int, default=0,
                      help="non-significant splits allowed between two fragments of one run")
    link.add_argument("--no-merge-bounds", dest="no_merge_bounds", action="store_true",
                      help="do not join fragments whose anchored reads place the junction in "
                           "overlapping ranges")
    link.add_argument("--partner-min", type=int, default=2,
                      help="one-sided reads that must continue on the partner contig; "
                           "0 = no partner evidence required")
    link.add_argument("--one-side-min", type=int, default=3,
                      help="one-sided reads of a junction supported from one side only")
    link.add_argument("--one-side-frac", type=float, default=0.5,
                      help="fraction of them that must continue on the partner contig")
    link.add_argument("--partner-any-hit", action="store_true",
                      help="accept any hit of a one-sided read on another contig as partner "
                           "evidence; by default the read must cross over to the partner")
    link.add_argument("--tol-abs", type=float, default=20.0)
    link.add_argument("--tol-frac", type=float, default=0.075)
    link.add_argument("--iso-dist", type=int, default=5000,
                      help="a read hit with no other hit of the read within this distance on the "
                           "contig is dropped as a chance match; 0 = off")
    link.add_argument("--threads", type=int, default=8)
    link.add_argument("--force", action="store_true")
    link.add_argument("--save-intermediates", action="store_true",
                      help="keep marker tables and scan evidence")

    sub.add_parser("version", help="print the version")
    return parser


def main(argv=None):
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command == "version":
        print(__version__)
        return 0
    if args.command is None:
        parser.print_help()
        return 1

    # Imported lazily so that ``kod version`` works without a built binary.
    from .pipeline import run_link

    if args.command == "link":
        run_link(
            args.assembly, _split_csv(args.reads), args.outdir,
            _split_csv(args.haplotypes), [int(x) for x in _split_csv(args.k)],
            args.platform, args.marker_spacing,
            args.marker_min_spacing, args.marker_margin, args.max_mem_gb,
            args.hap_jobs, args.cn_max, args.window,
            window_span=args.window_span, alpha=args.alpha,
            lo_min=args.lo_min, ro_min=args.ro_min, ratio_min=args.ratio_min,
            max_gap=args.max_gap, merge_bounds=not args.no_merge_bounds,
            partner_min=args.partner_min,
            one_side_min=args.one_side_min, one_side_frac=args.one_side_frac,
            partner_any_hit=args.partner_any_hit,
            tol_abs=args.tol_abs, tol_frac=args.tol_frac,
            iso_dist=args.iso_dist, threads=args.threads, force=args.force,
            keep=args.save_intermediates)
    return 0


if __name__ == "__main__":
    sys.exit(main())
