"""Command-line interface for GenoQC."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from genoqc import __version__
from genoqc.fasta import FastaParseError, iter_contigs
from genoqc.interpret import evaluate, overall_verdict
from genoqc.metrics import compute_stats
from genoqc.report import build_summary, write_html, write_summary_json, write_tables

EXIT_OK = 0
EXIT_FAIL = 1
EXIT_ERROR = 2

_COLOURS = {"ok": "\033[32m", "info": "\033[36m", "warn": "\033[33m", "fail": "\033[31m"}
_RESET = "\033[0m"

MODES = ["isolate", "mag", "metagenome", "unknown"]


def _parse_size(text: str) -> int:
    """Accept 4000000, 4Mb, 4.2M or 850kb for --expected-size."""
    cleaned = text.strip().lower().replace("b", "").replace(",", "")
    multiplier = 1
    if cleaned.endswith("k"):
        multiplier, cleaned = 1_000, cleaned[:-1]
    elif cleaned.endswith("m"):
        multiplier, cleaned = 1_000_000, cleaned[:-1]
    elif cleaned.endswith("g"):
        multiplier, cleaned = 1_000_000_000, cleaned[:-1]
    try:
        return int(float(cleaned) * multiplier)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"could not read '{text}' as a genome size; try 4000000, 4Mb or 850kb"
        ) from exc


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="genoqc",
        description=(
            "Compute assembly quality statistics and explain what they mean. "
            "Reports contiguity (N50, Nx, auN), composition (GC spread, ambiguous "
            "bases) and coverage homogeneity, then flags the patterns that indicate "
            "fragmentation or contamination."
        ),
        epilog=(
            "Examples:\n"
            "  genoqc --fasta bin.3.fa --out results/ --mode mag\n"
            "  genoqc --fasta isolate.fna --out results/ --mode isolate "
            "--expected-size 4.6Mb\n\n"
            "Outputs: summary.json, summary.tsv, contigs.tsv, figures/ and report.html"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--fasta", required=True, metavar="FILE",
                        help="Assembly FASTA, optionally gzip-compressed")
    parser.add_argument("--out", default="genoqc_results", metavar="DIR",
                        help="Output directory (default: %(default)s)")
    parser.add_argument("--mode", default="unknown", choices=MODES,
                        help="What the assembly is meant to be, which sets the "
                             "expected ranges. 'unknown' reports without judging "
                             "(default: %(default)s)")
    parser.add_argument("--expected-size", type=_parse_size, default=None, metavar="SIZE",
                        help="Expected genome size (e.g. 4.6Mb), enabling NG50")
    parser.add_argument("--min-length", type=int, default=0, metavar="BP",
                        help="Ignore contigs shorter than this. Note that filtering "
                             "raises N50 without improving the assembly.")
    parser.add_argument("--formats", default="png,pdf",
                        help="Figure formats from png, pdf, svg (default: %(default)s)")
    parser.add_argument("--no-figures", action="store_true", help="Skip figures")
    parser.add_argument("--no-html", action="store_true", help="Skip the HTML report")
    parser.add_argument("--quiet", action="store_true", help="Suppress console output")
    parser.add_argument("--version", action="version", version=f"genoqc {__version__}")
    return parser


def _print_console(stats, findings, outdir: Path, colour: bool) -> None:
    def paint(level: str, text: str) -> str:
        return f"{_COLOURS[level]}{text}{_RESET}" if colour else text

    print()
    print(f"  GenoQC {__version__}")
    print(f"  {'-' * 58}")
    print(f"  Contigs             {stats.n_contigs:>12,}")
    print(f"  Total length        {stats.total_length:>12,} bp")
    print(f"  Largest contig      {stats.largest:>12,} bp")
    print(f"  N50                 {stats.n50:>12,} bp")
    print(f"  L50                 {stats.l50:>12,}")
    print(f"  auN                 {stats.aun:>12,.0f} bp")
    if stats.ng50 is not None:
        print(f"  NG50                {stats.ng50:>12,} bp")
    if stats.gc_fraction is not None:
        print(f"  GC                  {stats.gc_fraction:>11.2%}")
    if stats.gc_stdev is not None:
        print(f"  GC spread (SD)      {stats.gc_stdev:>12.4f}")
    if stats.has_coverage:
        print(f"  Mean coverage       {stats.mean_coverage:>11.1f}x")
        if stats.coverage_cv is not None:
            print(f"  Coverage CV         {stats.coverage_cv:>12.2f}")
    print()

    level, headline = overall_verdict(findings)
    print(f"  {paint(level, level.upper())}  {headline}")
    print()
    for finding in findings:
        if finding.level != "ok":
            print(f"  {paint(finding.level, '[' + finding.level + ']')} {finding.message}")
    print()
    print(f"  Results written to {outdir.resolve()}")
    print()


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    fasta_path = Path(args.fasta)
    if not fasta_path.exists():
        print(f"error: no such file: {fasta_path}", file=sys.stderr)
        return EXIT_ERROR

    formats = [f.strip().lower() for f in args.formats.split(",") if f.strip()]
    unsupported = set(formats) - {"png", "pdf", "svg"}
    if unsupported:
        print(f"error: unsupported figure format(s): {', '.join(sorted(unsupported))}",
              file=sys.stderr)
        return EXIT_ERROR
    if not args.no_html and not args.no_figures and "png" not in formats:
        formats.append("png")

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    try:
        contigs = [c for c in iter_contigs(str(fasta_path)) if c.length >= args.min_length]
    except FastaParseError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return EXIT_ERROR
    except OSError as exc:
        print(f"error: could not read {fasta_path}: {exc}", file=sys.stderr)
        return EXIT_ERROR

    if not contigs:
        print("error: no contigs remained. If --min-length was used, it may have "
              "removed every contig.", file=sys.stderr)
        return EXIT_ERROR

    stats = compute_stats(contigs, expected_genome_size=args.expected_size)
    findings = evaluate(stats, mode=args.mode)

    figures: dict[str, list[str]] = {}
    if not args.no_figures:
        from genoqc import plots  # imported late; matplotlib is slow to load
        figures = plots.generate_all(stats, outdir / "figures", formats)

    tables = write_tables(stats, outdir)
    summary = build_summary(
        stats, findings, str(fasta_path), args.mode, tables, figures,
        options={"min_length": args.min_length, "expected_size": args.expected_size,
                 "formats": formats},
    )
    write_summary_json(summary, outdir)

    if not args.no_html:
        write_html(summary, stats, figures, outdir)

    if not args.quiet:
        _print_console(stats, findings, outdir, colour=sys.stdout.isatty())

    level, _ = overall_verdict(findings)
    return EXIT_FAIL if level == "fail" else EXIT_OK


if __name__ == "__main__":
    raise SystemExit(main())
