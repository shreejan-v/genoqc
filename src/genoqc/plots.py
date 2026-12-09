"""Figure generation for assembly quality control.

The two figures that carry the most information are the cumulative-length
curve, which shows contiguity as a shape rather than a single number, and
the GC-versus-coverage scatter, which is the standard way to see whether a
metagenome bin holds one organism or several.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from genoqc import style
from genoqc.metrics import AssemblyStats


def _save(fig, outdir: Path, name: str, formats: list[str]) -> list[str]:
    outdir.mkdir(parents=True, exist_ok=True)
    written = []
    for extension in formats:
        path = outdir / f"{name}.{extension}"
        fig.savefig(path)
        written.append(str(path))
    plt.close(fig)
    return written


def plot_cumulative_length(stats: AssemblyStats, outdir: Path, formats: list[str]) -> list[str]:
    """Cumulative assembly length against contig rank, with N50 marked.

    This shows what N50 compresses into one number: how quickly the
    assembly accumulates, and whether it is carried by a few long contigs
    or by a long tail of short ones.
    """
    lengths = sorted(stats.lengths, reverse=True)
    if len(lengths) < 2:
        return []

    cumulative = np.cumsum(lengths) / stats.total_length
    ranks = np.arange(1, len(lengths) + 1)

    fig, axis = plt.subplots(figsize=(5.2, 3.3))
    axis.plot(ranks, cumulative, color=style.PRIMARY, linewidth=1.6)
    axis.axhline(0.5, color=style.MUTED, linewidth=0.7, linestyle=":")
    axis.axvline(stats.l50, color=style.ACCENT, linewidth=1.1, linestyle="--")
    axis.annotate(
        f"L50 = {stats.l50:,}\nN50 = {stats.n50:,} bp",
        xy=(stats.l50, 0.5), xytext=(10, -28), textcoords="offset points",
        fontsize=8, color=style.ACCENT,
    )
    axis.set_ylim(0, 1.02)
    axis.yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
    if len(lengths) > 50:
        # A long tail of short contigs compresses to nothing on a linear axis.
        axis.set_xscale("log")
    style.finish(
        fig, axis, "Cumulative assembly length",
        xlabel="Contigs, longest first", ylabel="Share of assembly",
    )
    return _save(fig, outdir, "cumulative_length", formats)


def plot_nx_curve(stats: AssemblyStats, outdir: Path, formats: list[str]) -> list[str]:
    """The full Nx curve, of which N50 is a single point."""
    curve = stats.nx_curve()
    if not curve:
        return []
    xs = [x for x, _ in curve]
    ys = [y for _, y in curve]

    fig, axis = plt.subplots(figsize=(5.0, 3.2))
    axis.plot(xs, ys, color=style.PRIMARY, linewidth=1.6, marker="o", markersize=3.5)
    n50_index = xs.index(50) if 50 in xs else None
    if n50_index is not None:
        axis.plot([50], [ys[n50_index]], marker="o", markersize=7,
                  color=style.ACCENT, zorder=5)
        axis.annotate(f"N50 = {ys[n50_index]:,} bp", xy=(50, ys[n50_index]),
                      xytext=(6, 8), textcoords="offset points",
                      fontsize=8, color=style.ACCENT)
    axis.annotate(f"auN = {stats.aun:,.0f} bp", xy=(0.98, 0.95),
                  xycoords="axes fraction", ha="right", va="top",
                  fontsize=8, color="#444")
    style.finish(fig, axis, "Nx contiguity curve",
                 xlabel="x (% of assembly)", ylabel="Contig length (bp)")
    return _save(fig, outdir, "nx_curve", formats)


def plot_length_distribution(stats: AssemblyStats, outdir: Path,
                             formats: list[str]) -> list[str]:
    """Histogram of contig lengths on a log scale."""
    lengths = [length for length in stats.lengths if length > 0]
    if len(lengths) < 3:
        return []

    fig, axis = plt.subplots(figsize=(5.0, 3.2))
    bins = np.logspace(np.log10(min(lengths)), np.log10(max(lengths)), 40)
    axis.hist(lengths, bins=bins, color=style.PRIMARY, edgecolor="white", linewidth=0.3)
    axis.set_xscale("log")
    axis.axvline(1000, color=style.ACCENT, linewidth=1.0, linestyle=":")
    axis.annotate("1 kb", xy=(1000, axis.get_ylim()[1] * 0.93), xytext=(3, 0),
                  textcoords="offset points", fontsize=7.5, color=style.ACCENT)
    style.finish(fig, axis, "Contig length distribution",
                 xlabel="Contig length (bp, log scale)", ylabel="Contigs")
    return _save(fig, outdir, "length_distribution", formats)


def plot_gc_distribution(stats: AssemblyStats, outdir: Path,
                         formats: list[str]) -> list[str]:
    """Per-contig GC, weighted by contig length.

    Weighting matters: an unweighted histogram is dominated by short
    contigs, whose GC estimates are noisy, and can suggest heterogeneity
    that the bulk of the assembly does not show.
    """
    values = stats.gc_values
    weights = stats.gc_weights
    if len(values) < 3:
        return []

    fig, axis = plt.subplots(figsize=(5.0, 3.2))
    axis.hist(values, bins=40, weights=weights, color=style.PRIMARY,
              edgecolor="white", linewidth=0.3)
    overall = stats.gc_fraction
    if overall is not None:
        axis.axvline(overall, color=style.ACCENT, linewidth=1.2, linestyle="--")
        axis.annotate(f"assembly GC {overall:.1%}", xy=(overall, axis.get_ylim()[1] * 0.9),
                      xytext=(5, 0), textcoords="offset points",
                      fontsize=8, color=style.ACCENT)
    axis.xaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
    axis.yaxis.set_major_formatter(lambda v, _: f"{v / 1e6:.1f}")
    spread = stats.gc_stdev
    if spread is not None:
        axis.annotate(f"weighted SD = {spread:.3f}", xy=(0.02, 0.95),
                      xycoords="axes fraction", va="top", fontsize=8, color="#444")
    style.finish(fig, axis, "GC content across contigs",
                 xlabel="GC fraction", ylabel="Assembly (Mb)")
    return _save(fig, outdir, "gc_distribution", formats)


def plot_gc_coverage(stats: AssemblyStats, outdir: Path, formats: list[str]) -> list[str]:
    """GC against coverage, point area proportional to contig length.

    The standard contamination diagnostic for a metagenome bin. Contigs
    from one organism form a single cloud, because they share both a
    composition and a sequencing depth. Two clouds means two organisms.
    Falls back to GC against length when the headers carry no coverage.
    """
    if not stats.has_coverage:
        return _plot_gc_length(stats, outdir, formats)

    contigs = [c for c in stats.contigs if c.coverage is not None and c.gc_fraction is not None]
    if len(contigs) < 3:
        return []

    gc = [c.gc_fraction for c in contigs]
    coverage = [c.coverage for c in contigs]
    lengths = np.array([c.length for c in contigs], dtype=float)
    # Area proportional to length, so the eye weights long contigs - which
    # are the ones whose composition is reliably estimated.
    sizes = 8 + 180 * (lengths / lengths.max())

    fig, axis = plt.subplots(figsize=(5.2, 3.4))
    axis.scatter(gc, coverage, s=sizes, c=style.PRIMARY, alpha=0.5,
                 edgecolors="white", linewidths=0.4)
    axis.set_yscale("log")
    axis.xaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
    cv = stats.coverage_cv
    if cv is not None:
        axis.annotate(f"coverage CV = {cv:.2f}", xy=(0.98, 0.95),
                      xycoords="axes fraction", ha="right", va="top",
                      fontsize=8, color="#444")
    axis.annotate("point area = contig length", xy=(0.98, 0.87),
                  xycoords="axes fraction", ha="right", va="top",
                  fontsize=7.5, color=style.MUTED)
    style.finish(fig, axis, "GC against coverage",
                 xlabel="GC fraction", ylabel="Coverage (x, log scale)")
    return _save(fig, outdir, "gc_coverage", formats)


def _plot_gc_length(stats: AssemblyStats, outdir: Path, formats: list[str]) -> list[str]:
    """Fallback when no coverage is available in the headers."""
    contigs = [c for c in stats.contigs if c.gc_fraction is not None]
    if len(contigs) < 3:
        return []

    fig, axis = plt.subplots(figsize=(5.2, 3.4))
    axis.scatter([c.gc_fraction for c in contigs], [c.length for c in contigs],
                 s=14, c=style.PRIMARY, alpha=0.5, edgecolors="white", linewidths=0.3)
    axis.set_yscale("log")
    axis.xaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
    axis.annotate("no coverage in headers; showing length instead",
                  xy=(0.98, 0.04), xycoords="axes fraction", ha="right",
                  fontsize=7.5, color=style.MUTED)
    style.finish(fig, axis, "GC against contig length",
                 xlabel="GC fraction", ylabel="Contig length (bp, log scale)")
    return _save(fig, outdir, "gc_coverage", formats)


def plot_size_breakdown(stats: AssemblyStats, outdir: Path, formats: list[str]) -> list[str]:
    """Assembly length retained at each minimum-contig-length threshold."""
    rows = stats.size_breakdown()
    rows = [(threshold, count, length) for threshold, count, length in rows if count]
    if len(rows) < 2:
        return []

    labels = [f"≥{t // 1000}kb" if t >= 1000 else f"≥{t}" for t, _, _ in rows]
    shares = [length / stats.total_length for _, _, length in rows]
    counts = [count for _, count, _ in rows]

    fig, axis = plt.subplots(figsize=(5.0, 3.2))
    bars = axis.bar(labels, shares, color=style.PRIMARY, width=0.6)
    for bar, count in zip(bars, counts):
        axis.annotate(f"{count:,}", (bar.get_x() + bar.get_width() / 2, bar.get_height()),
                      ha="center", va="bottom", fontsize=7.5, color="#444")
    axis.set_ylim(0, 1.12)
    axis.yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
    axis.annotate("labels = contig count", xy=(0.98, 0.95), xycoords="axes fraction",
                  ha="right", va="top", fontsize=7.5, color=style.MUTED)
    style.finish(fig, axis, "Assembly retained by minimum contig length",
                 ylabel="Share of assembly")
    return _save(fig, outdir, "size_breakdown", formats)


def generate_all(stats: AssemblyStats, outdir: Path, formats: list[str]) -> dict[str, list[str]]:
    """Draw every applicable figure."""
    style.apply_style()
    builders = {
        "cumulative_length": plot_cumulative_length,
        "nx_curve": plot_nx_curve,
        "length_distribution": plot_length_distribution,
        "gc_distribution": plot_gc_distribution,
        "gc_coverage": plot_gc_coverage,
        "size_breakdown": plot_size_breakdown,
    }
    produced: dict[str, list[str]] = {}
    for name, builder in builders.items():
        paths = builder(stats, outdir, formats)
        if paths:
            produced[name] = paths
    return produced
