"""Assembly contiguity and composition statistics.

The headline number for an assembly is N50, but N50 alone is a poor
summary and is easy to game: splitting off small contigs raises it.  So
GenoQC reports the whole Nx curve, auN, and the size-threshold breakdown
alongside it, and treats composition (GC and coverage spread) as a
first-class signal rather than an afterthought - because for a
metagenome-assembled genome, compositional heterogeneity is the main
evidence of contamination.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Iterable, Sequence

from genoqc.fasta import Contig

# Size thresholds reported as "contigs at least this long".  1 kb is the
# usual minimum for a contig to carry a complete gene; 100 kb indicates
# genuinely contiguous assembly.
SIZE_THRESHOLDS = [1_000, 5_000, 10_000, 50_000, 100_000]

# Nx values reported as a curve.
NX_POINTS = [10, 20, 30, 40, 50, 60, 70, 80, 90]


def nx_statistic(
    lengths: Sequence[int], fraction: float, total: int | None = None
) -> tuple[int, int]:
    """Return (Nx, Lx) for a given fraction of assembly length.

    Nx is the length of the contig at which the cumulative sum of contigs,
    sorted longest first, reaches ``fraction`` of the total.  Lx is how many
    contigs that took.

    Parameters
    ----------
    lengths:
        Contig lengths, in any order.
    fraction:
        Between 0 and 1.  0.5 gives the familiar N50.
    total:
        Assembly size to measure the fraction against.  Defaults to the sum
        of ``lengths``.  Passing an expected genome size instead yields the
        NGx statistics, which are comparable across assemblies of the same
        organism in a way that Nx is not.

    Notes
    -----
    The convention used here is the common one: the statistic is the length
    of the first contig at which the cumulative sum reaches or exceeds the
    target.  Tools differ at the boundary, which is one reason N50 values
    from different programs can disagree by a base or two.
    """
    if not lengths:
        return 0, 0
    ordered = sorted(lengths, reverse=True)
    target = (total if total is not None else sum(ordered)) * fraction
    cumulative = 0
    for index, length in enumerate(ordered, start=1):
        cumulative += length
        if cumulative >= target:
            return length, index
    # Only reachable when `total` exceeds the actual assembly size, i.e. the
    # assembly is smaller than the expected genome: the statistic is undefined.
    return 0, 0


def area_under_nx(lengths: Sequence[int]) -> float:
    """The auN statistic: the area under the Nx curve.

    Equivalently the length-weighted mean contig length, sum(L^2)/sum(L).
    Unlike N50 it responds smoothly to every contig rather than to whichever
    one happens to straddle the 50% mark, so it is far less sensitive to
    small changes in the assembly and much harder to inflate.
    """
    total = sum(lengths)
    if not total:
        return 0.0
    return sum(length * length for length in lengths) / total


def _mean(values: Sequence[float]) -> float | None:
    return sum(values) / len(values) if values else None


def _stdev(values: Sequence[float]) -> float | None:
    if len(values) < 2:
        return None
    mean = sum(values) / len(values)
    variance = sum((v - mean) ** 2 for v in values) / (len(values) - 1)
    return math.sqrt(variance)


def _median(values: Sequence[float]) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    middle = len(ordered) // 2
    if len(ordered) % 2:
        return float(ordered[middle])
    return (ordered[middle - 1] + ordered[middle]) / 2


def _weighted_mean(values: Sequence[float], weights: Sequence[float]) -> float | None:
    total_weight = sum(weights)
    if not total_weight:
        return None
    return sum(v * w for v, w in zip(values, weights)) / total_weight


def _weighted_stdev(values: Sequence[float], weights: Sequence[float]) -> float | None:
    """Length-weighted standard deviation.

    Weighting by contig length matters: a 200 bp contig with aberrant GC is
    noise, while a 200 kb one with the same deviation is a different
    organism.  An unweighted spread would treat them identically.
    """
    mean = _weighted_mean(values, weights)
    if mean is None or len(values) < 2:
        return None
    total_weight = sum(weights)
    variance = sum(w * (v - mean) ** 2 for v, w in zip(values, weights)) / total_weight
    return math.sqrt(variance)


@dataclass
class AssemblyStats:
    """Every statistic GenoQC computes for one assembly."""

    contigs: list[Contig] = field(default_factory=list)
    expected_genome_size: int | None = None

    # --- Size and contiguity -------------------------------------------------
    @property
    def n_contigs(self) -> int:
        return len(self.contigs)

    @property
    def lengths(self) -> list[int]:
        return [c.length for c in self.contigs]

    @property
    def total_length(self) -> int:
        return sum(self.lengths)

    @property
    def largest(self) -> int:
        return max(self.lengths) if self.contigs else 0

    @property
    def smallest(self) -> int:
        return min(self.lengths) if self.contigs else 0

    @property
    def mean_length(self) -> float | None:
        return _mean(self.lengths)

    @property
    def median_length(self) -> float | None:
        return _median(self.lengths)

    @property
    def n50(self) -> int:
        return nx_statistic(self.lengths, 0.5)[0]

    @property
    def l50(self) -> int:
        return nx_statistic(self.lengths, 0.5)[1]

    @property
    def n90(self) -> int:
        return nx_statistic(self.lengths, 0.9)[0]

    @property
    def l90(self) -> int:
        return nx_statistic(self.lengths, 0.9)[1]

    @property
    def aun(self) -> float:
        return area_under_nx(self.lengths)

    @property
    def ng50(self) -> int | None:
        """N50 measured against an expected genome size rather than the
        assembly's own size, so two assemblies of the same organism are
        comparable even when one is more complete."""
        if not self.expected_genome_size:
            return None
        return nx_statistic(self.lengths, 0.5, total=self.expected_genome_size)[0]

    def nx_curve(self) -> list[tuple[int, int]]:
        """[(x, Nx)] across NX_POINTS, for plotting contiguity as a curve."""
        return [(x, nx_statistic(self.lengths, x / 100)[0]) for x in NX_POINTS]

    def size_breakdown(self) -> list[tuple[int, int, int]]:
        """[(threshold, contigs at least that long, their summed length)]."""
        rows = []
        for threshold in SIZE_THRESHOLDS:
            kept = [length for length in self.lengths if length >= threshold]
            rows.append((threshold, len(kept), sum(kept)))
        return rows

    # --- Composition ---------------------------------------------------------
    @property
    def gc_fraction(self) -> float | None:
        """Assembly-wide GC over unambiguous bases."""
        gc = sum(c.gc_bases for c in self.contigs)
        resolved = gc + sum(c.at_bases for c in self.contigs)
        return gc / resolved if resolved else None

    @property
    def gc_values(self) -> list[float]:
        return [c.gc_fraction for c in self.contigs if c.gc_fraction is not None]

    @property
    def gc_weights(self) -> list[float]:
        return [float(c.length) for c in self.contigs if c.gc_fraction is not None]

    @property
    def gc_stdev(self) -> float | None:
        """Length-weighted spread of per-contig GC.

        For a single bacterial genome this is small - typically under 0.03 -
        because GC content is a stable species-level property. A larger value
        in a MAG is the classic signature of more than one organism in the bin.
        """
        return _weighted_stdev(self.gc_values, self.gc_weights)

    @property
    def n_bases(self) -> int:
        return sum(c.n_bases for c in self.contigs)

    @property
    def n_fraction(self) -> float:
        return self.n_bases / self.total_length if self.total_length else 0.0

    @property
    def ambiguous_bases(self) -> int:
        """IUPAC ambiguity codes other than N."""
        return sum(c.ambiguous_bases for c in self.contigs)

    @property
    def gap_count(self) -> int:
        return sum(c.gap_count for c in self.contigs)

    # --- Coverage ------------------------------------------------------------
    @property
    def coverage_values(self) -> list[float]:
        return [c.coverage for c in self.contigs if c.coverage is not None]

    @property
    def has_coverage(self) -> bool:
        return bool(self.coverage_values)

    @property
    def mean_coverage(self) -> float | None:
        weights = [float(c.length) for c in self.contigs if c.coverage is not None]
        return _weighted_mean(self.coverage_values, weights)

    @property
    def coverage_cv(self) -> float | None:
        """Coefficient of variation of per-contig coverage, length-weighted.

        Contigs from one organism in one sample share a depth, because they
        were sequenced from the same number of cells.  A high CV means the
        bin is drawing from populations at different abundances.
        """
        values = self.coverage_values
        if len(values) < 2:
            return None
        weights = [float(c.length) for c in self.contigs if c.coverage is not None]
        mean = _weighted_mean(values, weights)
        spread = _weighted_stdev(values, weights)
        if not mean or spread is None:
            return None
        return spread / mean


def compute_stats(
    contigs: Iterable[Contig], expected_genome_size: int | None = None
) -> AssemblyStats:
    """Collect contigs and return the statistics object."""
    return AssemblyStats(contigs=list(contigs), expected_genome_size=expected_genome_size)
