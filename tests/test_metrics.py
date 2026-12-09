"""Tests for assembly statistics, against hand-worked expected values."""

import pytest

from genoqc.fasta import iter_contigs
from genoqc.metrics import (
    AssemblyStats,
    area_under_nx,
    compute_stats,
    nx_statistic,
)
from tests.conftest import HAND_WORKED


def test_n50_hand_worked():
    n50, l50 = nx_statistic(HAND_WORKED["lengths"], 0.5)
    assert (n50, l50) == (HAND_WORKED["n50"], HAND_WORKED["l50"])


def test_n90_hand_worked():
    n90, l90 = nx_statistic(HAND_WORKED["lengths"], 0.9)
    assert (n90, l90) == (HAND_WORKED["n90"], HAND_WORKED["l90"])


def test_nx_is_order_independent():
    """Input order must not matter; the function sorts internally."""
    shuffled = [70, 100, 60, 90, 80]
    assert nx_statistic(shuffled, 0.5) == nx_statistic(HAND_WORKED["lengths"], 0.5)


def test_aun_hand_worked():
    assert area_under_nx(HAND_WORKED["lengths"]) == pytest.approx(HAND_WORKED["aun"])


def test_aun_equals_length_for_single_contig():
    """With one contig, the length-weighted mean length is that length."""
    assert area_under_nx([5000]) == pytest.approx(5000.0)


def test_empty_assembly_is_handled():
    assert nx_statistic([], 0.5) == (0, 0)
    assert area_under_nx([]) == 0.0


def test_ng50_uses_expected_size_not_assembly_size():
    """NG50 against a larger expected genome must be no greater than N50,
    because a larger target is reached further down the sorted contigs."""
    lengths = HAND_WORKED["lengths"]
    stats = AssemblyStats(contigs=[], expected_genome_size=800)
    n50 = nx_statistic(lengths, 0.5)[0]
    ng50 = nx_statistic(lengths, 0.5, total=800)[0]
    assert ng50 <= n50
    assert stats.ng50 == 0   # no contigs loaded


def test_ng50_is_none_without_expected_size(hand_worked_fasta):
    stats = compute_stats(iter_contigs(str(hand_worked_fasta)))
    assert stats.ng50 is None


def test_stats_from_fasta(hand_worked_fasta):
    stats = compute_stats(iter_contigs(str(hand_worked_fasta)))
    assert stats.n_contigs == 5
    assert stats.total_length == HAND_WORKED["total"]
    assert stats.largest == 100 and stats.smallest == 60
    assert stats.n50 == HAND_WORKED["n50"] and stats.l50 == HAND_WORKED["l50"]
    assert stats.aun == pytest.approx(HAND_WORKED["aun"])
    assert stats.mean_length == pytest.approx(80.0)
    assert stats.median_length == pytest.approx(80.0)
    assert stats.gc_fraction == pytest.approx(0.5, abs=0.01)


def test_gc_spread_is_zero_for_uniform_assembly(hand_worked_fasta):
    stats = compute_stats(iter_contigs(str(hand_worked_fasta)))
    assert stats.gc_stdev == pytest.approx(0.0, abs=0.01)


def test_gc_spread_is_length_weighted(tmp_path):
    """A short aberrant contig must move the spread far less than a long one.

    This is the point of weighting: a 200 bp contig at odd GC is noise,
    a 200 kb one at the same GC is a second organism.
    """
    from tests.conftest import _contig

    short_outlier = tmp_path / "short.fa"
    short_outlier.write_text(
        _contig("big", 100_000, 0.50) + _contig("odd", 200, 0.80), encoding="utf-8"
    )
    long_outlier = tmp_path / "long.fa"
    long_outlier.write_text(
        _contig("big", 100_000, 0.50) + _contig("odd", 100_000, 0.80), encoding="utf-8"
    )

    short_spread = compute_stats(iter_contigs(str(short_outlier))).gc_stdev
    long_spread = compute_stats(iter_contigs(str(long_outlier))).gc_stdev

    # The same 0.30 GC deviation, at 200 bp versus 100 kb. Weighting by
    # length makes the long outlier register an order of magnitude more
    # strongly; an unweighted spread would score the two identically.
    assert long_spread > 10 * short_spread
    assert short_spread < 0.02
    assert long_spread > 0.10


def test_size_breakdown(hand_worked_fasta):
    stats = compute_stats(iter_contigs(str(hand_worked_fasta)))
    rows = dict((threshold, count) for threshold, count, _ in stats.size_breakdown())
    # Every contig is under 1 kb in this fixture.
    assert rows[1_000] == 0


def test_coverage_statistics(hand_worked_fasta):
    stats = compute_stats(iter_contigs(str(hand_worked_fasta)))
    assert stats.has_coverage is True
    assert stats.mean_coverage == pytest.approx(20.0)
    assert stats.coverage_cv == pytest.approx(0.0, abs=1e-9)


def test_nx_curve_covers_requested_points(hand_worked_fasta):
    stats = compute_stats(iter_contigs(str(hand_worked_fasta)))
    curve = stats.nx_curve()
    assert [x for x, _ in curve] == [10, 20, 30, 40, 50, 60, 70, 80, 90]
    assert dict(curve)[50] == HAND_WORKED["n50"]
