"""Validation against an independently computed assembly.

These are the most important tests in the suite. The expected values come
from a real marine metagenome assembly of 113,470 contigs, computed by a
separate pipeline before GenoQC existed. If GenoQC's arithmetic is wrong,
these fail.

Source: results/assembly_recomputed.tsv in
https://github.com/shreejan-v/Genome-Resolved-Metagenomics
"""

import pytest

from genoqc.metrics import area_under_nx, nx_statistic

# Independently computed reference values.
EXPECTED = {
    "total_contigs": 113_470,
    "total_length_bp": 65_416_277,
    "largest_contig_bp": 222_932,
    "n50_bp": 557,
    "l50": 28_433,
}


def test_contig_count(validation_lengths):
    assert len(validation_lengths) == EXPECTED["total_contigs"]


def test_total_length(validation_lengths):
    assert sum(validation_lengths) == EXPECTED["total_length_bp"]


def test_largest_contig(validation_lengths):
    assert max(validation_lengths) == EXPECTED["largest_contig_bp"]


def test_n50_matches_independent_computation(validation_lengths):
    """N50 on 113,470 real contigs, against a value computed elsewhere."""
    n50, _ = nx_statistic(validation_lengths, 0.5)
    assert n50 == EXPECTED["n50_bp"]


def test_l50_matches_independent_computation(validation_lengths):
    _, l50 = nx_statistic(validation_lengths, 0.5)
    assert l50 == EXPECTED["l50"]


def test_aun_is_below_largest_contig(validation_lengths):
    """auN is a length-weighted mean, so it must lie between N50 and the
    largest contig for any assembly with a long tail."""
    aun = area_under_nx(validation_lengths)
    assert EXPECTED["n50_bp"] < aun < EXPECTED["largest_contig_bp"]


def test_nx_curve_is_monotonically_decreasing(validation_lengths):
    """Nx must never increase with x: a larger share of the assembly can
    only be reached by including shorter contigs."""
    values = [nx_statistic(validation_lengths, x / 100)[0] for x in range(10, 100, 10)]
    assert values == sorted(values, reverse=True)
