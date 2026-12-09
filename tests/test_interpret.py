"""Tests for the interpretation layer."""

import pytest

from genoqc.fasta import iter_contigs
from genoqc.interpret import evaluate, overall_verdict
from genoqc.metrics import compute_stats
from tests.conftest import _contig


def _findings(stats, mode="unknown"):
    return {f.metric: f for f in evaluate(stats, mode=mode)}


def _assembly(tmp_path, records):
    path = tmp_path / "a.fa"
    path.write_text("".join(records), encoding="utf-8")
    return compute_stats(iter_contigs(str(path)))


def test_unknown_mode_withholds_judgement(tmp_path):
    """N50 means nothing without knowing what the assembly is meant to be."""
    stats = _assembly(tmp_path, [_contig("c1", 60_000, 0.5, 25.0)])
    finding = _findings(stats, mode="unknown")["n50"]
    assert finding.level == "info"
    assert "--mode" in finding.message


def test_metagenome_mode_declines_to_judge_n50(tmp_path):
    """For an unbinned metagenome N50 averages across every organism."""
    stats = _assembly(tmp_path, [_contig(f"c{i}", 500, 0.5, 5.0) for i in range(20)])
    assert _findings(stats, mode="metagenome")["n50"].level == "info"


def test_good_contiguity_for_mag(tmp_path):
    stats = _assembly(tmp_path, [_contig(f"c{i}", 60_000, 0.5, 25.0) for i in range(30)])
    assert _findings(stats, mode="mag")["n50"].level == "ok"


def test_same_n50_judged_differently_by_mode(tmp_path):
    """25 kb N50 is good contiguity for a MAG, but only middling for a
    cultured isolate, where short reads alone routinely do better."""
    stats = _assembly(tmp_path, [_contig(f"c{i}", 25_000, 0.5, 25.0) for i in range(40)])
    assert _findings(stats, mode="mag")["n50"].level == "ok"
    assert _findings(stats, mode="isolate")["n50"].level == "info"


def test_fragmented_assembly_warns(tmp_path):
    stats = _assembly(tmp_path, [_contig(f"c{i}", 1_200, 0.5, 25.0) for i in range(600)])
    assert _findings(stats, mode="mag")["n50"].level == "warn"


def test_wide_gc_spread_fails(tmp_path):
    """Two organisms at clearly different GC must be caught."""
    records = ([_contig(f"a{i}", 30_000, 0.35, 25.0) for i in range(20)] +
               [_contig(f"b{i}", 30_000, 0.65, 25.0) for i in range(20)])
    stats = _assembly(tmp_path, records)
    finding = _findings(stats, mode="mag")["gc_stdev"]
    assert finding.level == "fail"
    assert "more than one organism" in finding.message
    assert overall_verdict(evaluate(stats, mode="mag"))[0] == "fail"


def test_tight_gc_spread_passes(tmp_path):
    records = [_contig(f"c{i}", 30_000, 0.48, 25.0) for i in range(30)]
    assert _findings(_assembly(tmp_path, records), mode="mag")["gc_stdev"].level == "ok"


def test_metagenome_mode_accepts_wide_gc(tmp_path):
    """Compositional spread is the expected state before binning."""
    records = ([_contig(f"a{i}", 30_000, 0.35, 25.0) for i in range(20)] +
               [_contig(f"b{i}", 30_000, 0.65, 25.0) for i in range(20)])
    assert _findings(_assembly(tmp_path, records), mode="metagenome")["gc_stdev"].level == "info"


def test_uneven_coverage_warns(tmp_path):
    """Contigs from one organism in one sample should share a depth."""
    records = ([_contig(f"a{i}", 30_000, 0.48, 60.0) for i in range(20)] +
               [_contig(f"b{i}", 30_000, 0.48, 5.0) for i in range(20)])
    finding = _findings(_assembly(tmp_path, records), mode="mag")["coverage_cv"]
    assert finding.level == "warn"
    assert "abundances" in finding.message


def test_missing_coverage_is_reported_not_guessed(tmp_path):
    records = [_contig(f"c{i}", 30_000, 0.48) for i in range(10)]   # no coverage
    finding = _findings(_assembly(tmp_path, records), mode="mag")["coverage"]
    assert finding.level == "info"
    assert "MEGAHIT" in finding.message


def test_oversized_bin_warns(tmp_path):
    records = [_contig(f"c{i}", 900_000, 0.48, 25.0) for i in range(20)]   # 18 Mb
    finding = _findings(_assembly(tmp_path, records), mode="mag")["total_length"]
    assert finding.level == "warn"
    assert "binned together" in finding.message


def test_high_ambiguous_fraction_warns(tmp_path):
    path = tmp_path / "ns.fa"
    sequence = "A" * 9_000 + "N" * 1_000   # 10% N
    path.write_text(f">c1\n{sequence}\n", encoding="utf-8")
    stats = compute_stats(iter_contigs(str(path)))
    assert _findings(stats, mode="mag")["n_fraction"].level == "warn"


def test_findings_sorted_by_severity(tmp_path):
    records = ([_contig(f"a{i}", 800, 0.35, 60.0) for i in range(50)] +
               [_contig(f"b{i}", 800, 0.65, 5.0) for i in range(50)])
    levels = [f.level for f in evaluate(_assembly(tmp_path, records), mode="mag")]
    order = {"fail": 0, "warn": 1, "info": 2, "ok": 3}
    assert levels == sorted(levels, key=lambda level: order[level])
