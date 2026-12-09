"""End-to-end tests for the GenoQC command line."""

import json

from genoqc.cli import _parse_size, main


def test_full_run_produces_every_artefact(example_clean, tmp_path):
    assert main(["--fasta", str(example_clean), "--out", str(tmp_path),
                 "--mode", "mag", "--quiet"]) == 0

    for name in ("summary.json", "summary.tsv", "contigs.tsv",
                 "nx_curve.tsv", "size_breakdown.tsv", "report.html"):
        assert (tmp_path / name).exists(), f"{name} was not written"
    assert (tmp_path / "figures" / "gc_coverage.png").exists()
    assert (tmp_path / "figures" / "cumulative_length.pdf").exists()


def test_summary_json_envelope(example_clean, tmp_path):
    """The envelope is shared with the other tools in the suite."""
    main(["--fasta", str(example_clean), "--out", str(tmp_path),
          "--quiet", "--no-figures"])
    summary = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))

    assert summary["tool"] == "genoqc"
    for key in ("version", "generated", "input", "options",
                "verdict", "metrics", "findings", "tables"):
        assert key in summary
    assert summary["metrics"]["n_contigs"] > 0
    assert summary["metrics"]["n50"] > 0


def test_html_report_is_self_contained(example_clean, tmp_path):
    main(["--fasta", str(example_clean), "--out", str(tmp_path), "--quiet"])
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    assert "data:image/png;base64," in html


def test_min_length_filters_contigs(example_clean, tmp_path):
    main(["--fasta", str(example_clean), "--out", str(tmp_path),
          "--min-length", "10000", "--quiet", "--no-figures"])
    summary = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))
    assert summary["metrics"]["smallest_contig"] >= 10_000


def test_expected_size_enables_ng50(example_clean, tmp_path):
    main(["--fasta", str(example_clean), "--out", str(tmp_path),
          "--expected-size", "4Mb", "--quiet", "--no-figures"])
    summary = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))
    assert summary["metrics"]["ng50"] is not None
    assert summary["options"]["expected_size"] == 4_000_000


def test_missing_file_returns_error_code(tmp_path):
    assert main(["--fasta", str(tmp_path / "nope.fa"), "--out", str(tmp_path)]) == 2


def test_min_length_removing_everything_is_an_error(example_clean, tmp_path):
    assert main(["--fasta", str(example_clean), "--out", str(tmp_path),
                 "--min-length", "99999999", "--quiet"]) == 2


def test_bad_format_rejected(example_clean, tmp_path):
    assert main(["--fasta", str(example_clean), "--out", str(tmp_path),
                 "--formats", "tiff"]) == 2


class TestParseSize:
    """--expected-size should accept the forms people actually type."""

    def test_plain_integer(self):
        assert _parse_size("4600000") == 4_600_000

    def test_megabases(self):
        assert _parse_size("4.6Mb") == 4_600_000
        assert _parse_size("4.6M") == 4_600_000

    def test_kilobases(self):
        assert _parse_size("850kb") == 850_000

    def test_gigabases(self):
        assert _parse_size("3.2Gb") == 3_200_000_000

    def test_commas_tolerated(self):
        assert _parse_size("4,600,000") == 4_600_000

    def test_nonsense_rejected(self):
        import argparse
        import pytest

        with pytest.raises(argparse.ArgumentTypeError):
            _parse_size("big")
