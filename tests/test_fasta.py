"""Tests for the streaming FASTA reader."""

import gzip

import pytest

from genoqc.fasta import FastaParseError, iter_contigs


def test_reads_all_records(hand_worked_fasta):
    contigs = list(iter_contigs(str(hand_worked_fasta)))
    assert len(contigs) == 5
    assert [c.length for c in contigs] == [100, 90, 80, 70, 60]


def test_gc_excludes_ambiguous_bases(tmp_path):
    """GC is computed over resolved bases, so gaps do not make a contig
    look GC-poor - that is a different problem with a different cause."""
    path = tmp_path / "gaps.fa"
    path.write_text(">c1\nGGGGAAAANNNNNNNN\n", encoding="utf-8")
    contig = next(iter(iter_contigs(str(path))))
    assert contig.length == 16
    assert contig.n_bases == 8
    assert contig.gc_fraction == pytest.approx(0.5)   # 4 of 8 resolved bases
    assert contig.n_fraction == pytest.approx(0.5)    # 8 of 16 total


def test_gap_spanning_a_line_break_counts_once(tmp_path):
    """A run of Ns split by line wrapping is one gap, not two."""
    path = tmp_path / "wrapped.fa"
    path.write_text(">c1\nAAAAANNNNN\nNNNNNAAAAA\n", encoding="utf-8")
    contig = next(iter(iter_contigs(str(path))))
    assert contig.n_bases == 10
    assert contig.gap_count == 1
    assert contig.longest_gap == 10


def test_multiple_separate_gaps(tmp_path):
    path = tmp_path / "two.fa"
    path.write_text(">c1\nAAANNAAANNNAAA\n", encoding="utf-8")
    contig = next(iter(iter_contigs(str(path))))
    assert contig.gap_count == 2
    assert contig.longest_gap == 3


@pytest.mark.parametrize(
    "header,expected",
    [
        ("k141_85405 flag=1 multi=24.0000 len=22336", 24.0),      # MEGAHIT
        ("NODE_1_length_52364_cov_12.345678", 12.345678),         # SPAdes
        ("contig_7 coverage=8.5", 8.5),
        ("contig_7 cov:3.25", 3.25),
        ("plain_contig_name", None),
    ],
)
def test_coverage_is_extracted_from_assembler_headers(tmp_path, header, expected):
    path = tmp_path / "cov.fa"
    path.write_text(f">{header}\nACGT\n", encoding="utf-8")
    contig = next(iter(iter_contigs(str(path))))
    assert contig.coverage == expected


def test_name_is_first_whitespace_token(tmp_path):
    path = tmp_path / "name.fa"
    path.write_text(">k141_1 flag=1 multi=3.0 len=4\nACGT\n", encoding="utf-8")
    assert next(iter(iter_contigs(str(path)))).name == "k141_1"


def test_iupac_codes_counted_separately_from_n(tmp_path):
    path = tmp_path / "iupac.fa"
    path.write_text(">c1\nACGTRYSWNN\n", encoding="utf-8")
    contig = next(iter(iter_contigs(str(path))))
    assert contig.n_bases == 2
    assert contig.ambiguous_bases == 4   # R, Y, S, W


def test_lowercase_is_counted(tmp_path):
    """Soft-masked assemblies use lowercase for repeats; those are real bases."""
    path = tmp_path / "soft.fa"
    path.write_text(">c1\ngcGCatAT\n", encoding="utf-8")
    contig = next(iter(iter_contigs(str(path))))
    assert contig.length == 8
    assert contig.gc_fraction == pytest.approx(0.5)


def test_gzip_detected_by_magic_number(tmp_path, hand_worked_fasta):
    path = tmp_path / "squashed.fa.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(hand_worked_fasta.read_text(encoding="utf-8"))
    assert len(list(iter_contigs(str(path)))) == 5


def test_sequence_before_header_raises(tmp_path):
    path = tmp_path / "bad.fa"
    path.write_text("ACGTACGT\n>c1\nACGT\n", encoding="utf-8")
    with pytest.raises(FastaParseError):
        list(iter_contigs(str(path)))


def test_empty_file_raises(tmp_path):
    path = tmp_path / "empty.fa"
    path.write_text("", encoding="utf-8")
    with pytest.raises(FastaParseError):
        list(iter_contigs(str(path)))
