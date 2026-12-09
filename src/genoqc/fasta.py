"""Streaming FASTA reader that summarises each contig without holding it.

Assemblies are large - a raw metagenome assembly can be hundreds of
megabases across hundreds of thousands of contigs - and every statistic
GenoQC reports is a per-contig summary rather than the sequence itself.
So sequences are consumed line by line and reduced to counts as they are
read, and the full sequence is never retained.

Biopython's SeqIO would do the parsing, but it builds a Seq object per
record and pulls in a large dependency for what is a handful of lines of
counting.  Parsing directly keeps installation to three packages.
"""

from __future__ import annotations

import gzip
import io
import re
from dataclasses import dataclass
from typing import Iterator

# Unambiguous bases.  Everything else is either an N (an explicit gap or
# unknown base) or an IUPAC ambiguity code such as R, Y, S or W.
_GC = frozenset("GCgc")
_AT = frozenset("ATat")
_N = frozenset("Nn")

# Assemblers encode per-contig coverage in the header, each in its own way:
#   MEGAHIT   >k141_85405 flag=1 multi=24.0000 len=22336
#   SPAdes    >NODE_1_length_52364_cov_12.345678
#   Flye      >contig_1 ... (no coverage in header)
# Coverage is worth extracting because, together with GC, it is the main
# evidence for whether a MAG's contigs came from one organism.
_COVERAGE_PATTERNS = [
    re.compile(r"multi=([0-9]*\.?[0-9]+)"),          # MEGAHIT
    re.compile(r"_cov_([0-9]*\.?[0-9]+)"),           # SPAdes
    re.compile(r"\bcov(?:erage)?[=:]([0-9]*\.?[0-9]+)", re.IGNORECASE),
]

# SPAdes also encodes length, which we ignore in favour of counting, since
# a header can disagree with the sequence it labels.
_RUN_OF_N = re.compile(r"[Nn]{1,}")


class FastaParseError(ValueError):
    """Raised when a file is not usable as FASTA."""


@dataclass
class Contig:
    """Per-contig summary.  Deliberately holds no sequence."""

    name: str
    header: str
    length: int
    gc_bases: int
    at_bases: int
    n_bases: int
    ambiguous_bases: int       # IUPAC codes other than N
    gap_count: int             # runs of N, not individual Ns
    longest_gap: int
    coverage: float | None

    @property
    def gc_fraction(self) -> float | None:
        """GC over unambiguous bases only.

        Dividing by total length would make a contig look GC-poor simply
        because it contains gaps, which is a different problem.
        """
        resolved = self.gc_bases + self.at_bases
        return self.gc_bases / resolved if resolved else None

    @property
    def n_fraction(self) -> float:
        return self.n_bases / self.length if self.length else 0.0


def _open_text(path: str) -> io.TextIOBase:
    """Open a plain or gzip-compressed FASTA, detected by magic number."""
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def _extract_coverage(header: str) -> float | None:
    for pattern in _COVERAGE_PATTERNS:
        match = pattern.search(header)
        if match:
            try:
                return float(match.group(1))
            except ValueError:
                continue
    return None


class _Accumulator:
    """Counts bases for one contig as its lines arrive."""

    def __init__(self, header: str) -> None:
        self.header = header
        self.name = header.split()[0] if header.split() else header
        self.length = 0
        self.gc = 0
        self.at = 0
        self.n = 0
        self.ambiguous = 0
        self.gap_count = 0
        self.longest_gap = 0
        # Tracks an N-run continuing across a line boundary, so a gap split
        # by line wrapping is counted once rather than twice.
        self._open_gap = 0

    def add_line(self, line: str) -> None:
        self.length += len(line)
        for base in line:
            if base in _GC:
                self.gc += 1
            elif base in _AT:
                self.at += 1
            elif base in _N:
                self.n += 1
            else:
                self.ambiguous += 1

        # Gap runs, handling continuation across lines.
        position = 0
        for match in _RUN_OF_N.finditer(line):
            run = match.end() - match.start()
            if match.start() == 0 and self._open_gap:
                self._open_gap += run
            else:
                self._close_gap()
                self._open_gap = run
            if match.end() < len(line):
                self._close_gap()
            position = match.end()
        if position == 0 and self._open_gap and not line[:1] in _N:
            self._close_gap()

    def _close_gap(self) -> None:
        if self._open_gap:
            self.gap_count += 1
            self.longest_gap = max(self.longest_gap, self._open_gap)
            self._open_gap = 0

    def finish(self) -> Contig:
        self._close_gap()
        return Contig(
            name=self.name,
            header=self.header,
            length=self.length,
            gc_bases=self.gc,
            at_bases=self.at,
            n_bases=self.n,
            ambiguous_bases=self.ambiguous,
            gap_count=self.gap_count,
            longest_gap=self.longest_gap,
            coverage=_extract_coverage(self.header),
        )


def iter_contigs(path: str) -> Iterator[Contig]:
    """Yield a Contig summary for every record in a FASTA file.

    Raises
    ------
    FastaParseError
        If the file does not begin with a '>' record header, or contains
        no records at all.
    """
    stream = _open_text(path)
    current: _Accumulator | None = None
    seen_any = False

    try:
        for line_number, raw in enumerate(stream, start=1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current is not None:
                    yield current.finish()
                current = _Accumulator(line[1:].strip())
                seen_any = True
                continue
            if current is None:
                raise FastaParseError(
                    f"{path}: sequence at line {line_number} precedes any '>' header; "
                    "this does not look like FASTA"
                )
            current.add_line(line)

        if current is not None:
            yield current.finish()
    finally:
        stream.close()

    if not seen_any:
        raise FastaParseError(f"{path}: no FASTA records found")
