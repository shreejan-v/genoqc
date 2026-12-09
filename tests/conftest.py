"""Shared test fixtures."""

import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

ROOT = Path(__file__).resolve().parents[1]

# A five-contig assembly whose every statistic can be worked out by hand.
# Lengths 100, 90, 80, 70, 60 -> total 400.
#   N50: half of 400 is 200; cumulative 100, 190, 270 reaches it at the
#        third contig, so N50 = 80 and L50 = 3.
#   N90: 90% of 400 is 360; cumulative reaches it at the fifth contig,
#        so N90 = 60 and L90 = 5.
#   auN: (100^2 + 90^2 + 80^2 + 70^2 + 60^2) / 400 = 33000 / 400 = 82.5
HAND_WORKED = {
    "lengths": [100, 90, 80, 70, 60],
    "total": 400,
    "n50": 80, "l50": 3,
    "n90": 60, "l90": 5,
    "aun": 82.5,
}


def _contig(name: str, length: int, gc: float, coverage: float | None = None) -> str:
    """Build a FASTA record with an exact GC fraction and optional coverage."""
    gc_count = round(length * gc)
    sequence = "G" * gc_count + "A" * (length - gc_count)
    header = f">{name}"
    if coverage is not None:
        header += f" flag=1 multi={coverage:.4f} len={length}"
    lines = [sequence[i:i + 60] for i in range(0, len(sequence), 60)]
    return header + "\n" + "\n".join(lines) + "\n"


@pytest.fixture
def hand_worked_fasta(tmp_path):
    """Five contigs with the lengths in HAND_WORKED, all at 50% GC."""
    path = tmp_path / "hand.fa"
    path.write_text(
        "".join(_contig(f"contig_{i}", length, 0.5, 20.0)
                for i, length in enumerate(HAND_WORKED["lengths"])),
        encoding="utf-8",
    )
    return path


@pytest.fixture
def example_clean(tmp_path_factory):
    """The synthetic clean assembly, generated on demand if absent."""
    path = ROOT / "data" / "example_clean.fa"
    if not path.exists():
        subprocess.run(
            [sys.executable, str(ROOT / "data" / "make_example_assembly.py"),
             "--outdir", str(ROOT / "data")],
            check=True,
        )
    return path


@pytest.fixture
def validation_lengths():
    """Contig lengths from a real marine metagenome assembly.

    Used to check GenoQC's contiguity statistics against values computed
    independently in a separate pipeline. See tests/test_validation.py.
    """
    path = ROOT / "data" / "validation_contig_lengths.tsv"
    if not path.exists():
        pytest.skip("validation data not available")
    text = path.read_text(encoding="utf-8").split()
    return [int(value) for value in text[1:]]   # first token is the header
