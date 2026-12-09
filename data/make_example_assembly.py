"""Generate the synthetic example assemblies shipped with GenoQC.

Two files are produced so that both outcomes of the contamination check can
be demonstrated:

  example_clean.fa          one simulated organism - tight GC, uniform coverage
  example_contaminated.fa   two organisms at different GC and abundance

Neither is real sequence data. Bases are drawn independently at a fixed GC
probability, which produces no genes, no codon structure and no repeats.
These files exist to exercise and demonstrate GenoQC's statistics; they are
useless for anything biological and must not be used to benchmark an
assembler or a binner.

Run:  python data/make_example_assembly.py --outdir data
"""

from __future__ import annotations

import argparse
import random
from pathlib import Path

SEED = 20261209


def _sequence(rng: random.Random, length: int, gc: float) -> str:
    """Random bases at the requested GC probability."""
    out = []
    for _ in range(length):
        if rng.random() < gc:
            out.append(rng.choice("GC"))
        else:
            out.append(rng.choice("AT"))
    return "".join(out)


def _write_organism(
    handle, rng: random.Random, prefix: str, n_contigs: int,
    mean_length: int, gc: float, coverage: float, gc_jitter: float = 0.012,
) -> None:
    """Write one organism's contigs in MEGAHIT header style.

    Contig lengths are drawn log-normally, which gives the characteristic
    long-tailed distribution real assemblies show: many short contigs and a
    few long ones.
    """
    for index in range(n_contigs):
        length = max(300, int(rng.lognormvariate(
            mu=__import__("math").log(mean_length), sigma=0.9)))
        contig_gc = min(0.75, max(0.25, rng.gauss(gc, gc_jitter)))
        # Per-contig coverage varies a little around the organism's depth,
        # as it does in real data from uneven sequencing.
        contig_coverage = max(1.0, rng.gauss(coverage, coverage * 0.08))
        sequence = _sequence(rng, length, contig_gc)

        handle.write(
            f">{prefix}_{index} flag=1 multi={contig_coverage:.4f} len={length}\n"
        )
        for start in range(0, len(sequence), 70):
            handle.write(sequence[start:start + 70] + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", default="data")
    args = parser.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # A clean bin: one organism, ~3.0 Mb, 48% GC, even 25x coverage.
    rng = random.Random(SEED)
    with open(outdir / "example_clean.fa", "w", encoding="utf-8") as handle:
        _write_organism(handle, rng, "k141", n_contigs=120,
                        mean_length=18_000, gc=0.48, coverage=25.0)

    # A contaminated bin: the same organism plus a second at 65% GC and a
    # quarter of the depth. Both GC spread and coverage CV should rise.
    rng = random.Random(SEED + 1)
    with open(outdir / "example_contaminated.fa", "w", encoding="utf-8") as handle:
        _write_organism(handle, rng, "k141", n_contigs=100,
                        mean_length=18_000, gc=0.48, coverage=25.0)
        _write_organism(handle, rng, "k141_b", n_contigs=60,
                        mean_length=9_000, gc=0.65, coverage=6.0)


if __name__ == "__main__":
    main()
