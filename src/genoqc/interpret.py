"""Turn assembly statistics into judgements.

What counts as a good assembly depends entirely on what it is meant to be.
N50 of 50 kb is excellent for a metagenome-assembled genome and mediocre
for a cultured isolate; a 60 Mb assembly is normal for a fungus and
impossible for a bacterium.  So every threshold here is tied to a declared
``--mode``, and the default mode withholds judgement rather than guessing.

The checks that matter most for MAGs are compositional, not contiguity:
a bin can be beautifully contiguous and still contain two organisms.
GC spread and coverage spread are what expose that.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any, Literal

from genoqc.metrics import AssemblyStats

Level = Literal["ok", "info", "warn", "fail"]

# Contiguity expectations by assembly type: (poor below, good above), in bp.
#
#   isolate     A cultured organism sequenced on its own. Short-read
#               assemblies routinely reach 50-100 kb N50; long reads give
#               complete circular chromosomes.
#   mag         Recovered by binning a metagenome. Expectations are much
#               lower: the organism was never isolated, coverage is uneven,
#               and strain variation fragments the assembly.
#   metagenome  A whole assembly before binning. N50 of a few hundred bases
#               is normal and says nothing about quality, because the
#               statistic is averaging across every organism present.
MODE_CONTIGUITY: dict[str, tuple[int, int]] = {
    "isolate": (10_000, 50_000),
    "mag": (5_000, 20_000),
    "metagenome": (0, 0),
}

# Plausible assembly size, in bp, by mode. Used only to catch gross errors
# such as a bin that is clearly several genomes merged.
MODE_SIZE_RANGE: dict[str, tuple[int, int]] = {
    "isolate": (500_000, 15_000_000),
    "mag": (500_000, 15_000_000),
}

# Length-weighted GC standard deviation across contigs. A single bacterial
# genome is compositionally homogeneous; sustained deviation means more
# than one source.
GC_SPREAD_WARN = 0.05
GC_SPREAD_FAIL = 0.08

# Coefficient of variation of per-contig coverage. Contigs from one
# organism in one sample share a sequencing depth.
COVERAGE_CV_WARN = 0.50

# Ambiguous-base load above which gaps start to affect gene prediction.
N_FRACTION_WARN = 0.01

# Share of the assembly sitting in contigs under 1 kb. Such contigs rarely
# carry a complete gene and inflate contig counts.
SHORT_CONTIG_SHARE_WARN = 0.25


@dataclass
class Finding:
    """One judgement about the assembly."""

    level: Level
    metric: str
    value: float | None
    expected: str
    message: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def evaluate(stats: AssemblyStats, mode: str = "unknown") -> list[Finding]:
    """Produce findings ordered most severe first."""
    mode = mode.lower()
    findings: list[Finding] = []

    findings.extend(_check_contiguity(stats, mode))
    findings.extend(_check_size(stats, mode))
    findings.extend(_check_short_contigs(stats))
    findings.extend(_check_gc_spread(stats, mode))
    findings.extend(_check_coverage_spread(stats, mode))
    findings.extend(_check_ambiguous(stats))

    severity = {"fail": 0, "warn": 1, "info": 2, "ok": 3}
    findings.sort(key=lambda f: severity[f.level])
    return findings


def _check_contiguity(stats: AssemblyStats, mode: str) -> list[Finding]:
    n50 = stats.n50
    bounds = MODE_CONTIGUITY.get(mode)

    if mode == "metagenome":
        return [
            Finding(
                "info", "n50", float(n50), "not meaningful",
                f"N50 is {n50:,} bp. For an unbinned metagenome this statistic "
                "averages across every organism present and says little about "
                "quality; judge the recovered bins instead.",
            )
        ]

    if not bounds:
        return [
            Finding(
                "info", "n50", float(n50), "mode-dependent",
                f"N50 is {n50:,} bp over {stats.n_contigs:,} contigs (auN "
                f"{stats.aun:,.0f} bp). Re-run with --mode isolate or --mode mag "
                "to have this compared against an expected range.",
            )
        ]

    poor, good = bounds
    if n50 >= good:
        return [
            Finding(
                "ok", "n50", float(n50), f">= {good:,} bp ({mode})",
                f"N50 is {n50:,} bp across {stats.n_contigs:,} contigs, which is "
                f"good contiguity for a {mode}.",
            )
        ]
    if n50 >= poor:
        return [
            Finding(
                "info", "n50", float(n50), f">= {good:,} bp ({mode})",
                f"N50 is {n50:,} bp, workable for a {mode} but short of the "
                f"{good:,} bp that indicates a well-assembled one. Genes spanning "
                "contig boundaries will be truncated.",
            )
        ]
    return [
        Finding(
            "warn", "n50", float(n50), f">= {poor:,} bp ({mode})",
            f"N50 is only {n50:,} bp across {stats.n_contigs:,} contigs. An "
            "assembly this fragmented will lose operon structure and produce "
            "many partial gene calls; treat downstream annotation with caution.",
        )
    ]


def _check_size(stats: AssemblyStats, mode: str) -> list[Finding]:
    bounds = MODE_SIZE_RANGE.get(mode)
    total = stats.total_length
    if not bounds:
        return []
    low, high = bounds
    if total < low:
        return [
            Finding(
                "warn", "total_length", float(total), f"{low:,}-{high:,} bp",
                f"The assembly is {total / 1e6:.2f} Mb, below the {low / 1e6:.1f} Mb "
                "floor for a free-living bacterium or archaeon. This is expected for "
                "a symbiont with a reduced genome, but otherwise suggests the bin is "
                "substantially incomplete.",
            )
        ]
    if total > high:
        return [
            Finding(
                "warn", "total_length", float(total), f"{low:,}-{high:,} bp",
                f"The assembly is {total / 1e6:.2f} Mb, above the {high / 1e6:.0f} Mb "
                "ceiling for a typical prokaryote. For a MAG the usual cause is two "
                "or more organisms binned together.",
            )
        ]
    return [
        Finding(
            "ok", "total_length", float(total), f"{low:,}-{high:,} bp",
            f"The assembly is {total / 1e6:.2f} Mb, a plausible prokaryotic genome size.",
        )
    ]


def _check_short_contigs(stats: AssemblyStats) -> list[Finding]:
    total = stats.total_length
    if not total:
        return []
    long_enough = sum(length for length in stats.lengths if length >= 1_000)
    share_short = 1 - (long_enough / total)
    if share_short > SHORT_CONTIG_SHARE_WARN:
        return [
            Finding(
                "warn", "short_contig_share", share_short,
                f"< {SHORT_CONTIG_SHARE_WARN:.0%}",
                f"{share_short:.1%} of the assembly sits in contigs under 1 kb, which "
                "rarely carry a complete gene. Filtering them would give a cleaner "
                "assembly, though note that doing so raises N50 without improving "
                "the assembly itself.",
            )
        ]
    return [
        Finding(
            "ok", "short_contig_share", share_short, f"< {SHORT_CONTIG_SHARE_WARN:.0%}",
            f"{share_short:.1%} of the assembly is in contigs under 1 kb.",
        )
    ]


def _check_gc_spread(stats: AssemblyStats, mode: str) -> list[Finding]:
    spread = stats.gc_stdev
    gc = stats.gc_fraction
    if spread is None or gc is None:
        return []

    context = (
        f"Assembly GC is {gc:.1%} with a length-weighted per-contig spread of "
        f"{spread:.3f}."
    )
    # For an unbinned metagenome, wide GC spread is the expected state.
    if mode == "metagenome":
        return [
            Finding(
                "info", "gc_stdev", spread, "not meaningful",
                f"{context} Wide compositional spread is expected in an unbinned "
                "metagenome, which contains many organisms by definition.",
            )
        ]

    if spread >= GC_SPREAD_FAIL:
        return [
            Finding(
                "fail", "gc_stdev", spread, f"< {GC_SPREAD_WARN}",
                f"{context} GC content is a stable species-level property, so spread "
                "this wide is strong evidence that more than one organism is present. "
                "Check the bin against CheckM2 contamination and consider re-binning.",
            )
        ]
    if spread >= GC_SPREAD_WARN:
        return [
            Finding(
                "warn", "gc_stdev", spread, f"< {GC_SPREAD_WARN}",
                f"{context} This is wider than a single genome usually shows. It can "
                "reflect genuine within-genome variation such as recently acquired "
                "genomic islands or prophage, but contamination should be excluded "
                "first.",
            )
        ]
    return [
        Finding(
            "ok", "gc_stdev", spread, f"< {GC_SPREAD_WARN}",
            f"{context} That is tight enough to be consistent with a single organism.",
        )
    ]


def _check_coverage_spread(stats: AssemblyStats, mode: str) -> list[Finding]:
    if not stats.has_coverage:
        return [
            Finding(
                "info", "coverage", None, "header-encoded",
                "No per-contig coverage was found in the FASTA headers, so coverage "
                "homogeneity could not be assessed. MEGAHIT ('multi=') and SPAdes "
                "('_cov_') both encode it; assemblies renamed by downstream tools "
                "often lose it.",
            )
        ]

    cv = stats.coverage_cv
    mean = stats.mean_coverage
    if cv is None or mean is None:
        return []

    context = f"Mean coverage is {mean:.1f}x with a coefficient of variation of {cv:.2f}."
    if mode == "metagenome":
        return [Finding("info", "coverage_cv", cv, "not meaningful",
                        f"{context} Coverage varies with organism abundance across an "
                        "unbinned metagenome, so spread is expected here.")]

    if cv >= COVERAGE_CV_WARN:
        return [
            Finding(
                "warn", "coverage_cv", cv, f"< {COVERAGE_CV_WARN}",
                f"{context} Contigs from one organism in one sample should share a "
                "depth, because they came from the same number of cells. Spread this "
                "wide suggests the bin draws on populations at different abundances. "
                "Multi-copy elements such as plasmids and rRNA operons produce the "
                "same pattern at a much smaller scale.",
            )
        ]
    if mean < 10:
        return [
            Finding(
                "info", "coverage", mean, ">= 10x",
                f"{context} Coverage is consistent, but below about 10x the consensus "
                "sequence itself carries residual error.",
            )
        ]
    return [
        Finding(
            "ok", "coverage_cv", cv, f"< {COVERAGE_CV_WARN}",
            f"{context} Consistent depth across contigs is what a single-organism "
            "bin should look like.",
        )
    ]


def _check_ambiguous(stats: AssemblyStats) -> list[Finding]:
    fraction = stats.n_fraction
    if fraction > N_FRACTION_WARN:
        return [
            Finding(
                "warn", "n_fraction", fraction, f"< {N_FRACTION_WARN:.0%}",
                f"{fraction:.2%} of the assembly is N ({stats.n_bases:,} bases in "
                f"{stats.gap_count:,} gaps). Gene prediction will break across these, "
                "and they inflate the apparent assembly size.",
            )
        ]
    if stats.ambiguous_bases:
        return [
            Finding(
                "info", "ambiguous_bases", float(stats.ambiguous_bases), "0",
                f"{stats.ambiguous_bases:,} IUPAC ambiguity codes other than N are "
                "present. Some downstream tools treat these as mismatches.",
            )
        ]
    return [
        Finding(
            "ok", "n_fraction", fraction, f"< {N_FRACTION_WARN:.0%}",
            f"Ambiguous bases make up {fraction:.3%} of the assembly.",
        )
    ]


def overall_verdict(findings: list[Finding]) -> tuple[Level, str]:
    """Collapse findings into one headline status."""
    if any(f.level == "fail" for f in findings):
        return "fail", "Serious problems detected; this assembly needs attention before use."
    warnings = [f for f in findings if f.level == "warn"]
    if warnings:
        plural = "s" if len(warnings) > 1 else ""
        return "warn", f"{len(warnings)} issue{plural} worth reviewing before downstream analysis."
    return "ok", "No quality problems detected in the checks performed."
