"""Write results as TSV tables, a JSON summary and a self-contained HTML report.

The JSON envelope is identical in shape to the other tools in this suite -
tool, version, generated, input, options, verdict, metrics, findings,
tables, figures, environment - so a downstream reporting step can consume
several tools' output without special-casing each one.
"""

from __future__ import annotations

import base64
import csv
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from jinja2 import Environment

from genoqc import __version__
from genoqc.interpret import Finding, overall_verdict
from genoqc.metrics import AssemblyStats
from genoqc.style import LEVEL_COLOURS


def _write_tsv(path: Path, header: list[str], rows: list[list[Any]]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    return str(path)


def _round(value: Any, places: int = 4) -> Any:
    return round(value, places) if isinstance(value, float) else value


def write_tables(stats: AssemblyStats, outdir: Path) -> dict[str, str]:
    tables: dict[str, str] = {}

    tables["summary"] = _write_tsv(
        outdir / "summary.tsv", ["metric", "value"],
        [
            ["n_contigs", stats.n_contigs],
            ["total_length_bp", stats.total_length],
            ["largest_contig_bp", stats.largest],
            ["smallest_contig_bp", stats.smallest],
            ["mean_contig_bp", _round(stats.mean_length, 1)],
            ["median_contig_bp", _round(stats.median_length, 1)],
            ["n50_bp", stats.n50],
            ["l50", stats.l50],
            ["n90_bp", stats.n90],
            ["l90", stats.l90],
            ["aun_bp", _round(stats.aun, 1)],
            ["ng50_bp", stats.ng50 if stats.ng50 is not None else ""],
            ["gc_fraction", _round(stats.gc_fraction)],
            ["gc_stdev_weighted", _round(stats.gc_stdev)],
            ["n_bases", stats.n_bases],
            ["n_fraction", _round(stats.n_fraction, 6)],
            ["gap_count", stats.gap_count],
            ["ambiguous_bases", stats.ambiguous_bases],
            ["mean_coverage", _round(stats.mean_coverage, 2) if stats.has_coverage else ""],
            ["coverage_cv", _round(stats.coverage_cv) if stats.has_coverage else ""],
        ],
    )

    tables["contigs"] = _write_tsv(
        outdir / "contigs.tsv",
        ["contig", "length_bp", "gc_fraction", "n_bases", "gaps", "coverage"],
        [
            [c.name, c.length, _round(c.gc_fraction), c.n_bases, c.gap_count,
             _round(c.coverage, 3) if c.coverage is not None else ""]
            for c in sorted(stats.contigs, key=lambda c: -c.length)
        ],
    )

    tables["nx_curve"] = _write_tsv(
        outdir / "nx_curve.tsv", ["x_percent", "nx_bp"],
        [[x, value] for x, value in stats.nx_curve()],
    )

    tables["size_breakdown"] = _write_tsv(
        outdir / "size_breakdown.tsv",
        ["min_length_bp", "contigs", "total_length_bp", "share_of_assembly"],
        [
            [threshold, count, length,
             _round(length / stats.total_length) if stats.total_length else 0]
            for threshold, count, length in stats.size_breakdown()
        ],
    )
    return tables


def build_summary(
    stats: AssemblyStats, findings: list[Finding], fasta_path: str, mode: str,
    tables: dict[str, str], figures: dict[str, list[str]], options: dict[str, Any],
) -> dict[str, Any]:
    level, headline = overall_verdict(findings)
    return {
        "tool": "genoqc",
        "version": __version__,
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "input": {
            "path": str(Path(fasta_path).resolve()),
            "filename": Path(fasta_path).name,
            "mode": mode,
        },
        "options": options,
        "verdict": {"level": level, "message": headline},
        "metrics": {
            "n_contigs": stats.n_contigs,
            "total_length": stats.total_length,
            "largest_contig": stats.largest,
            "smallest_contig": stats.smallest,
            "mean_contig": stats.mean_length,
            "median_contig": stats.median_length,
            "n50": stats.n50, "l50": stats.l50,
            "n90": stats.n90, "l90": stats.l90,
            "aun": stats.aun,
            "ng50": stats.ng50,
            "gc_fraction": stats.gc_fraction,
            "gc_stdev": stats.gc_stdev,
            "n_bases": stats.n_bases,
            "n_fraction": stats.n_fraction,
            "gap_count": stats.gap_count,
            "ambiguous_bases": stats.ambiguous_bases,
            "mean_coverage": stats.mean_coverage,
            "coverage_cv": stats.coverage_cv,
            "nx_curve": stats.nx_curve(),
            "size_breakdown": stats.size_breakdown(),
        },
        "findings": [f.to_dict() for f in findings],
        "tables": tables,
        "figures": figures,
        "environment": {"python": sys.version.split()[0], "platform": platform.platform()},
    }


def write_summary_json(summary: dict[str, Any], outdir: Path) -> str:
    path = outdir / "summary.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, default=str)
    return str(path)


_HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>GenoQC report - {{ summary.input.filename }}</title>
<style>
  :root { --ink:#1f2328; --muted:#6b7177; --rule:#e3e6e8; }
  * { box-sizing:border-box; }
  body { margin:0; padding:2.2rem 1.5rem 4rem; background:#fff; color:var(--ink);
         font:14px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; }
  .wrap { max-width:960px; margin:0 auto; }
  h1 { font-size:1.5rem; margin:0 0 .2rem; font-weight:650; letter-spacing:-.01em; }
  h2 { font-size:1.05rem; margin:2.4rem 0 .8rem; font-weight:600;
       padding-bottom:.4rem; border-bottom:1px solid var(--rule); }
  .sub { color:var(--muted); font-size:.86rem; margin-bottom:1.6rem; }
  .verdict { padding:.85rem 1.1rem; border-radius:6px; border-left:4px solid;
             background:#f7f8f9; margin:1.2rem 0 .4rem; font-weight:550; }
  .cards { display:grid; grid-template-columns:repeat(auto-fit,minmax(150px,1fr)); gap:.7rem; margin:1.2rem 0; }
  .card { border:1px solid var(--rule); border-radius:6px; padding:.75rem .9rem; }
  .card .label { font-size:.72rem; text-transform:uppercase; letter-spacing:.05em; color:var(--muted); }
  .card .value { font-size:1.3rem; font-weight:600; margin-top:.15rem; font-variant-numeric:tabular-nums; }
  table { border-collapse:collapse; width:100%; font-size:.85rem; margin:.6rem 0 1rem; }
  th,td { text-align:left; padding:.42rem .6rem; border-bottom:1px solid var(--rule); }
  th { font-weight:600; color:var(--muted); font-size:.75rem; text-transform:uppercase; letter-spacing:.04em; }
  td.num { text-align:right; font-variant-numeric:tabular-nums; }
  .finding { display:flex; gap:.8rem; padding:.6rem 0; border-bottom:1px solid var(--rule); }
  .badge { flex:0 0 auto; font-size:.68rem; font-weight:700; text-transform:uppercase;
           letter-spacing:.05em; padding:.18rem .45rem; border-radius:3px; color:#fff; height:fit-content; }
  .finding .metric { font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:.8rem; color:var(--muted); }
  figure { margin:1.4rem 0; }
  figure img { max-width:100%; border:1px solid var(--rule); border-radius:4px; }
  figcaption { color:var(--muted); font-size:.8rem; margin-top:.4rem; }
  footer { margin-top:3rem; padding-top:1rem; border-top:1px solid var(--rule);
           color:var(--muted); font-size:.78rem; }
  code { font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:.82em;
         background:#f2f4f5; padding:.1rem .3rem; border-radius:3px; }
</style>
</head>
<body><div class="wrap">

<h1>Assembly quality report</h1>
<div class="sub">
  <code>{{ summary.input.filename }}</code> &middot;
  mode: {{ summary.input.mode }} &middot;
  {{ summary.metrics.n_contigs | fmt }} contigs &middot;
  generated {{ summary.generated }}
</div>

<div class="verdict" style="border-left-color:{{ verdict_colour }}">
  {{ summary.verdict.message }}
</div>

<div class="cards">
  {% for label, value in headline_cards %}
  <div class="card"><div class="label">{{ label }}</div><div class="value">{{ value }}</div></div>
  {% endfor %}
</div>

<h2>Findings</h2>
{% for f in summary.findings %}
<div class="finding">
  <span class="badge" style="background:{{ level_colours[f.level] }}">{{ f.level }}</span>
  <div>
    <div>{{ f.message }}</div>
    <div class="metric">{{ f.metric }}{% if f.expected not in ('n/a','') %} &middot; expected {{ f.expected }}{% endif %}</div>
  </div>
</div>
{% endfor %}

<h2>Assembly retained by minimum contig length</h2>
<table>
  <tr><th>Minimum length</th><th>Contigs</th><th>Length (bp)</th><th>Share</th></tr>
  {% for threshold, count, length, share in size_rows %}
  <tr><td>&ge; {{ threshold | fmt }} bp</td><td class="num">{{ count | fmt }}</td>
      <td class="num">{{ length | fmt }}</td><td class="num">{{ share }}</td></tr>
  {% endfor %}
</table>

<h2>Longest contigs</h2>
<table>
  <tr><th>Contig</th><th>Length (bp)</th><th>GC</th><th>Coverage</th></tr>
  {% for name, length, gc, coverage in top_contigs %}
  <tr><td><code>{{ name }}</code></td><td class="num">{{ length | fmt }}</td>
      <td class="num">{{ gc }}</td><td class="num">{{ coverage }}</td></tr>
  {% endfor %}
</table>

<h2>Figures</h2>
{% for name, data_uri, caption in embedded_figures %}
<figure><img src="{{ data_uri }}" alt="{{ name }}"><figcaption>{{ caption }}</figcaption></figure>
{% endfor %}

<footer>
  Generated by GenoQC {{ summary.version }} on Python {{ summary.environment.python }}
  ({{ summary.environment.platform }}).<br>
  Source assembly: <code>{{ summary.input.path }}</code><br>
  Options: {{ summary.options }}<br>
  Thresholds are rules of thumb for prokaryotic assemblies and should not be
  applied uncritically to eukaryotes or to viral genomes.
</footer>

</div></body></html>
"""

FIGURE_CAPTIONS = {
    "cumulative_length": "Cumulative assembly length against contig rank. This is what N50 "
                         "compresses into a single number: how quickly the assembly "
                         "accumulates, and whether a long tail of short contigs carries it.",
    "nx_curve": "The full Nx curve, of which N50 is one point. auN is the area beneath it "
                "and responds to every contig rather than only the one straddling 50%.",
    "length_distribution": "Contig lengths on a log scale. The marked 1 kb line is roughly "
                           "the minimum for a contig to carry a complete gene.",
    "gc_distribution": "Per-contig GC weighted by contig length, so the histogram reflects "
                       "the bulk of the assembly rather than its noisiest short contigs.",
    "gc_coverage": "GC against coverage, point area proportional to contig length. Contigs "
                   "from one organism form a single cloud; two clouds means two organisms.",
    "size_breakdown": "How much of the assembly survives each minimum-contig-length filter.",
}


def _data_uri(path: Path) -> str:
    return "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode("ascii")


def write_html(summary: dict[str, Any], stats: AssemblyStats,
               figures: dict[str, list[str]], outdir: Path) -> str:
    metrics = summary["metrics"]

    def fmt(value: Any) -> str:
        if value is None:
            return "n/a"
        return f"{value:,.0f}" if isinstance(value, (int, float)) else str(value)

    def dec(value: Any, places: int = 2) -> str:
        return "n/a" if value is None else f"{value:.{places}f}"

    def pct(value: Any) -> str:
        return "n/a" if value is None else f"{value:.1%}"

    environment = Environment(autoescape=True)
    environment.filters.update({"fmt": fmt, "dec": dec, "pct": pct})
    template = environment.from_string(_HTML_TEMPLATE)

    total = metrics["total_length"] or 1
    size_rows = [(t, c, l, f"{l / total:.1%}") for t, c, l in metrics["size_breakdown"]]

    top_contigs = [
        (c.name, c.length, pct(c.gc_fraction),
         dec(c.coverage, 1) if c.coverage is not None else "n/a")
        for c in sorted(stats.contigs, key=lambda c: -c.length)[:10]
    ]

    headline_cards = [
        ("Contigs", fmt(metrics["n_contigs"])),
        ("Total length", f"{metrics['total_length'] / 1e6:.2f} Mb"),
        ("N50", f"{metrics['n50']:,} bp"),
        ("L50", fmt(metrics["l50"])),
        ("auN", f"{metrics['aun']:,.0f} bp"),
        ("GC", pct(metrics["gc_fraction"])),
    ]
    if metrics.get("mean_coverage"):
        headline_cards.append(("Mean coverage", f"{metrics['mean_coverage']:.1f}x"))

    embedded = []
    for name, paths in figures.items():
        png = next((Path(p) for p in paths if p.endswith(".png")), None)
        if png and png.exists():
            embedded.append((name, _data_uri(png), FIGURE_CAPTIONS.get(name, "")))

    html = template.render(
        summary=summary,
        verdict_colour=LEVEL_COLOURS.get(summary["verdict"]["level"], "#888"),
        level_colours=LEVEL_COLOURS,
        size_rows=size_rows, top_contigs=top_contigs,
        headline_cards=headline_cards, embedded_figures=embedded,
    )
    path = outdir / "report.html"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(html, encoding="utf-8")
    return str(path)
