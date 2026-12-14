# GenoQC

**Assembly quality control for genomes and metagenome-assembled genomes.**

GenoQC reads an assembly FASTA, computes contiguity and composition
statistics, and explains what they mean for the kind of assembly you say it
is — because the same N50 is excellent for a MAG and mediocre for a cultured
isolate.

```
  Contigs                      120
  Total length           3,052,946 bp
  Largest contig           211,160 bp
  N50                       34,545 bp
  L50                           26
  auN                       50,564 bp
  GC                       47.93%
  GC spread (SD)            0.0129
  Mean coverage              25.1x
  Coverage CV                 0.08

  OK  No quality problems detected in the checks performed.
```

(`data/example_clean.fa`, the synthetic example.) The same assembly with a
second organism mixed in:

```
  WARN  1 issue worth reviewing before downstream analysis.

  [warn] Assembly GC is 52.2% with a length-weighted per-contig spread of
         0.073. This is wider than a single genome usually shows. It can
         reflect genuine within-genome variation such as recently acquired
         genomic islands or prophage, but contamination should be excluded
         first.
```

---

## Why this exists

QUAST already computes N50, and computes it faster. Two things motivated
writing this anyway.

**N50 is a bad summary on its own, and it is trivially gamed.** Discarding
short contigs raises N50 without changing a single base of the assembly. So
GenoQC reports the whole Nx curve and **auN** — the area under it, equal to
the length-weighted mean contig length, `sum(L²)/sum(L)`. auN responds to
every contig rather than to whichever one happens to straddle the 50 % mark,
which makes it both more stable and much harder to inflate.

**For a metagenome-assembled genome, contiguity is the less important
question.** A bin can be beautifully contiguous and still contain two
organisms. What exposes that is composition:

- **GC spread.** GC content is a stable species-level property. A single
  bacterial genome shows a length-weighted per-contig standard deviation
  under about 0.03. Sustained spread beyond that means more than one source.
- **Coverage spread.** Contigs from one organism in one sample share a
  sequencing depth, because they came from the same number of cells. A high
  coefficient of variation means the bin draws on populations at different
  abundances.

Plotted against each other, these give the standard contamination diagnostic:
one organism forms a single cloud, two organisms form two.

GenoQC extracts per-contig coverage straight from assembler headers —
MEGAHIT's `multi=`, SPAdes' `_cov_` — so this needs no mapping step.

---

## Validation

Contiguity statistics are checked in CI against a real marine metagenome
assembly of **113,470 contigs**, using values computed by a separate pipeline
before GenoQC existed:

| Statistic | Independently computed | GenoQC |
|---|---|---|
| Contigs | 113,470 | 113,470 ✓ |
| Total length | 65,416,277 bp | 65,416,277 ✓ |
| Largest contig | 222,932 bp | 222,932 ✓ |
| N50 | 557 bp | 557 ✓ |
| L50 | 28,433 | 28,433 ✓ |

Source data: [`results/assembly_recomputed.tsv`](https://github.com/shreejan-v/Genome-Resolved-Metagenomics)
and the contig lengths it was derived from, included here as
`data/validation_contig_lengths.tsv`. See `tests/test_validation.py`.

An N50 of 557 bp also illustrates the point about mode: that is a perfectly
normal figure for an unbinned metagenome, where the statistic is averaging
across every organism present, and GenoQC says so rather than flagging it.

---

## Installation

Python 3.10 or newer. No Biopython, no compiler, no conda channel.
Tested on Linux, Windows and macOS against 3.10 and 3.12 in CI.

```bash
git clone https://github.com/shreejan-v/genoqc.git
cd genoqc
pip install -e .
```

---

## Quick start

```bash
# A metagenome-assembled genome
genoqc --fasta bin.3.fa --out results/ --mode mag

# A cultured isolate, with NG50 against a known genome size
genoqc --fasta isolate.fna --out results/ --mode isolate --expected-size 4.6Mb

# A whole metagenome before binning
genoqc --fasta final.contigs.fa --out results/ --mode metagenome
```

Generate the example assemblies and try it:

```bash
python data/make_example_assembly.py --outdir data
genoqc --fasta data/example_clean.fa --out results/ --mode mag
genoqc --fasta data/example_contaminated.fa --out results/ --mode mag
```

### Options

| Flag | Default | Purpose |
|---|---|---|
| `--fasta FILE` | required | Assembly FASTA, plain or gzip. Compression detected by magic number, not extension. |
| `--out DIR` | `genoqc_results` | Output directory. |
| `--mode` | `unknown` | `isolate`, `mag`, `metagenome` or `unknown`. Sets expected ranges; `unknown` reports without judging. |
| `--expected-size` | off | Known genome size (`4.6Mb`, `850kb`, `4600000`), enabling NG50. |
| `--min-length BP` | `0` | Ignore shorter contigs. Note this raises N50 without improving the assembly. |
| `--formats` | `png,pdf` | Any of `png`, `pdf`, `svg`. |
| `--no-figures` / `--no-html` | off | Skip figures or the HTML report. |
| `--quiet` | off | Suppress console output. |

Exit codes: `0` success (warnings included), `1` the assembly looks unusable,
`2` the tool could not run.

---

## Metrics computed

| Metric | What it is | Why it matters |
|---|---|---|
| **N50 / L50** | Length at which contigs ≥ that length cover half the assembly, and how many that took | The conventional contiguity summary — reported, but not trusted alone. |
| **N90 / L90** | The same at 90 % | Exposes the long tail that N50 hides. |
| **auN** | Area under the Nx curve, `sum(L²)/sum(L)` | Length-weighted mean contig length. Responds to every contig, so it cannot be inflated by discarding short ones. |
| **NG50** | N50 against an expected genome size | Comparable between assemblies of the same organism; plain N50 is not. |
| **GC fraction** | Over resolved bases only | Dividing by total length would make a gappy contig look GC-poor, which is a different problem. |
| **GC spread** | Length-weighted SD of per-contig GC | The primary contamination signal for a MAG. Weighted because a 200 bp outlier is noise and a 200 kb one is a second organism. |
| **Coverage / CV** | From assembler headers, length-weighted | Contigs from one organism share a depth. High CV means mixed abundances. |
| **Ambiguous bases** | N count, gap runs, longest gap | Gaps break gene prediction and inflate apparent assembly size. IUPAC codes other than N are counted separately. |
| **Size breakdown** | Contigs and length retained at ≥1/5/10/50/100 kb | Shows how much of the assembly is in pieces large enough to carry genes. |

### Interpretation thresholds

| Mode | N50 poor below | N50 good above | Plausible size |
|---|---|---|---|
| `isolate` | 10 kb | 50 kb | 0.5 – 15 Mb |
| `mag` | 5 kb | 20 kb | 0.5 – 15 Mb |
| `metagenome` | *not judged* | *not judged* | *not judged* |
| `unknown` | *not judged* | *not judged* | *not judged* |

Composition thresholds apply in `isolate` and `mag` mode: GC spread warns at
0.05 and fails at 0.08; coverage CV warns at 0.50; ambiguous bases warn above
1 %; and a warning is raised when more than 25 % of the assembly sits in
contigs under 1 kb.

These are rules of thumb for **prokaryotic** assemblies. They do not transfer
to eukaryotes, where 60 Mb is unremarkable and repeat content dominates
fragmentation, nor to viral genomes.

---

## Output

```
results/
├── summary.json          machine-readable, shared envelope across the suite
├── summary.tsv           headline metrics
├── contigs.tsv           per-contig length, GC, gaps, coverage
├── nx_curve.tsv          the full Nx curve
├── size_breakdown.tsv    assembly retained at each length threshold
├── report.html           self-contained, figures embedded as base64
└── figures/
    ├── cumulative_length.{png,pdf}
    ├── nx_curve.{png,pdf}
    ├── length_distribution.{png,pdf}
    ├── gc_distribution.{png,pdf}
    ├── gc_coverage.{png,pdf}
    └── size_breakdown.{png,pdf}
```

---

## Design notes

**Sequences are never retained.** Each contig is reduced to counts as its
lines are read, so memory scales with the number of contigs rather than with
assembly size. A 65 Mb metagenome assembly across 113,470 contigs is parsed
without difficulty.

**Gap runs are tracked across line boundaries.** A run of Ns split by FASTA
line wrapping is one gap, not two. This is the kind of detail that is easy to
get wrong and is covered by a test.

**GC is computed over resolved bases**, excluding N. A contig that is half
gaps should not also appear to be GC-poor.

**Spread statistics are length-weighted** throughout, for the reason given
above.

**Empty figures are never drawn.** A plotting function with nothing to show
returns nothing; a blank axis in a report reads as a result.

---

## Known limitations

1. **No reference comparison.** GenoQC describes an assembly on its own terms.
   It does not align to a reference, so it reports nothing about misassembly,
   structural error or relocation. QUAST with `-R` does that.
2. **No completeness or contamination estimate.** Marker-gene approaches —
   CheckM2, BUSCO — answer a different question and answer it better. GenoQC's
   GC and coverage checks are a cheap, orthogonal signal, not a replacement.
   A bin can pass every check here and still be 60 % complete.
3. **Thresholds are prokaryote-oriented** and have no validity for eukaryotic
   or viral assemblies.
4. **Coverage must be in the headers.** MEGAHIT and SPAdes put it there;
   assemblies renamed by downstream tools usually lose it. There is no mapping
   step, so no coverage means no coverage check.
5. **GC spread detects compositionally distinct contamination only.** Two
   closely related strains at similar GC and similar abundance will not be
   separated by any statistic here.
6. **No per-contig taxonomy.** Identifying *which* contigs are foreign needs a
   classifier such as Kraken2 or MMseqs2.
7. **Nx boundary convention.** The statistic is the length of the first contig
   at which the cumulative sum reaches the target. Tools differ at this
   boundary, so N50 can disagree with another program by a base or two.
8. **Example assemblies are synthetic.** `data/example_*.fa` are random bases
   at a fixed GC probability — no genes, no codon structure, no repeats. They
   demonstrate and test GenoQC and are useless for anything biological.

---

## Testing

```bash
pip install pytest
PYTHONPATH=src python -m pytest -q
```

63 tests. Two things anchor the suite: a five-contig assembly whose every
statistic is worked out by hand in `tests/conftest.py` (N50 = 80, L50 = 3,
auN = 82.5), and the 113,470-contig validation described above.

---

## Roadmap

- Tetranucleotide-frequency clustering, which separates contaminants that GC
  alone cannot
- Optional coverage from a BAM where headers carry none
- Multi-assembly comparison mode, for ranking bins from one binning run
- Per-contig outlier flagging, so suspect contigs can be listed by name

---

## License

MIT. See [LICENSE](LICENSE).

Author: **Shreejan V** — B.Tech Biotechnology, SRM Institute of Science and
Technology.
