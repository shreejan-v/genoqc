"""GenoQC - assembly quality control for genomes and MAGs.

GenoQC reads an assembly FASTA, computes contiguity, composition and
completeness-adjacent statistics, and flags the patterns that indicate a
problem - fragmentation, ambiguous-base load, and the compositional
heterogeneity that signals a contaminated metagenome-assembled genome.
"""

__version__ = "0.1.0"
__author__ = "Shreejan V"

from genoqc.fasta import Contig, iter_contigs

__all__ = ["Contig", "iter_contigs", "__version__"]
