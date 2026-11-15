"""CIRR-Hybrid: sample-specific reference sequence estimation from
low-depth short reads, for cases where the closest available reference is
still meaningfully divergent from the sample.

Public API:
    read_fasta, write_fasta, read_reads   -- I/O
    resolve_reference                      -- accession-or-path -> local FASTA path
    run_cirr                               -- plain / recursive CIRR
    run_cirr_hybrid_loop                   -- CIRR + local de novo gap-filling
"""

from .estep import run_cirr
from .hybrid import run_cirr_hybrid_loop
from .ncbi import resolve_reference
from .seqio import read_fasta, read_reads, write_fasta

__version__ = "0.5.4"

__all__ = [
    "__version__",
    "read_fasta",
    "write_fasta",
    "read_reads",
    "resolve_reference",
    "run_cirr",
    "run_cirr_hybrid_loop",
]
