# Engine verification

The package includes the source for placement, consensus, anchored local
assembly and refinement. The packaged
[engine manifest](../src/cirr_refine/engine_provenance.json) records source
identifiers and 38 executable-symbol fingerprints. The CLI is an adapter over
this computational engine.

From the source distribution, check the recorded fingerprints with:

```bash
python tools/check_engine.py
```

The normalization changes method identifiers and imports and ignores
comments/docstrings. Matching fingerprints establish source identity for the
mapped symbols; they do not constitute independent biological validation.

The CLI defaults to non-recursive CIRR-Hybrid: read threshold 0.5, consensus
support weight 0.1, contig threshold 0.25, joint anchor/gap minimum 300 bp,
boundary flank 150 bp, minimum overlap 20 bp and at most six iterations.
`--no-hybrid` selects CIRR; `--recursive` enables recursive placement.

The regression suite compares both API and installed CLI results with 26
synthetic golden cases, including each intermediate sequence and iteration
field. Cases cover substitutions, indels, ties, no placement, mixed strands,
recursive placement and Hybrid boundary recruitment. Input/output tests also
exercise FASTA/FASTQ, gzip, configuration paths, output protection and
FASTA/TSV/JSON reports.

The package implements strand-aware refinement. The original forward-read
benchmark used a separate frozen implementation. Synthetic regression checks
do not establish universal equivalence to every experimental snapshot, nor
replace the article's experimental evaluation. Consult the article and its
journal supplementary material for scientific settings and results.
