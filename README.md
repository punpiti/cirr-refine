# CIRR: low-depth reference-sequence refinement

`cirr-refine` estimates a sample-specific reference sequence from short reads
and a supplied starting reference. It is intended for low-depth mitochondrial
sequence refinement, including cases where the available reference comes from
a related species. The research evaluation is mitochondrial; broader genome
performance has not been established.

The Python package provides three configurations:

- **CIRR** places reads against the current reference and updates a combined
  alignment consensus over successive iterations.
- **CIRR-recursive** also realigns sufficiently long clipped read fragments.
- **CIRR-Hybrid** adds overlap assembly and contig admission to help refine
  divergent regions that ordinary read placement leaves uncovered.

Source version: **0.5.1**. This version packages the hash-pinned research
engine used for the accepted strand-aware experiments, with CIRR names,
deterministic consensus ties and strand-aware Hybrid assembly. See [CHANGELOG.md](CHANGELOG.md) for changes from the archived
implementation.

## Installation

Python 3.10 or newer is required. Install from the current source branch:

```bash
python -m pip install git+https://github.com/punpiti/cirr-refine.git
cirr-refine --version
```

Dependencies are NumPy, parasail and requests. The command is `cirr-refine`,
and the importable Python module is `cirr_refine`. Module execution is also
available as `python -m cirr_refine`.

## Quick start

```bash
# Refine from a local reference and reads
cirr-refine --reference ref.fasta --reads reads.fastq --output refined.fasta

# Use a public NCBI accession as the starting reference
cirr-refine --reference NC_012920.1 --reads reads.fastq -o refined.fasta

# Supply both mate files; the algorithm treats their sequences as individual reads
cirr-refine --reference ref.fasta --reads reads_R1.fastq.gz reads_R2.fastq.gz -o refined.fasta

# Read the supported fields from a NOVOPlasty-style configuration
cirr-refine -c config.txt
```

References must be a local FASTA file or a recognizable NCBI nucleotide
accession. Read files may be FASTA or FASTQ, with optional gzip compression.
Downloaded references are cached in `~/.cache/cirr-refine/ncbi/`.
Use `--cache-dir` to choose another location or reuse an existing cache.

The output is a FASTA record with a CIRR version annotation. Iteration
progress is written to standard error; `--quiet` suppresses it.
Use `--history-json run.json` to save resolved algorithm settings, input and
output hashes, per-iteration counts and per-iteration sequence hashes.
Run `cirr-refine --help` for all options.

## Output formats and interoperability

The learned sequence is a standard single-record FASTA file, readable by
sequence tools that accept FASTA. It contains the refined sequence and a
version annotation in its header. It does not contain a read alignment or
variant-call dataset.

```bash
cirr-refine -r ref.fasta --reads reads.fastq.gz -o refined.fasta \
  --history-json run.json --history-tsv iterations.tsv
```

`iterations.tsv` is a tab-separated table with a header and one row per
iteration. It includes placed/unplaced counts, applicable Hybrid counts,
sequence length and sequence SHA-256. Missing Hybrid fields are empty in CIRR
mode; `theta_changed` is `true` or `false`. It can be read with
`pandas.read_csv("iterations.tsv", sep="\t")` or R's
`read.delim("iterations.tsv")`. The JSON report is a CIRR diagnostic format
with `schema_version: 1`, resolved settings and input/output hashes.
Progress messages go to stderr and are not mixed into these files.

`cirr-refine --help` and `cirr-refine -h` list input/output formats, defaults
and usage examples. They work without input files or network access and do
not start refinement. `cirr-refine --version` reports the installed version.

## Choosing a configuration

Hybrid is enabled and recursive placement is disabled by default, matching
the main CIRR-Hybrid research configuration. Select a configuration explicitly:

```bash
# CIRR: ordinary read placement and consensus
cirr-refine -r ref.fasta --reads reads.fastq --no-hybrid --no-recursive -o cirr.fasta

# CIRR-recursive: recursive placement and consensus
cirr-refine -r ref.fasta --reads reads.fastq --no-hybrid --recursive -o recursive.fasta

# CIRR-Hybrid with non-recursive read placement
cirr-refine -r ref.fasta --reads reads.fastq --no-recursive -o hybrid.fasta
```

These commands select method configurations. Exact reproduction of a paper
table also requires its frozen implementation, inputs, parameters and
evaluator, available from the [benchmark repository](https://github.com/punpiti/cirr-refine-benchmarks).
The current engine follows the strand-aware snapshot. The original
forward-only main-grid snapshot is also preserved in the benchmark archive.
See [engine verification](docs/ENGINE_PARITY.md) for the source pins, checks
and the limits of output-equivalence claims.

| Option | Default | Role |
| --- | --- | --- |
| `--tau` | `0.5` | Read alignment score threshold, scaled by read length and match score |
| `--w` | `0.1` | Relative support threshold for consensus updates |
| `--max-iterations` | `6` | Iteration limit; the algorithm can stop earlier when the sequence stabilizes |
| `--min-leftover-len` | `30` | Minimum clipped fragment length for recursive placement |
| `--contig-tau` | `0.25` | Contig anchor score threshold, scaled by aligned query length and match score |
| `--min-anchor-len` | `300` | Minimum anchor length and minimum zero-depth interval length for Hybrid admission |
| `--min-overlap` | `20` | Minimum exact suffix-prefix overlap in assembly |
| `--boundary-flank` | `150` | Bases beside a zero-depth interval used to recruit placed reads into assembly |
| `--threads` | `1` | Worker processes |

`--boundary-flank 0` selects the earlier unplaced-reads-only assembly pool.
A lower read threshold can admit additional placements and change accuracy;
it is a configurable setting, not an automatically selected policy.

## Consensus and strand handling

Consensus counts substitutions, deletions and candidate insertions in one
combined alignment. Sufficiently supported columns are removed only when gaps
have a strict majority. Otherwise a nucleotide plurality is used. A tied
reference column keeps its current base when that base is among the winners.
Other nucleotide ties, including candidate insertions, use a deterministic
context-and-coordinate hash to select a tied winner. Positions without enough
read evidence can retain the starting-reference sequence, so a complete-length
output does not imply complete read support or a correct reconstruction.

Read placement and contig anchoring try both strands. Hybrid overlap assembly
also considers both orientations, uses each read once in one orientation, and
rejects cycle-closing joins. `--no-reverse-complement` disables the extra
strand search during ordinary read placement; Hybrid assembly and anchoring
remain strand-aware.

Hybrid uses one assembly pool per iteration: unplaced reads plus eligible
placed reads near qualifying zero-depth intervals. Accepted contigs contribute
votes alongside ordinary reads. Assembly, anchoring and voting form one
combined module; admitting a contig does not guarantee that its bases are
correct. Low depth and insufficient overlap can limit recovery.

## Python API

```python
from cirr_refine import read_fasta, read_reads, run_cirr, write_fasta

header, reference = read_fasta("ref.fasta")
reads = read_reads(["reads.fastq"])
result = run_cirr(reference, reads, recursive=False)
write_fasta("refined.fasta", header, result.theta)
```

`run_cirr_hybrid_loop` exposes the Hybrid loop. Its `align_read_fn` argument
can be constructed with `cirr_refine.estep.build_align_read_fn`.

## NOVOPlasty configuration fields

The supported fields are `Project name`, `Reference sequence` (or `Seed Input`),
`Combined reads`, `Forward reads`, `Reverse reads`, and `Output path`.
Explicit command-line arguments take precedence. Mate relationships are not
used. NOVOPlasty-specific assembly settings, such as k-mer and genome-range
options, are ignored.

## Research software and citations

The [benchmark repository](https://github.com/punpiti/cirr-refine-benchmarks)
contains frozen research code, accepted result files and reproduction
instructions. Its [v1.5.0 archive](https://doi.org/10.5281/zenodo.23874553)
contains the main-grid and strand-aware follow-up snapshots available at that
release. Later manuscript experiments are not all included in v1.5.0.

The [v0.4.1 implementation archive](https://doi.org/10.5281/zenodo.23049057)
records an earlier independently packaged implementation. Those archived bytes
and their original names remain historical records. The DOI does not identify
the current source. Record the installed version and source commit when
reporting results from this package.

## Development

```bash
python -m pip install -e '.[test]'
python -m pytest -q
```

Tests cover consensus substitutions/indels/ties, boundary recruitment, reverse
complements, bidirected overlap assembly, package metadata and CLI execution.
They also compare API and CLI results at every iteration with 26 golden cases
computed by the frozen research engine. Run `python tools/check_engine.py` to
verify the recorded research-engine fingerprints.

MIT license. See [LICENSE](LICENSE).
