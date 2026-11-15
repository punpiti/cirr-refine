# CIRR: low-depth reference-sequence refinement

**CIRR (Conservative Iterative Reference Refinement)** refines a supplied
starting reference using low-depth short-read evidence and conservative iterative
updates. **CIRR-Hybrid** adds anchored local assembly to help refine divergent
regions with limited read placement. The method is designed and evaluated for
mitochondrial sequence refinement, including related-species starting references.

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

CIRR provides a command-line tool and Python API for reference refinement.
The default command runs CIRR-Hybrid, accepts local FASTA/FASTQ reads, and
writes a refined FASTA sequence. Optional TSV and JSON reports record each
iteration and the settings used. Python 3.10 or newer is required; the software
is available under the MIT license.

Version **0.5.4** adds a result-folder workflow and safer file selection while
retaining the computational engine verified against the research results.
See [CHANGELOG.md](CHANGELOG.md) and [engine verification](docs/ENGINE_PARITY.md).

## Installation

Download the wheel or source archive from the [v0.5.4 release](https://github.com/punpiti/cirr-refine/releases/tag/v0.5.4). Install the supplied wheel, or install from an extracted source distribution:

```bash
python -m pip install cirr_refine-0.5.4-py3-none-any.whl
# Alternatively, from the source distribution directory:
python -m pip install .
cirr-refine --version
cirr-refine --help
```

For the public implementation cited in the manuscript, install its fixed commit:

```bash
python -m pip install 'git+https://github.com/punpiti/cirr-refine.git@4fe5fcd4d82af95642e6b30a6f2c693b33e0b01d'
```

That commit installs v0.5.1. The v0.5.4 release adds input validation,
the worked example, and the result-folder workflow below; its sequence-refinement
engine and defaults are unchanged. The earlier v0.4.1 DOI archive remains a historical implementation; use the fixed
commit above when reproducing the public implementation cited in the manuscript.

Dependencies are NumPy, parasail and requests. The command is `cirr-refine`,
and the importable Python module is `cirr_refine`. Module execution is also
available as `python -m cirr_refine`.

## Try the offline example

The source distribution includes [examples/quickstart](examples/quickstart/README.md):
a small starting reference, simulated reads, and the expected refined sequence.
From the source distribution directory:

```bash
cirr-refine -r examples/quickstart/reference.fasta \
  --reads examples/quickstart/reads.fastq --outdir example-results
python examples/quickstart/check_result.py example-results/refined.fasta
```

The check prints `PASS` when the nucleotide sequence matches the expected result.
This example uses local files and requires no sequence download.

## Quick start

For a typical sample, create all result files with one command:

```bash
cirr-refine -r reference.fasta --reads sample_R1.fastq.gz sample_R2.fastq.gz --outdir sample-results
```

The two mate files contribute individual sequences; CIRR does not use insert
sizes or mate relationships. Use target-enriched mitochondrial reads: the
reported evaluation does not establish performance on arbitrary whole-genome
or contaminated mixtures. See the [guide for biological users](docs/BIOLOGY_QUICKSTART.md).

The new folder contains:

| File | Content | How to use it |
| --- | --- | --- |
| `refined.fasta` | One refined nucleotide sequence | Open in a FASTA-compatible sequence viewer or use as sequence input downstream |
| `iterations.tsv` | One row per refinement iteration, with column names | Import into Excel as tab-delimited text, or read with R/Python |
| `run.json` | Resolved settings, input/output hashes and iteration details | Keep with the run for reproducibility; CIRR diagnostic schema version 1 |

Existing results are protected. Choose a new folder for a new sample, or use
`--force` to intentionally replace output files. Input files remain protected.
Explicit `-o`, `--history-tsv`, and `--history-json` paths override the corresponding
`--outdir` defaults; explicit relative paths are relative to the working directory.

### Choosing the starting reference

A starting reference is required; there is no universal default genome. Select
a mitochondrial reference appropriate to the sample's known species or taxonomic
group, and record its accession/version or keep the original FASTA file. A default
human reference could silently be inappropriate for another organism. CIRR does
not identify the organism or automatically select a reference from the reads.
You can supply a local FASTA file or an NCBI nucleotide accession.

```bash
# Refine from a local reference and reads
cirr-refine --reference ref.fasta --reads reads.fastq --output refined.fasta

# Use a public NCBI accession as the starting reference
cirr-refine --reference NC_012920.1 --reads reads.fastq -o refined.fasta

# Supply both mate files; the algorithm treats their sequences as individual reads
cirr-refine --reference ref.fasta --reads reads_R1.fastq.gz reads_R2.fastq.gz -o refined.fasta

# Optionally read input/output paths from a configuration file
cirr-refine -c config.txt
```

`-c/--config config.txt` is optional. It reads input/output fields from a
`key=value` file: `Project name`, `Reference sequence` (or `Seed Input`),
`Combined reads` or `Forward reads`/`Reverse reads`, and `Output path`.
These field names also accept existing NOVOPlasty-style files; assembly-specific
settings are ignored. Explicit CLI values take precedence. Paths inside the
file are relative to that file's directory. Choose one read layout and list
each read file once. Use `--outdir` to create the result folder, or create the
configured output directory before running. `--help` lists the supported options.

References must contain exactly one nonempty FASTA record, or be a recognizable NCBI nucleotide
accession. Read files may be FASTA or FASTQ, with optional gzip compression.
Nucleotides may use the IUPAC DNA alphabet. FASTQ quality strings must match
sequence lengths; qualities are checked and then discarded because refinement
uses sequence evidence without quality weighting. Wrapped FASTQ records are
supported. Invalid input or settings produce an error and a nonzero exit code.
Choose output/report paths distinct from the inputs and from each other.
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

## Verification and contributing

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
