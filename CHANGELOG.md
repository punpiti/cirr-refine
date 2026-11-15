# Changelog

## 0.5.5 — 2026-11-15

- Keep scientific supporting material with the journal and remove links to the private benchmark repository.
- Distribute software, synthetic examples and tests without real-experiment verification records.
- Retain the refinement engine, defaults and file-handling behavior.

## 0.5.4 — 2026-11-15

- Present `-c/--config` as an ordinary CIRR option, without a dedicated comparator section.
- Describe standard inputs, defaults and examples directly in `--help` and `-h`.
- Retain the 0.5.3 computation and file-handling behavior.

## 0.5.3 — 2026-11-15

- Add `--outdir results` to create a FASTA sequence, iteration TSV, and JSON run report together.
- Keep existing output files unless `--force` is supplied; protect input files even through hard links or symbolic links.
- Resolve configuration-file paths relative to the configuration file, independent of the working directory.
- Reject ambiguous combined-plus-mate configuration inputs and duplicate read-file paths.
- Accept uppercase gzip filename extensions and document the FASTA/FASTQ workflow for biological users.
- Retain the v0.5.1 computational engine, scientific defaults, and output schema.

## 0.5.2 — 2026-11-12

- Validate FASTA identifiers, nonempty sequences, and the IUPAC DNA alphabet.
- Validate complete FASTQ records and quality lengths; support wrapped and gzip FASTQ.
- Reject invalid algorithm settings and collisions between input/output/report paths.
- Report input, filesystem, and download failures through concise CLI errors.
- Include an offline example with an expected sequence and a result checker.
- Retain the v0.5.1 computational engine and defaults.


## 0.5.1 — 2026-11-08

- Expand installed `--help` with formats, defaults and runnable examples.
- Keep learned sequences in standard FASTA; add optional headered
  `--history-tsv` output for pandas, R and spreadsheet readers.
- Version the diagnostic JSON schema and test no-input help/version paths,
  error exits, TSV parsing and unchanged sequence results.
- Keep the pinned computational engine unchanged.

## 0.5.0 — 2026-11-08

- Adopt CIRR across the distribution name (`cirr-refine`), command, Python
  package (`cirr_refine`), public API (`run_cirr`, `run_cirr_hybrid_loop`),
  result classes, cache path, output annotations and documentation.
- Synchronize distribution, module and documented source versions.
- Package core consensus, Hybrid assembly/anchoring/loop and boundary helpers
  directly from the hash-verified research snapshot. Record 38 executable
  symbol fingerprints and their original source hashes.
- Include the project's existing deterministic nucleotide tie rule. Preserve
  the current reference base when it is a tied winner; choose other tied
  winners with the context-and-coordinate hash, including insertion ties.
- Include the project's existing bidirected Hybrid overlap assembly and its
  regression tests. Each read contributes in one orientation.
- Disable recursive placement by default to match the main CIRR/Hybrid
  research configuration. Enable it explicitly with `--recursive`.
- Add `--history-json` with resolved settings, input/output hashes and each
  iteration's counts and sequence hash.
- Add 26 frozen-engine golden cases with API and CLI parity tests.
- Add `python -m cirr_refine` execution, project URLs and installation/CLI
  checks. Rewrite the README around the current code and its actual defaults.
- Keep frozen benchmark snapshots, prior tags and DOI deposits unchanged.

This update changes both the public API names and behavior relative to the
archived 0.4.1 package. Existing Python callers must update their imports and
function names. The current package does not claim byte-identical outputs to
that archive or to every frozen research implementation.
