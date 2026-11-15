# Research-engine verification

Version 0.5.0 packages the computational engine from the strand-aware research
snapshot used by the accepted same-snapshot controls on 8 November 2026.
Version 0.5.1 keeps that engine unchanged and adds TSV output and expanded help.
Version 0.5.2 retains the same engine and defaults, validates input files and
settings, and includes an offline example. Invalid inputs now fail before
refinement. The existing 26-fixture API/CLI suite also checks the packaged engine.
The CLI handles input files, configuration and output; the refinement engine
performs placement, consensus, assembly and contig admission.

## Source identity

The source is the benchmark repository at commit
`3da85dacaa90626fa3ee93f9b6a412d9ce959677`, under
[`tcbb-20261102/followup/`](https://github.com/punpiti/cirr-refine-benchmarks/tree/3da85dacaa90626fa3ee93f9b6a412d9ce959677/tcbb-20261102/followup).
Its snapshot manifest SHA-256 is
`5c55bb33f745c8ef2fe79626b945907697b77bc5a3e9157717160c01c3230f32`.
That manifest is also pinned in the accepted same-snapshot execution plan,
SHA-256 `7577caf3258ebf03dd6ac75f495539527b9dc469b95c8f7e9f608c224a3e88a8`.
All six source files for consensus, Hybrid, boundary recruitment, alignment
and the two placement variants were checked against that manifest.

The packaged `engine_provenance.json` records the original file hashes and
38 executable symbol fingerprints. The core consensus, Hybrid loop,
bidirected assembler, contig anchoring and boundary helpers were copied from
the pinned source. Alignment primitives were extracted from its shared helper
module, without the simulation and evaluation dependencies.

Normalization changes method identifiers and module imports and removes
comments/docstrings from the comparison. Computation, constants and defaults
in the mapped symbols have identical abstract syntax trees. The placement
adapters and CLI are checked with the golden and accepted-output tests below.

```bash
python tools/check_engine.py
```

## Default settings and interface checks

The CLI defaults to non-recursive CIRR-Hybrid: read threshold 0.5, consensus
support weight 0.1, contig threshold 0.25, anchor/gap length 300, boundary
flank 150, minimum overlap 20 and at most six iterations. `--no-hybrid`
selects ordinary CIRR; `--recursive` enables recursive placement explicitly.
The default change corrects the earlier package's recursive-on behavior.

The synthetic golden fixtures were evaluated by importing the unchanged,
hash-verified research source. They cover forward/mixed strands, no placement,
substitutions/indels, multiple uncovered intervals, recursive and ordinary
placement, Hybrid combinations, boundary recruitment and a permissive read
threshold. Tests compare the final sequence, every intermediate sequence and
all iteration fields through both the Python API and the installed CLI.
Configuration-file and gzip FASTQ tests also check that the ordered sequences
passed to the engine are unchanged.

`--history-json run.json` records the resolved algorithm settings, ordered
input hashes, final output hash, iteration statistics and intermediate
sequence hashes. It allows checking the input and parameter path through the
interface as well as the learned sequence.

## Replay against saved experimental results

[accepted_bridge_20261108.json](accepted_bridge_20261108.json) records a bounded
replay of 24 accepted CIRR/Hybrid jobs through the installed wheel's console
script. One pair per divergence tier was selected by stable hash before
consulting outcomes, with depths 1X/4X/8X, replicate 0 and both strict arms.
The checks compare the reference hash, ordered read-list hash, full output
sequence hash/length and every saved iteration field. Input sequences and
saved outputs came from the completed experiment; the replay does not
regenerate or replace its scientific results.

The replay covers four ordered pairs and three depths. It does not establish
universal equivalence to the separate original forward-only main-grid
snapshot, or replay the complete grid through the package. Earlier releases
and DOI deposits retain their own source, parameters and outputs. The current
package's source identity and the bounded replay are separate evidence.

For new experiments, pin this package's commit and call its engine from the
runner. Keep the CLI as an adapter over that same engine and retain the
regression checks when changing either path.
