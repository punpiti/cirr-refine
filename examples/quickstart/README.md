# Offline quick start

This synthetic example contains a 1,997-base starting reference with substitutions
and indels, 38 reads, and the expected 2,000-base refined sequence. It is derived
from the frozen-engine `substitution_indel_CIRR-Hybrid` regression fixture.
It demonstrates installation and the input/output workflow; it is not an
additional biological validation dataset.

After installing CIRR, run from the source distribution directory:

```bash
cirr-refine -r examples/quickstart/reference.fasta \
  --reads examples/quickstart/reads.fastq --outdir example-results
python examples/quickstart/check_result.py example-results/refined.fasta
```

The checker compares nucleotide sequences, allowing different FASTA headers
and line wrapping. A successful run prints `PASS` and the sequence SHA-256.
The example uses the default CIRR-Hybrid settings and no network access.
`expected.json` records the settings used by the original fixture.

`example-results/iterations.tsv` can be imported as tab-delimited text in a spreadsheet or read with
`pandas.read_csv('example-results/iterations.tsv', sep='\t')`. `run.json` records the input
hashes, resolved settings, and intermediate sequence hashes. Quality scores
in the FASTQ example are constant Phred 40; CIRR uses sequence evidence and
does not weight bases by their quality scores.

Use a new result folder to run again, or add `--force` to intentionally replace
the previous results. Existing input files are always protected.
