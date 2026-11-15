# Run CIRR on one mitochondrial sample

You need Python 3.10 or newer, a mitochondrial starting-reference FASTA containing
one record, and the sample's read files. A recognizable NCBI nucleotide accession
can replace the local reference file; downloading it requires internet access.
The refinement itself can run offline with local files.

## Choose the starting reference

Choose a mitochondrial reference appropriate to the sample's known species or
taxonomic group. Keep its accession/version or original FASTA file with your
results. The program requires this choice: it does not identify an organism
from the reads and does not silently substitute a human or other fixed genome.

## Run your sample

```bash
python -m pip install cirr_refine-0.5.3-py3-none-any.whl
cirr-refine -r reference.fasta --reads sample_R1.fastq.gz sample_R2.fastq.gz --outdir sample-results
```

For a single read file, give only that file after `--reads`. FASTA and FASTQ
are supported, including gzip files. Put quotation marks around command-line
paths containing spaces. Both mate files are used as individual reads; this
method does not use pairing or insert sizes. It uses nucleotide sequences
without weighting bases by FASTQ quality scores.

Use mitochondrial reads selected for your target. The published evaluation
does not establish performance on arbitrary whole-genome mixtures, contaminants,
or unknown organisms. Settings default to CIRR-Hybrid; `--no-hybrid` selects CIRR.

## Read the results

- `sample-results/refined.fasta` is a standard single-record FASTA sequence.
- `sample-results/iterations.tsv` gives one row per iteration, with column names.
- `sample-results/run.json` records resolved settings and sequence hashes.

To open the TSV in Excel, import it as tab-delimited text. In R, use
`read.delim('sample-results/iterations.tsv')`; in Python, use
`pandas.read_csv('sample-results/iterations.tsv', sep='\t')`.
Missing Hybrid fields are empty in CIRR mode. These are iteration diagnostics,
not accuracy estimates against an unknown sample truth.

The sequence can be used by downstream software that accepts FASTA. CIRR does
not output SAM/BAM read alignments, VCF variant calls, or annotated GenBank files.
Those formats require separate alignment, variant-calling, or annotation steps.
It does not assign genes, preserve annotation coordinates, or promise a complete
circular mitochondrial genome. Keep your reads and starting reference for
subsequent biological assessment of the refined sequence.

## Common errors

| Message | Action |
| --- | --- |
| `--reference is required` | Choose a starting-reference FASTA or nucleotide accession and give it with `-r` |
| `output already exists` | Use a new folder or add `--force` if replacing the previous results is intentional |
| `quality length differs` | Check or re-export the FASTQ file; do not trim sequence lines without trimming qualities |
| `contains more than one FASTA record` | Supply one starting-reference sequence, rather than a multi-genome database |
| `both Combined reads and Forward/Reverse reads` | Choose one read-file layout in the config, or give `--reads` explicitly |
| `same read file is listed more than once` | List each read file once; retain genuine technical replicates as distinct input files |

When using a configuration file, its relative input paths and `Output path`
are relative to the configuration file. Explicit command-line paths are
relative to the directory where you run the command. `--outdir` creates the
result folder; other output directories must already exist. Standard output
is kept separate from progress and errors, which go to standard error.

Try the supplied [offline example](../examples/quickstart/README.md) before
running your own data. Its checker verifies an expected sequence and demonstrates
the workflow; it is not an additional biological validation dataset.
