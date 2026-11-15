"""FASTA/FASTQ readers and writers. Handles plain and gzip-compressed files
transparently (by extension), since real sequencer output is almost always
`.fastq.gz`.
"""

from __future__ import annotations

import gzip
import os
from collections.abc import Iterator


def _open_text(path: str):
    path = os.fspath(path)
    return gzip.open(path, "rt") if path.lower().endswith(".gz") else open(path)


def _sequence(text: str, path: str, record: str) -> str:
    sequence = text.upper()
    if not sequence:
        raise ValueError(f"{path}: empty sequence in {record}")
    invalid = set(sequence) - set("ACGTRYSWKMBDHVN")
    if invalid:
        raise ValueError(f"{path}: invalid nucleotide characters {sorted(invalid)!r} in {record}")
    return sequence


def read_fasta(path: str) -> tuple[str, str]:
    """Read a single-record FASTA file. Returns (header, sequence)."""
    records = _iter_fasta_entries(path)
    first = next(records, None)
    if first is None:
        raise ValueError(f"no FASTA record found in {path}")
    if next(records, None) is not None:
        raise ValueError(f"{path} contains more than one FASTA record; a reference sequence must be a single record")
    return first


def write_fasta(path: str, header: str, sequence: str, line_width: int = 70) -> None:
    with open(path, "w") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(sequence), line_width):
            fh.write(sequence[i : i + line_width] + "\n")


def iter_fastq(path: str) -> Iterator[str]:
    """Read validated FASTQ, including wrapped sequence/quality lines.

    Quality scores are checked for format and length, then discarded: the
    refinement engine consumes nucleotide sequences without quality weights.
    """
    with _open_text(path) as fh:
        record = 0
        while True:
            header = fh.readline()
            if not header:
                return
            record += 1
            if not header.startswith("@") or not header[1:].strip():
                raise ValueError(f"{path}: FASTQ record {record} requires an @identifier header")
            parts = []
            for line in fh:
                if line.startswith("+"):
                    break
                parts.append(line.rstrip("\r\n"))
            else:
                raise ValueError(f"{path}: truncated FASTQ record {record}; missing + separator")
            sequence = _sequence("".join(parts), path, f"FASTQ record {record}")
            quality_length = 0
            while quality_length < len(sequence):
                quality = fh.readline()
                if not quality:
                    raise ValueError(f"{path}: truncated FASTQ record {record}; quality length differs from sequence length")
                quality = quality.rstrip("\r\n")
                if any(ord(char) < 33 or ord(char) > 126 for char in quality):
                    raise ValueError(f"{path}: invalid quality character in FASTQ record {record}")
                quality_length += len(quality)
            if quality_length != len(sequence):
                raise ValueError(f"{path}: quality length differs from sequence length in FASTQ record {record}")
            yield sequence


def read_reads(paths: list[str]) -> list[str]:
    """Load read sequences from one or more input files. Dispatches by
    extension: .fastq/.fq (optionally .gz) are parsed as FASTQ, anything
    else is treated as FASTA (one or more records, each record's sequence
    used as a single "read" -- lets e.g. an assembled contigs FASTA be fed
    back in as input reads)."""
    reads: list[str] = []
    for path in paths:
        path = os.fspath(path)
        name = path[:-3] if path.lower().endswith(".gz") else path
        ext = os.path.splitext(name)[1].lower()
        if ext in (".fastq", ".fq"):
            reads.extend(iter_fastq(path))
        else:
            reads.extend(_iter_fasta_records(path))
    return reads


def _iter_fasta_records(path: str) -> Iterator[str]:
    for _, sequence in _iter_fasta_entries(path):
        yield sequence


def _iter_fasta_entries(path: str) -> Iterator[tuple[str, str]]:
    header = None
    seq_parts: list[str] = []
    with _open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, _sequence("".join(seq_parts), path, header)
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"{path}: FASTA record requires a nonempty identifier")
                seq_parts = []
            elif line:
                if header is None:
                    raise ValueError(f"{path}: sequence appears before the first FASTA header")
                seq_parts.append(line)
    if header is not None:
        yield header, _sequence("".join(seq_parts), path, header)
