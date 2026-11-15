"""Command-line entry point: cirr-refine --reference REF --reads READS [...]

  cirr-refine --reference ref.fasta --reads reads.fastq --output theta.fasta
  cirr-refine --reference NC_012920.1 --reads reads.fastq -o theta.fasta
  cirr-refine -c config.txt          # NOVOPlasty-style config file

--reference accepts either a local FASTA path or an NCBI nucleotide
accession (e.g. NC_012920.1), fetched and cached automatically. --reads
accepts one or more FASTA/FASTQ files (plain or .gz).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from requests import RequestException
import os
import sys
import time

from . import __version__
from .estep import build_align_read_fn, run_cirr
from .hybrid import run_cirr_hybrid_loop
from .ncbi import looks_like_accession, resolve_reference
from .novoplasty_config import parse_config
from .seqio import read_fasta, read_reads, write_fasta

DEFAULT_CACHE_DIR = os.path.join(os.path.expanduser("~"), ".cache", "cirr-refine", "ncbi")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="cirr-refine",
        description=(
            "Refine a mitochondrial starting reference from low-depth short reads. "
            "Write the learned sequence as a single-record FASTA."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  cirr-refine -r ref.fasta --reads reads.fastq.gz --outdir results\n"
            "  cirr-refine -r ref.fasta --reads reads.fastq.gz -o refined.fasta\n"
            "  cirr-refine -r ref.fasta --reads R1.fastq.gz R2.fastq.gz -o refined.fasta\n"
            "  cirr-refine -r ref.fasta --reads reads.fastq --no-hybrid -o cirr.fasta\n"
            "  cirr-refine -c config.txt --history-json run.json --history-tsv iterations.tsv\n\n"
            "Outputs: FASTA sequence; optional CIRR JSON run report (schema_version 1);\n"
            "optional tab-separated per-iteration table with a header row. Progress goes to stderr.\n"
            "Defaults: Hybrid on, recursive placement off, read strand search on.\n"
            "Both mate files are read as individual sequences; pairing is not used."
        ),
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")

    p.add_argument(
        "-r", "--reference",
        help="Reference sequence: a FASTA file, or an NCBI nucleotide accession (e.g. NC_012920.1) to fetch automatically. "
             "Same role as NOVOPlasty config.txt's \"Reference sequence\".",
    )
    p.add_argument(
        "--reads", nargs="+",
        help="One or more read files (FASTA/FASTQ, plain or .gz) -- covers NOVOPlasty's \"Combined reads\" / "
             "\"Forward reads\" + \"Reverse reads\" (this tool does not use pairing, so just list every file).",
    )
    p.add_argument(
        "-c", "--config",
        help="NOVOPlasty-style config.txt. Fills in --reference/--reads/--project-name/--output when not given explicitly on the command line.",
    )
    p.add_argument(
        "--project-name",
        help="Same as NOVOPlasty config.txt's \"Project name\". Used to name the output file when --output is not given.",
    )
    p.add_argument(
        "-o", "--output",
        help="Output single-record FASTA path for the refined reference (default: <project-name>.theta.fasta, or theta.fasta).",
    )
    p.add_argument(
        "--history-tsv", help="Write a headered tab-separated iteration table for spreadsheets, pandas or R.",
    )
    p.add_argument(
        "--history-json", help="Write resolved settings, input/output hashes and per-iteration history to this JSON file.",
    )
    p.add_argument(
        "--outdir", help="Create a result folder with refined.fasta, iterations.tsv and run.json. Explicit output/report paths override these defaults.",
    )
    p.add_argument("--force", action="store_true", help="Replace existing output/report files; input files are always protected.")
    p.add_argument(
        "--cache-dir", default=DEFAULT_CACHE_DIR,
        help=f"Where to cache NCBI-fetched references (default: {DEFAULT_CACHE_DIR}).",
    )

    algo = p.add_argument_group("algorithm")
    algo.add_argument(
        "--hybrid", dest="hybrid", action="store_true", default=True,
        help="Enable local de novo gap-filling for regions no read can reach (default: on).",
    )
    algo.add_argument("--no-hybrid", dest="hybrid", action="store_false")
    algo.add_argument(
        "--recursive", dest="recursive", action="store_true", default=False,
        help="Enable recursive partial alignment for clipped read fragments (default: off; the main CIRR/Hybrid research configuration is non-recursive).",
    )
    algo.add_argument("--no-recursive", dest="recursive", action="store_false")
    algo.add_argument(
        "--try-reverse-complement", dest="try_reverse_complement", action="store_true", default=True,
        help="Also try each read's reverse complement and keep whichever orientation aligns better "
             "(default: on). Needed for raw FASTQ, which mixes both strands; disable only if reads are "
             "already known to be correctly oriented and the extra alignment attempt is not worth the "
             "runtime cost.",
    )
    algo.add_argument("--no-reverse-complement", dest="try_reverse_complement", action="store_false")
    algo.add_argument("--tau", type=float, default=0.5, help="Read-level alignment acceptance threshold (default: 0.5).")
    algo.add_argument("--w", type=float, default=0.1, help="M-step minimum-confidence weight (default: 0.1).")
    algo.add_argument("--max-iterations", type=int, default=6, help="Maximum EM iterations (default: 6).")
    algo.add_argument("--min-leftover-len", type=int, default=30, help="Minimum flank length for recursive re-alignment (default: 30).")
    algo.add_argument("--contig-tau", type=float, default=0.25, help="Hybrid: contig-anchor score threshold scaled by aligned query length and match score (default: 0.25).")
    algo.add_argument("--min-anchor-len", type=int, default=300, help="Hybrid: minimum aligned query length for anchoring and minimum zero-depth interval length (default: 300).")
    algo.add_argument("--min-overlap", type=int, default=20, help="Hybrid: minimum read-read overlap to merge (default: 20).")
    algo.add_argument(
        "--boundary-flank", type=int, default=150,
        help="Hybrid: also recruit placed reads within this many bases of a gap's edge into the "
             "overlap-assembly pool (default: 150). Pass 0 to reproduce the earlier unplaced-reads-only variant.",
    )
    algo.add_argument("-t", "--threads", type=int, default=1, help="Parallel worker processes (default: 1).")
    algo.add_argument("-q", "--quiet", action="store_true", help="Suppress per-iteration progress output.")

    return p


def _apply_config_defaults(args: argparse.Namespace) -> None:
    if not args.config:
        return
    cfg = parse_config(args.config)
    config_dir = os.path.dirname(os.path.abspath(args.config))

    def _resolve(rel: str | None, *, reference: bool = False) -> str | None:
        if rel is None or os.path.isabs(rel):
            return rel
        candidate = os.path.join(config_dir, rel)
        if reference and looks_like_accession(rel) and not os.path.exists(candidate):
            return rel
        return candidate

    if args.reference is None and cfg.reference:
        args.reference = _resolve(cfg.reference, reference=True)
    if args.reads is None and cfg.reads:
        if cfg.mixed_read_fields:
            raise ValueError("config specifies both Combined reads and Forward/Reverse reads; choose one layout, or supply --reads explicitly")
        args.reads = [_resolve(r) for r in cfg.reads]
    if args.project_name is None and cfg.project_name:
        args.project_name = cfg.project_name
    if args.output is None and not args.outdir and cfg.output_path and args.project_name:
        args.output = os.path.join(_resolve(cfg.output_path), f"{args.project_name}.theta.fasta")


def _same_file(left: Path, right: Path) -> bool:
    return left.resolve() == right.resolve() or (
        left.exists() and right.exists() and os.path.samefile(left, right)
    )


def _run(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    _apply_config_defaults(args)
    result_dir = Path(args.outdir).resolve() if args.outdir else None
    if result_dir is not None:
        if args.output is None:
            name = f"{args.project_name}.theta.fasta" if args.project_name else "refined.fasta"
            args.output = str(result_dir / name)
        if args.history_tsv is None:
            args.history_tsv = str(result_dir / "iterations.tsv")
        if args.history_json is None:
            args.history_json = str(result_dir / "run.json")
    if args.output is None and args.project_name:
        args.output = f"{args.project_name}.theta.fasta"

    if not args.reference:
        parser.error("--reference is required (directly, or via --config)")
    if not args.reads:
        parser.error("--reads is required (directly, or via --config)")
    if not args.output:
        args.output = "theta.fasta"

    for name in ('tau', 'w', 'contig_tau'):
        value = getattr(args, name)
        if not math.isfinite(value) or not 0 <= value <= 1:
            parser.error(f"--{name.replace('_', '-')} must be between 0 and 1")
    for name in ('threads', 'max_iterations', 'min_leftover_len', 'min_anchor_len', 'min_overlap'):
        if getattr(args, name) < 1:
            parser.error(f"--{name.replace('_', '-')} must be a positive integer")
    if args.boundary_flank < 0:
        parser.error("--boundary-flank must be zero or greater")
    output_paths = [Path(p).resolve() for p in (args.output, args.history_json, args.history_tsv) if p]
    input_paths = [Path(p).resolve() for p in [args.reference, *args.reads, *([args.config] if args.config else [])]]
    if any(_same_file(a, b) for i, a in enumerate(output_paths) for b in output_paths[i + 1:]) or any(
        _same_file(a, b) for a in output_paths for b in input_paths
    ):
        parser.error("output and report paths must be distinct from each other and from input files")
    read_paths = [Path(p) for p in args.reads]
    if any(_same_file(a, b) for i, a in enumerate(read_paths) for b in read_paths[i + 1:]):
        parser.error("the same read file is listed more than once; list each input file once")
    for path in output_paths:
        if path.exists() and not path.is_file():
            parser.error(f"output path is not a regular file: {path}")
        if path.exists() and not args.force:
            parser.error(f"output already exists: {path}; choose a new name or use --force")
        if not path.parent.is_dir() and path.parent != result_dir:
            parser.error(f"output directory does not exist: {path.parent}")

    ref_path = resolve_reference(args.reference, args.cache_dir)
    if any(_same_file(path, Path(ref_path)) for path in output_paths):
        parser.error("output and report paths must be distinct from the resolved reference file")
    ref_header, ref_seq = read_fasta(ref_path)
    if not args.quiet:
        print(f"reference: {ref_header} ({len(ref_seq)}bp) [{ref_path}]", file=sys.stderr)

    reads = read_reads(args.reads)
    if not reads:
        parser.error(f"no reads loaded from {args.reads}")
    if result_dir is not None:
        result_dir.mkdir(parents=True, exist_ok=True)
    if not args.quiet:
        print(f"reads: {len(reads)} from {args.reads}", file=sys.stderr)

    t0 = time.time()
    if args.hybrid:
        align_read_fn = build_align_read_fn(
            args.tau, args.recursive, args.min_leftover_len, args.try_reverse_complement
        )
        result = run_cirr_hybrid_loop(
            theta_init=ref_seq,
            reads=reads,
            align_read_fn=align_read_fn,
            contig_tau=args.contig_tau,
            min_anchor_len=args.min_anchor_len,
            boundary_flank=args.boundary_flank,
            w=args.w,
            max_iterations=args.max_iterations,
            min_overlap=args.min_overlap,
            n_workers=args.threads,
        )
    else:
        result = run_cirr(
            theta_init=ref_seq,
            reads=reads,
            tau=args.tau,
            w=args.w,
            max_iterations=args.max_iterations,
            n_workers=args.threads,
            recursive=args.recursive,
            min_leftover_len=args.min_leftover_len,
            try_reverse_complement=args.try_reverse_complement,
        )
    elapsed = time.time() - t0

    if not args.quiet:
        for stats in result.history:
            extra = ""
            if args.hybrid:
                extra = f" contigs={stats.n_contigs} anchored={stats.n_contigs_anchored}"
            print(
                f"  iter {stats.iteration}: placed={stats.n_placed} "
                f"unplaced={stats.n_unplaced} theta_changed={stats.theta_changed}{extra}",
                file=sys.stderr,
            )
        print(f"done in {elapsed:.1f}s, {len(result.history)} iterations", file=sys.stderr)

    out_header = f"{ref_header} [refined by cirr-refine v{__version__}]"
    write_fasta(args.output, out_header, result.theta)
    if args.history_json:
        digest = lambda sequence: hashlib.sha256(sequence.encode()).hexdigest()
        report = {
            "schema_version": 1,
            "version": __version__,
            "method": "CIRR-Hybrid" if args.hybrid else ("CIRR-recursive" if args.recursive else "CIRR"),
            "parameters": {key: getattr(args, key) for key in (
                "hybrid", "recursive", "try_reverse_complement", "tau", "w",
                "max_iterations", "min_leftover_len", "contig_tau", "min_anchor_len",
                "min_overlap", "boundary_flank", "threads",
            )},
            "reference_sha256": digest(ref_seq),
            "reads_sha256": digest("\n".join(reads)),
            "theta_sha256": digest(result.theta),
            "theta_len": len(result.theta),
            "history": [vars(stats) for stats in result.history],
            "iteration_theta_sha256": [digest(theta) for theta in result.theta_by_iteration],
        }
        with open(args.history_json, "w") as handle:
            json.dump(report, handle, indent=2)
            handle.write("\n")
    if args.history_tsv:
        columns = ["iteration", "n_placed", "n_unplaced", "theta_changed",
                   "n_boundary_reads", "n_contigs", "n_contigs_anchored",
                   "theta_length", "theta_sha256"]
        with open(args.history_tsv, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            for stats, theta in zip(result.history, result.theta_by_iteration):
                writer.writerow({**vars(stats), "theta_changed": str(stats.theta_changed).lower(),
                                 "theta_length": len(theta),
                                 "theta_sha256": hashlib.sha256(theta.encode()).hexdigest()})
    if not args.quiet:
        print(f"wrote {len(result.theta)}bp -> {args.output}", file=sys.stderr)
    return 0



def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return _run(args, parser)
    except (OSError, ValueError, EOFError, RequestException) as error:
        parser.error(str(error))


if __name__ == "__main__":
    raise SystemExit(main())
