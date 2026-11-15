"""Compare API and installed CLI against outputs from the frozen research engine."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

from cirr_refine import read_fasta, run_cirr, run_cirr_hybrid_loop
from cirr_refine.estep import build_align_read_fn

GOLDEN = json.loads((Path(__file__).parent / "fixtures/research_engine_golden.json").read_text())
CASES = GOLDEN["cases"]


@pytest.mark.parametrize("case", CASES, ids=lambda c: c["name"])
def test_python_api_matches_frozen_engine_each_iteration(case):
    settings = case["settings"]
    common = {k: settings[k] for k in ("w", "max_iterations")}
    if settings["hybrid"]:
        result = run_cirr_hybrid_loop(
            case["reference"], case["reads"],
            align_read_fn=build_align_read_fn(settings["tau"], settings["recursive"], settings["min_leftover_len"]),
            **{k: settings[k] for k in ("contig_tau", "min_anchor_len", "boundary_flank", "min_overlap")},
            **common,
        )
    else:
        result = run_cirr(
            case["reference"], case["reads"],
            **{k: settings[k] for k in ("tau", "recursive", "min_leftover_len")}, **common,
        )
    assert result.theta == case["expected"]["theta"]
    assert result.theta_by_iteration == case["expected"]["theta_by_iteration"]
    assert [vars(h) for h in result.history] == case["expected"]["history"]


@pytest.mark.parametrize("case", CASES, ids=lambda c: c["name"])
def test_installed_cli_matches_frozen_engine_each_iteration(tmp_path, case):
    reference = tmp_path / "reference.fasta"
    reads = tmp_path / "reads.fasta"
    output = tmp_path / "refined.fasta"
    history = tmp_path / "history.json"
    reference.write_text(">reference\n" + case["reference"] + "\n")
    reads.write_text("".join(f">r{i}\n{seq}\n" for i, seq in enumerate(case["reads"])))
    settings = case["settings"]
    args = [sys.executable, "-m", "cirr_refine", "-r", str(reference), "--reads", str(reads),
            "-o", str(output), "--history-json", str(history), "--quiet"]
    if not settings["hybrid"]:
        args.append("--no-hybrid")
    if settings["recursive"]:
        args.append("--recursive")
    for key in ("tau", "w", "max_iterations", "min_leftover_len", "contig_tau", "min_anchor_len", "min_overlap", "boundary_flank"):
        args.extend(["--" + key.replace("_", "-"), str(settings[key])])
    subprocess.run(args, check=True, text=True, capture_output=True)
    assert read_fasta(str(output))[1] == case["expected"]["theta"]
    report = json.loads(history.read_text())
    assert report["history"] == case["expected"]["history"]
    assert report["iteration_theta_sha256"] == [
        hashlib.sha256(theta.encode()).hexdigest() for theta in case["expected"]["theta_by_iteration"]
    ]
    for key, value in settings.items():
        assert report["parameters"][key] == value
    assert report["reference_sha256"] == hashlib.sha256(case["reference"].encode()).hexdigest()
    assert report["reads_sha256"] == hashlib.sha256("\n".join(case["reads"]).encode()).hexdigest()


def test_default_cli_uses_main_hybrid_settings():
    from cirr_refine.cli import build_parser
    args = build_parser().parse_args([])
    assert args.hybrid is True
    assert args.recursive is False
    assert args.try_reverse_complement is True
    assert (args.tau, args.w, args.contig_tau, args.min_anchor_len,
            args.boundary_flank, args.min_overlap, args.max_iterations) == (.5, .1, .25, 300, 150, 20, 6)


def test_config_and_gzip_read_frontends_preserve_engine_input(tmp_path):
    import gzip
    case = next(c for c in CASES if c["name"] == "two_gaps_CIRR-Hybrid")
    reference = tmp_path / "ref.fasta"
    reads = tmp_path / "reads.fastq.gz"
    config = tmp_path / "config.txt"
    history = tmp_path / "history.json"
    reference.write_text(">reference\n" + case["reference"] + "\n")
    with gzip.open(reads, "wt") as handle:
        for i, seq in enumerate(case["reads"]):
            handle.write(f"@r{i}\n{seq.lower()}\n+\n{'I' * len(seq)}\n")
    config.write_text(f"Project name = config-run\nReference sequence = ref.fasta\nCombined reads = reads.fastq.gz\nOutput path = {tmp_path}\n")
    subprocess.run([sys.executable, "-m", "cirr_refine", "-c", str(config),
                    "--history-json", str(history), "--quiet"], check=True, capture_output=True, text=True)
    assert read_fasta(str(tmp_path / "config-run.theta.fasta"))[1] == case["expected"]["theta"]
    report = json.loads(history.read_text())
    assert report["history"] == case["expected"]["history"]
    assert report["reads_sha256"] == hashlib.sha256("\n".join(case["reads"]).encode()).hexdigest()


def test_pinned_engine_fingerprints_match_installed_code():
    import importlib.util
    import cirr_refine
    path = Path(__file__).resolve().parents[1] / "tools/check_engine.py"
    spec = importlib.util.spec_from_file_location("check_cirr_engine", path)
    checker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(checker)
    assert checker.check(Path(cirr_refine.__file__).parent) == 38
