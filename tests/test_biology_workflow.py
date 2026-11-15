"""Exercise file selection, safe outputs and a complete offline user workflow."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from cirr_refine import read_fasta, read_reads


def cli(*args, cwd=None):
    return subprocess.run([sys.executable, "-m", "cirr_refine", *map(str, args)],
                          cwd=cwd, capture_output=True, text=True)


def inputs(folder):
    folder.mkdir(parents=True, exist_ok=True)
    ref, reads = folder / "starting reference.fasta", folder / "sample reads.fasta"
    ref.write_text(">reference\nACGTACGT\n")
    reads.write_text(">r1\nACGTACGT\n>r2\nACGTACGT\n")
    return ref, reads


def test_outdir_produces_interoperable_bundle_and_protects_previous_run(tmp_path):
    ref, reads = inputs(tmp_path / "inputs with spaces")
    out = tmp_path / "new parent" / "sample results"
    args = ["-r", ref, "--reads", reads, "--outdir", out, "--quiet"]
    result = cli(*args)
    assert result.returncode == 0, result.stderr
    assert not result.stdout
    assert {p.name for p in out.iterdir()} == {"refined.fasta", "iterations.tsv", "run.json"}
    assert read_fasta(out / "refined.fasta")[1] == "ACGTACGT"
    report = json.loads((out / "run.json").read_text())
    assert report["schema_version"] == 1
    assert report["theta_sha256"] == hashlib.sha256(b"ACGTACGT").hexdigest()
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    result = cli(*args)
    assert result.returncode == 2 and "--force" in result.stderr
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before
    assert cli(*args, "--force").returncode == 0


def test_explicit_output_overrides_bundle_default(tmp_path):
    ref, reads = inputs(tmp_path)
    out = tmp_path / "results"
    chosen = tmp_path / "chosen.fasta"
    result = cli("-r", ref, "--reads", reads, "--outdir", out, "-o", chosen)
    assert result.returncode == 0, result.stderr
    assert chosen.exists() and not (out / "refined.fasta").exists()
    assert (out / "run.json").exists()


def test_invalid_input_does_not_create_result_folder(tmp_path):
    ref, reads = inputs(tmp_path)
    reads.write_text(">empty\n")
    out = tmp_path / "results"
    result = cli("-r", ref, "--reads", reads, "--outdir", out)
    assert result.returncode == 2 and "empty sequence" in result.stderr
    assert not out.exists()


def test_config_paths_are_relative_to_config_even_with_cwd_namesakes(tmp_path):
    project, elsewhere = tmp_path / "project", tmp_path / "elsewhere"
    ref, reads = inputs(project)
    inputs(elsewhere)[0].write_text(">wrong\nTTTTTTTT\n")
    (project / "results").mkdir()
    config = project / "config.txt"
    config.write_text("Project name = sample\nReference sequence = starting reference.fasta\n"
                      "Combined reads = sample reads.fasta\nOutput path = results\n")
    result = cli("-c", config, "--history-json", project / "report.json", cwd=elsewhere)
    assert result.returncode == 0, result.stderr
    assert read_fasta(project / "results/sample.theta.fasta")[1] == "ACGTACGT"
    assert not (elsewhere / "results").exists()
    report = json.loads((project / "report.json").read_text())
    assert report["reference_sha256"] == hashlib.sha256(b"ACGTACGT").hexdigest()


def test_config_mixed_read_layout_is_rejected_but_cli_override_works(tmp_path):
    ref, reads = inputs(tmp_path)
    cfg = tmp_path / "config.txt"
    cfg.write_text(f"Reference sequence = {ref}\nCombined reads = {reads}\nForward reads = {reads}\n")
    out = tmp_path / "result.fasta"
    result = cli("-c", cfg, "-o", out)
    assert result.returncode == 2 and "choose one layout" in result.stderr and not out.exists()
    result = cli("-c", cfg, "--reads", reads, "-o", out)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("alias_type", ["hardlink", "symlink"])
def test_force_never_overwrites_input_alias(tmp_path, alias_type):
    ref, reads = inputs(tmp_path)
    alias = tmp_path / "aliased-output.fasta"
    if alias_type == "hardlink":
        os.link(ref, alias)
    else:
        alias.symlink_to(ref)
    before = ref.read_bytes()
    result = cli("-r", ref, "--reads", reads, "-o", alias, "--force")
    assert result.returncode == 2 and "distinct" in result.stderr
    assert ref.read_bytes() == before


def test_duplicate_read_file_is_rejected(tmp_path):
    ref, reads = inputs(tmp_path)
    result = cli("-r", ref, "--reads", reads, reads, "--outdir", tmp_path / "out")
    assert result.returncode == 2 and "listed more than once" in result.stderr


def test_both_gzip_mate_files_preserve_individual_sequence_order(tmp_path):
    paths = [tmp_path / "sample R1.FASTQ.GZ", tmp_path / "sample R2.fastq.gz"]
    for path, seq in zip(paths, ["ACGTACGT", "TGCATGCA"]):
        with gzip.open(path, "wt") as handle:
            handle.write(f"@read\n{seq}\n+\nIIIIIIII\n")
    assert read_reads(paths) == ["ACGTACGT", "TGCATGCA"]
