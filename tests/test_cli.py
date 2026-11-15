"""Exercise the installed CIRR interface and output through real CLI processes."""

from importlib import metadata
from pathlib import Path
import random
import subprocess
import sys

import pytest

import cirr_refine
from cirr_refine import read_fasta
from cirr_refine.cli import DEFAULT_CACHE_DIR


def run_cli(*args):
    return subprocess.run(
        [sys.executable, "-m", "cirr_refine", *map(str, args)],
        text=True, capture_output=True, check=True,
    )


def test_installed_distribution_and_cli_agree_on_version():
    version = metadata.version("cirr-refine")
    assert version == cirr_refine.__version__
    assert run_cli("--version").stdout.strip() == f"cirr-refine {version}"
    entry = [e for e in metadata.distribution("cirr-refine").entry_points
             if e.group == "console_scripts"]
    assert [(e.name, e.value) for e in entry] == [("cirr-refine", "cirr_refine.cli:main")]
    assert "cirr-refine" in run_cli("--help").stdout
    assert Path(DEFAULT_CACHE_DIR).parts[-2:] == ("cirr-refine", "ncbi")


@pytest.mark.parametrize("options", [
    ["--no-hybrid", "--no-recursive"],
    ["--no-hybrid", "--recursive"],
    ["--no-recursive"],
    [],
    ["--recursive"],
    ["--threads", "2"],
])
def test_cli_refines_local_sequence_and_brands_output(tmp_path, options):
    rng = random.Random(42)
    target = "".join(rng.choice("ACGT") for _ in range(400))
    replacement = next(base for base in "ACGT" if base != target[200])
    reference = target[:200] + replacement + target[201:]
    ref_path = tmp_path / "ref.fasta"
    read_path = tmp_path / "reads.fasta"
    output = tmp_path / "refined.fasta"
    ref_path.write_text(f">starting-reference\n{reference}\n")
    read_path.write_text(f">r1\n{target}\n>r2\n{target}\n")
    run_cli("-r", ref_path, "--reads", read_path, "-o", output, "--quiet", *options)
    header, sequence = read_fasta(str(output))
    assert sequence == target
    assert header == f"starting-reference [refined by cirr-refine v{cirr_refine.__version__}]"


def test_accession_uses_explicit_cache_without_network(tmp_path):
    accession = "NC_012920.1"
    cached = tmp_path / f"{accession}.fasta"
    cached.write_text(">cached-reference\nACGTACGT\n")
    from cirr_refine.ncbi import resolve_reference
    assert resolve_reference(accession, str(tmp_path)) == str(cached)
