"""Check installed help, interoperable iteration tables and error behavior."""

import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest

from cirr_refine import __version__, read_fasta
from cirr_refine import cli


@pytest.mark.parametrize("flag", ["--help", "-h", "--version"])
def test_help_and_version_need_no_inputs_network_or_computation(tmp_path, monkeypatch, capsys, flag):
    def forbidden(*args, **kwargs):
        raise AssertionError("Help/version must not load inputs, use network or run refinement")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("requests.sessions.Session.request", forbidden)
    for name in ("resolve_reference", "read_reads", "run_cirr", "run_cirr_hybrid_loop"):
        monkeypatch.setattr(cli, name, forbidden)
    with pytest.raises(SystemExit) as result:
        cli.main([flag])
    assert result.value.code == 0
    text = capsys.readouterr().out
    if flag == "--version":
        assert text.strip() == f"cirr-refine {__version__}"
    else:
        for word in ("FASTA", "--history-tsv", "--history-json", "Examples:", "recursive placement off"):
            assert word in text
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("args, message", [([], "--reference is required"), (["--unknown-option"], "unrecognized arguments")])
def test_installed_cli_invalid_arguments_fail_with_useful_errors(tmp_path, args, message):
    result = subprocess.run([sys.executable, "-m", "cirr_refine", *args], cwd=tmp_path,
                            text=True, capture_output=True)
    assert result.returncode == 2
    assert message in result.stderr
    assert not result.stdout
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("method", ["CIRR", "CIRR-Hybrid"])
def test_tsv_reader_and_json_match_golden_history(tmp_path, method):
    data = json.loads((Path(__file__).parent / "fixtures/research_engine_golden.json").read_text())
    case = next(c for c in data["cases"] if c["name"] == "two_gaps_" + method)
    reference, reads = tmp_path / "ref.fasta", tmp_path / "reads.fasta"
    output, table, report = tmp_path / "out.fasta", tmp_path / "iterations.tsv", tmp_path / "run.json"
    reference.write_text(">reference\n" + case["reference"] + "\n")
    reads.write_text("".join(f">r{i}\n{r}\n" for i, r in enumerate(case["reads"])))
    args = [sys.executable, "-m", "cirr_refine", "-r", str(reference), "--reads", str(reads),
            "-o", str(output), "--history-tsv", str(table), "--history-json", str(report)]
    if method == "CIRR":
        args.append("--no-hybrid")
    result = subprocess.run(args, check=True, capture_output=True, text=True)
    assert not result.stdout
    assert "reference:" in result.stderr
    assert read_fasta(str(output))[1] == case["expected"]["theta"]
    with table.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == len(case["expected"]["history"])
    for row, history, theta in zip(rows, case["expected"]["history"], case["expected"]["theta_by_iteration"]):
        assert int(row["iteration"]) == history["iteration"]
        assert int(row["n_placed"]) == history["n_placed"]
        assert int(row["n_unplaced"]) == history["n_unplaced"]
        assert row["theta_changed"] == str(history["theta_changed"]).lower()
        for key in ("n_boundary_reads", "n_contigs", "n_contigs_anchored"):
            assert row[key] == (str(history[key]) if key in history else "")
        assert int(row["theta_length"]) == len(theta)
        assert row["theta_sha256"] == hashlib.sha256(theta.encode()).hexdigest()
    assert json.loads(report.read_text())["schema_version"] == 1
