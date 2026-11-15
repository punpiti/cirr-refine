"""Reject damaged biological inputs before producing a reconstruction."""
import gzip
from pathlib import Path
import subprocess
import sys

import pytest

from cirr_refine.seqio import read_fasta, read_reads


@pytest.mark.parametrize('content, message', [
    ('@r\nACGT\n', 'missing +'),
    ('@r\nACGT\n+\n!\n', 'quality length'),
    ('@r\nACGT\n+\n!!!!!\n', 'quality length'),
    ('r\nACGT\n+\n!!!!\n', '@identifier'),
    ('@r\nACZT\n+\n!!!!\n', 'invalid nucleotide'),
    ('@r\nACGT\n+\n!! !!\n', 'invalid quality'),
])
def test_damaged_fastq_is_rejected(tmp_path, content, message):
    path = tmp_path / 'reads.fastq'
    path.write_text(content)
    with pytest.raises(ValueError, match=message.replace('+', r'\+')):
        read_reads([path])


def test_wrapped_fastq_gzip_preserves_order_and_ambiguous_bases(tmp_path):
    path = tmp_path / 'reads.fastq.gz'
    with gzip.open(path, 'wt') as stream:
        stream.write('@r1\nacgt\nnn\n+\nIII\nIII\n@r2\nRYSW\n+\n@@@@\n')
    assert read_reads([path]) == ['ACGTNN', 'RYSW']


@pytest.mark.parametrize('content, message', [
    ('ACGT\n>reference\nACGT\n', 'before the first'),
    ('>reference\n', 'empty sequence'),
    ('>\nACGT\n', 'nonempty identifier'),
    ('>reference\nAC-GT\n', 'invalid nucleotide'),
])
def test_invalid_reference_is_rejected(tmp_path, content, message):
    path = tmp_path / 'reference.fasta'
    path.write_text(content)
    with pytest.raises(ValueError, match=message):
        read_fasta(path)


@pytest.mark.parametrize('options, message', [
    (['--threads', '0'], 'positive integer'),
    (['--tau', 'nan'], 'between 0 and 1'),
    (['--max-iterations', '0'], 'positive integer'),
    (['--boundary-flank', '-1'], 'zero or greater'),
])
def test_invalid_settings_fail_before_input_access(tmp_path, options, message):
    result = subprocess.run([sys.executable, '-m', 'cirr_refine', '-r', 'absent.fasta',
                             '--reads', 'absent.fastq', *options], cwd=tmp_path,
                            capture_output=True, text=True)
    assert result.returncode == 2 and message in result.stderr
    assert 'Traceback' not in result.stderr
    assert list(tmp_path.iterdir()) == []


def test_input_failure_and_path_collision_never_overwrite_reference(tmp_path):
    reference = tmp_path / 'ref.fasta'
    reads = tmp_path / 'reads.fastq'
    reference.write_text('>ref\nACGT\n')
    reads.write_text('@r\nACGT\n')
    for output, message in [(reference, 'distinct'), (tmp_path/'out.fasta', 'truncated FASTQ')]:
        result = subprocess.run([sys.executable, '-m', 'cirr_refine', '-r', str(reference),
                                 '--reads', str(reads), '-o', str(output)],
                                capture_output=True, text=True)
        assert result.returncode == 2 and message in result.stderr
        assert 'Traceback' not in result.stderr
        assert reference.read_text() == '>ref\nACGT\n'
        assert not (tmp_path/'out.fasta').exists()


def test_offline_quickstart_matches_expected_sequence(tmp_path):
    example = Path(__file__).resolve().parents[1] / 'examples/quickstart'
    output = tmp_path/'refined.fasta'
    result = subprocess.run([sys.executable, '-m', 'cirr_refine', '-r', str(example/'reference.fasta'),
                             '--reads', str(example/'reads.fastq'), '-o', str(output), '--quiet'],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert read_fasta(output)[1] == read_fasta(example/'expected.fasta')[1]
