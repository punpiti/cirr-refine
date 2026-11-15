"""Check the offline example using Python's standard library."""
import hashlib
from pathlib import Path
import sys


def sequence(path):
    return ''.join(line.strip() for line in Path(path).read_text().splitlines()
                   if not line.startswith('>')).upper()


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python check_result.py refined.fasta')
    expected = sequence(Path(__file__).with_name('expected.fasta'))
    observed = sequence(sys.argv[1])
    if observed != expected:
        raise SystemExit('FAIL: refined sequence differs from expected.fasta')
    print(f'PASS: {len(observed)} bases; SHA-256 {hashlib.sha256(observed.encode()).hexdigest()}')
