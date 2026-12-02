"""Tests for the uncompressed size reported by bin/check_reference.py."""

# COVERAGE: [S141]

import bz2
import gzip
import subprocess
import sys
from pathlib import Path

import pytest

from check_reference import uncompressed_size

BIN = Path(__file__).resolve().parents[2] / "bin" / "check_reference.py"
FASTA = (b">refA Bacteria|Proteobacteria\nACGTACGTACGTACGT\n"
         b">refB Bacteria|Firmicutes\nACGTACGTACGTACGTACGT\n")


def _write(tmp_path: Path, name: str) -> Path:
    """Write FASTA as `name`, compressed according to its extension."""
    path = tmp_path / name
    if name.endswith(".gz"):
        path.write_bytes(gzip.compress(FASTA))
    elif name.endswith(".bz2"):
        path.write_bytes(bz2.compress(FASTA))
    else:
        path.write_bytes(FASTA)
    return path


@pytest.mark.parametrize(
    "name", ["reference.fas", "reference.fas.gz", "reference.fas.bz2"])
def test_uncompressed_size_is_the_plain_size(
    tmp_path: Path, name: str
) -> None:
    # [S141]: the memory rule needs the size of the data vsearch loads,
    # not the size of the file on disk.
    assert uncompressed_size(str(_write(tmp_path, name))) == len(FASTA)


def test_uncompressed_size_of_an_empty_file(tmp_path: Path) -> None:
    path = tmp_path / "empty.fas"
    path.write_bytes(b"")
    assert uncompressed_size(str(path)) == 0


@pytest.mark.parametrize(
    "name", ["reference.fas", "reference.fas.gz", "reference.fas.bz2"])
def test_cli_size_option_writes_the_byte_count(
    tmp_path: Path, name: str
) -> None:
    ref = _write(tmp_path, name)
    size = tmp_path / "reference_size.txt"
    result = subprocess.run(
        [sys.executable, str(BIN), "--grammar", "stampa",
         "--parameter", "reference_dataset",
         "--report", str(tmp_path / "report.tsv"),
         "--summary", str(tmp_path / "summary.txt"),
         "--size", str(size), str(ref)],
        capture_output=True,
    )
    assert result.returncode == 0, result.stderr
    assert size.read_text() == f"{len(FASTA)}\n"
