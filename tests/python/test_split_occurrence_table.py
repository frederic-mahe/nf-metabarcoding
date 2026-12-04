"""Tests for ``bin/split_occurrence_table.py``.

The helper turns Part B's single occurrence table into the two-part
form of ``--split_occurrence_table``: ``_clusters.tsv`` (the 13
metadata columns, one row per OTU) and ``_occurrences.tsv`` (one
``OTU``/``sample``/``abundance`` row per non-zero sample cell).
"""

# COVERAGE: [S15]

import subprocess
import sys
from pathlib import Path


SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "bin"
    / "split_occurrence_table.py"
)

METADATA = [
    "OTU", "total", "cloud", "amplicon", "length", "abundance",
    "chimera", "spread", "quality", "sequence", "identity",
    "taxonomy", "references",
]


def table_text(samples: list[str], rows: list[list[str]]) -> str:
    """Build a single-form occurrence table (header + rows)."""
    lines = ["\t".join(METADATA + samples)]
    lines += ["\t".join(row) for row in rows]
    return "\n".join(lines) + "\n"


def metadata_row(otu: str, total: str, amplicon: str) -> list[str]:
    """Return 13 metadata values for one OTU."""
    return [
        otu, total, "NA", amplicon, "5", total, "N", "2",
        "0.0001", "ACGTA", "0.0", "NA", "NA",
    ]


def run_split(tmp_path: Path, text: str) -> tuple[list[str], list[str]]:
    """Run the helper on ``text``; return both outputs as lines."""
    table = tmp_path / "proj_3_samples_table.tsv"
    table.write_text(text)
    clusters = tmp_path / "proj_3_samples_clusters.tsv"
    occurrences = tmp_path / "proj_3_samples_occurrences.tsv"
    result = subprocess.run(
        [
            sys.executable, str(SCRIPT),
            "--table", str(table),
            "--clusters", str(clusters),
            "--occurrences", str(occurrences),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    return (
        clusters.read_text().splitlines(),
        occurrences.read_text().splitlines(),
    )


SAMPLES = ["S2", "E", "S1"]
ROWS = [
    metadata_row("1", "12", "aa01") + ["5", "0", "7"],
    metadata_row("2", "3", "bb02") + ["0", "0", "3"],
    metadata_row("3", "4", "cc03") + ["4", "0", "0"],
]


def test_clusters_hold_the_13_metadata_columns(tmp_path: Path) -> None:
    clusters, _ = run_split(tmp_path, table_text(SAMPLES, ROWS))
    assert clusters[0] == "\t".join(METADATA)
    assert clusters[1:] == ["\t".join(row[:13]) for row in ROWS]


def test_occurrences_list_non_zero_cells_in_table_order(
    tmp_path: Path,
) -> None:
    _, occurrences = run_split(tmp_path, table_text(SAMPLES, ROWS))
    assert occurrences == [
        "OTU\tsample\tabundance",
        "1\tS2\t5",
        "1\tS1\t7",
        "2\tS1\t3",
        "3\tS2\t4",
    ]


def test_every_non_zero_cell_is_exactly_one_row(tmp_path: Path) -> None:
    _, occurrences = run_split(tmp_path, table_text(SAMPLES, ROWS))
    cells = {
        (row[0], sample, value)
        for row in ROWS
        for sample, value in zip(SAMPLES, row[13:])
        if value != "0"
    }
    rows = [tuple(line.split("\t")) for line in occurrences[1:]]
    assert len(rows) == len(set(rows))
    assert set(rows) == cells


def test_header_only_table_gives_header_only_files(tmp_path: Path) -> None:
    clusters, occurrences = run_split(tmp_path, table_text(SAMPLES, []))
    assert clusters == ["\t".join(METADATA)]
    assert occurrences == ["OTU\tsample\tabundance"]


def test_table_without_sample_columns(tmp_path: Path) -> None:
    rows = [metadata_row("1", "1", "aa01")]
    clusters, occurrences = run_split(tmp_path, table_text([], rows))
    assert clusters == ["\t".join(METADATA), "\t".join(rows[0])]
    assert occurrences == ["OTU\tsample\tabundance"]
