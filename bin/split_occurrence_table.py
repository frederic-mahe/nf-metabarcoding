#!/usr/bin/env python3
"""Split an occurrence table into a cluster table and a long-form table.

With ``--split_occurrence_table`` ([S15]), Part B publishes two files
in place of its single occurrence table:

* ``--clusters``: the 13 metadata columns (``OTU`` to ``references``),
  one row per OTU, in the order of the single table;
* ``--occurrences``: the header ``OTU``, ``sample``, ``abundance`` and
  one row per non-zero sample cell, row by row, sample columns left to
  right. Zero cells are left out, so an empty sample has no row.

Tests: ``tests/python/test_split_occurrence_table.py``.
"""

import sys

if sys.version_info < (3, 10):
    sys.exit(
        "split_occurrence_table.py: Python >= 3.10 required, found "
        + sys.version.split()[0]
        + ". Enable a container or conda profile"
        + " (e.g. -profile apptainer)."
    )

import argparse  # noqa: E402
from typing import Optional, TextIO  # noqa: E402


METADATA_COLUMNS: int = 13  # OTU ... references
OCCURRENCES_HEADER: str = "OTU\tsample\tabundance"


def parse_args(argv: Optional[list[str]] = None) -> argparse.Namespace:
    """Parse arguments from the command line."""
    parser = argparse.ArgumentParser(
        description=(
            "Split an occurrence table into a cluster table and a "
            "long-form occurrence table."
        ),
    )
    parser.add_argument(
        "--table",
        required=True,
        help="occurrence table: 13 metadata columns, then samples",
    )
    parser.add_argument(
        "--clusters",
        required=True,
        help="output: the 13 metadata columns",
    )
    parser.add_argument(
        "--occurrences",
        required=True,
        help="output: one OTU/sample/abundance row per non-zero cell",
    )
    return parser.parse_args(argv)


def split_table(
    table: TextIO,
    clusters: TextIO,
    occurrences: TextIO,
) -> None:
    """Write the two forms of ``table`` to ``clusters`` and ``occurrences``."""
    header = next(table).rstrip("\n").split("\t")
    samples = header[METADATA_COLUMNS:]
    print(*header[:METADATA_COLUMNS], sep="\t", file=clusters)
    print(OCCURRENCES_HEADER, file=occurrences)
    for line in table:
        cols = line.rstrip("\n").split("\t")
        otu = cols[0]
        print(*cols[:METADATA_COLUMNS], sep="\t", file=clusters)
        for sample, abundance in zip(samples, cols[METADATA_COLUMNS:]):
            if abundance != "0":
                print(otu, sample, abundance, sep="\t", file=occurrences)


def main(argv: Optional[list[str]] = None) -> int:
    args = parse_args(argv)
    with (
        open(args.table, encoding="utf-8", errors="surrogateescape") as table,
        open(
            args.clusters, "w", encoding="utf-8", errors="surrogateescape"
        ) as clusters,
        open(
            args.occurrences, "w", encoding="utf-8", errors="surrogateescape"
        ) as occurrences,
    ):
        split_table(table, clusters, occurrences)
    return 0


if __name__ == "__main__":
    sys.exit(main())
