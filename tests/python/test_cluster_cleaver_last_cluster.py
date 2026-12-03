"""``bin/cluster_cleaver.py`` cleaves the cluster of the last sub-seed.

`D29`: the legacy cleaver stopped reading the struct file on the line
after the last sub-seed, before saving the cluster that holds it. That
cluster was cleaved only when the sub-seed was its last struct line and
another cluster followed. These tests use a single global cluster:
seed ``aa01`` and sub-seed ``bb01`` (a per-sample seed in one of two
samples, above the 0.05 x 2 = 0.1 threshold).
"""

# COVERAGE: [S22]

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "cluster_cleaver.py"

# Amplicon names start with two hex characters: the script buckets
# names with ``int(name[0:2], 16)``.
FASTA = """\
>aa01;size=15
AAAAAAAAAA
>bb01;size=14
AAAAATAAAA
>cc01;size=1
AAAAATAAAC
"""

# sample1's seed is the global seed, sample2's is the sub-seed.
PER_SAMPLE_STATS = """\
sample1\t2\t14\taa01\t10\t0\t1\t1
sample2\t2\t15\tbb01\t10\t0\t1\t1
"""


def _cleave(
    tmp_path: Path, stats: str, struct: str, swarms: str
) -> tuple[str, str, str]:
    """Run the cleaver; return its ``.stats2``, ``.swarms2``, ``.fas2``."""
    inputs = {
        "fasta": ("toy.fas", FASTA),
        "global_stats": ("toy_1f.stats", stats),
        "struct": ("toy_1f.struct", struct),
        "swarms": ("toy_1f.swarms", swarms),
        "per_sample_stats": ("toy_per_sample.stats", PER_SAMPLE_STATS),
    }
    command = [sys.executable, str(SCRIPT), "--percentage", "0.05"]
    for option, (name, text) in inputs.items():
        (tmp_path / name).write_text(text)
        command += [f"--{option}", str(tmp_path / name)]
    subprocess.run(command, cwd=tmp_path, check=True, capture_output=True)
    return (
        (tmp_path / "toy_1f.stats2").read_text(),
        (tmp_path / "toy_1f.swarms2").read_text(),
        (tmp_path / "toy_1f_representatives.fas2").read_text(),
    )


def test_sub_seed_on_the_last_line_of_the_struct_file(tmp_path: Path) -> None:
    # The cluster ends the struct file: the legacy cleaver never saved it.
    stats2, swarms2, fas2 = _cleave(
        tmp_path,
        stats="2\t29\taa01\t15\t0\t1\t1\n",
        struct="aa01\tbb01\t1\t1\t1\n",
        swarms="aa01;size=15 bb01;size=14\n",
    )
    assert stats2 == (
        "1\t15\taa01\t15\t0\t0\t0\n"
        "1\t14\tbb01\t14\t0\t0\t0\n"
    )
    assert swarms2 == "aa01;size=15\nbb01;size=14\n"
    assert fas2 == ">aa01;size=15\nAAAAAAAAAA\n>bb01;size=14\nAAAAATAAAA\n"


def test_member_after_the_sub_seed_follows_its_father(tmp_path: Path) -> None:
    # A struct line follows the sub-seed's line in the same cluster, and
    # another cluster follows: the legacy cleaver stopped on that line
    # and dropped the split. cc01 is bb01's son, so it joins bb01.
    stats2, swarms2, fas2 = _cleave(
        tmp_path,
        stats="3\t30\taa01\t15\t0\t2\t2\n2\t4\tdd01\t3\t0\t1\t1\n",
        struct=(
            "aa01\tbb01\t1\t1\t1\n"
            "bb01\tcc01\t1\t1\t2\n"
            "dd01\tdd02\t1\t2\t1\n"
        ),
        swarms=(
            "aa01;size=15 bb01;size=14 cc01;size=1\n"
            "dd01;size=3 dd02;size=1\n"
        ),
    )
    # rows sorted by total abundance, then number of amplicons, desc;
    # column 5 counts singletons (cc01)
    assert stats2 == (
        "2\t15\tbb01\t14\t1\t0\t0\n"
        "1\t15\taa01\t15\t0\t0\t0\n"
    )
    assert swarms2 == "aa01;size=15\nbb01;size=14 cc01;size=1\n"
    assert fas2 == ">bb01;size=15\nAAAAATAAAA\n>aa01;size=15\nAAAAAAAAAA\n"
