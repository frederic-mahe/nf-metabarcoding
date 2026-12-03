"""``bin/cluster_cleaver.py`` lists the global seeds it replaced.

`[S145]` (D31): besides ``.stats2``, ``.swarms2`` and ``.fas2``, the
cleaver writes ``<basename>_<sfx>.cleaved``: the global seed of each
cluster it cleaved, one name per line, in struct-file order, whether
or not the root sub-cluster keeps that name. The post-cleave chimera
search drops those records from the pre-cleave representatives.
"""

# COVERAGE: [S145]

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "cluster_cleaver.py"

# Two cleaved clusters (aa01 + bb01, cc01 + dd01) and an uncleaved
# singleton cluster (ee01). bb01 and dd01 are per-sample seeds in one
# of three samples, above the 0.05 x 3 threshold.
TWO_CLUSTERS = {
    "fasta": (
        ">aa01;size=15\nAAAAAAAAAA\n"
        ">bb01;size=14\nAAAAATAAAA\n"
        ">cc01;size=9\nCCCCCCCCCC\n"
        ">dd01;size=8\nCCCCCGCCCC\n"
        ">ee01;size=5\nGGGGGGGGGG\n"
    ),
    "global_stats": (
        "2\t29\taa01\t15\t0\t1\t1\n"
        "2\t17\tcc01\t9\t0\t1\t1\n"
        "1\t5\tee01\t5\t0\t0\t0\n"
    ),
    "struct": "aa01\tbb01\t1\t1\t1\ncc01\tdd01\t1\t2\t1\n",
    "swarms": (
        "aa01;size=15 bb01;size=14\n"
        "cc01;size=9 dd01;size=8\n"
        "ee01;size=5\n"
    ),
    "per_sample_stats": (
        "s1\t2\t20\taa01\t15\t0\t1\t1\n"
        "s2\t1\t14\tbb01\t14\t0\t0\t0\n"
        "s3\t1\t9\tcc01\t9\t0\t0\t0\n"
        "s3\t1\t8\tdd01\t8\t0\t0\t0\n"
        "s3\t1\t5\tee01\t5\t0\t0\t0\n"
    ),
}

# The root sub-cluster is led by aa, not by the global seed gg (the
# GRAFT_TIE case of test_cluster_cleaver_representative.py, [S144]).
GRAFT_TIE = {
    "fasta": (
        ">aa;size=3\nAAAAAAAAAA\n"
        ">gg;size=3\nAAAAAAAAAG\n"
        ">ss;size=2\nAAAAAAAACG\n"
        ">tt;size=1\nAAAAAAAAAT\n"
    ),
    "global_stats": "4\t9\tgg\t3\t1\t1\t1\n",
    "struct": "gg\tss\t1\t1\t1\ngg\ttt\t2\t1\t1\naa\ttt\t1\t1\t1\n",
    "swarms": "gg;size=3 aa;size=3 ss;size=2 tt;size=1\n",
    "per_sample_stats": (
        "s1\t1\t3\tgg\t3\t0\t0\t0\n"
        "s2\t1\t2\tss\t2\t0\t0\t0\n"
    ),
}

# Only global seeds are per-sample seeds: nothing is cleaved.
NOTHING_CLEAVED = dict(
    TWO_CLUSTERS,
    per_sample_stats=(
        "s1\t2\t29\taa01\t15\t0\t1\t1\n"
        "s2\t2\t17\tcc01\t9\t0\t1\t1\n"
    ),
)

NAMES = {
    "fasta": "toy.fas",
    "global_stats": "toy_1f.stats",
    "struct": "toy_1f.struct",
    "swarms": "toy_1f.swarms",
    "per_sample_stats": "toy_per_sample.stats",
}


def _cleave(tmp_path: Path, case: dict[str, str], *extra: str) -> None:
    """Run the cleaver in ``tmp_path`` on ``case``."""
    command = [sys.executable, str(SCRIPT), "--percentage", "0.05"]
    for option, text in case.items():
        (tmp_path / NAMES[option]).write_text(text)
        command += [f"--{option}", str(tmp_path / NAMES[option])]
    subprocess.run(command + list(extra), cwd=tmp_path, check=True,
                   capture_output=True)


def test_lists_the_global_seed_of_each_cleaved_cluster(
    tmp_path: Path,
) -> None:
    # struct order; the uncleaved ee01 is not listed
    _cleave(tmp_path, TWO_CLUSTERS)
    assert (tmp_path / "toy_1f.cleaved").read_text() == "aa01\ncc01\n"


def test_lists_the_global_seed_when_another_member_leads_the_root(
    tmp_path: Path,
) -> None:
    _cleave(tmp_path, GRAFT_TIE)
    headers = [line for line in
               (tmp_path / "toy_1f_representatives.fas2")
               .read_text().splitlines() if line.startswith(">")]
    assert headers == [">aa;size=7", ">ss;size=2"]  # [S144]
    assert (tmp_path / "toy_1f.cleaved").read_text() == "gg\n"


def test_writes_an_empty_list_when_nothing_is_cleaved(
    tmp_path: Path,
) -> None:
    _cleave(tmp_path, NOTHING_CLEAVED)
    assert (tmp_path / "toy_1f_representatives.fas2").read_text() == ""
    assert (tmp_path / "toy_1f.cleaved").read_text() == ""


def test_list_name_follows_the_fastidious_suffix(tmp_path: Path) -> None:
    _cleave(tmp_path, TWO_CLUSTERS, "--no-fastidious")
    assert (tmp_path / "toy_1.cleaved").read_text() == "aa01\ncc01\n"
    assert not (tmp_path / "toy_1f.cleaved").exists()


def test_out_cleaved_sets_the_list_path(tmp_path: Path) -> None:
    _cleave(tmp_path, TWO_CLUSTERS, "--out-cleaved",
            str(tmp_path / "replaced.txt"))
    assert (tmp_path / "replaced.txt").read_text() == "aa01\ncc01\n"
    assert not (tmp_path / "toy_1f.cleaved").exists()
