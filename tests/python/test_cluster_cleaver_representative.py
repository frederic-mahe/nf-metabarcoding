"""``bin/cluster_cleaver.py``: the representative of a sub-cluster.

`[S144]` (D30, item 1): a cleaved sub-cluster is led by its most
abundant member, ties broken by name, the order swarm uses to pick its
seeds. ``.stats2``, ``.swarms2`` and ``.fas2`` name the same amplicon.
The last two tests run the cleaver's output through
``build_filtered_contingency_table.py`` the way
``build_occurrence_table`` does (run-wide files first, cleaved files
last) and check that every read lands in exactly one OTU.
"""

# COVERAGE: [S144]

import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parents[2] / "bin"
CLEAVER = BIN / "cluster_cleaver.py"
TABLE = BIN / "build_filtered_contingency_table.py"

# one distinct sequence per amplicon, so a row's sequence names its
# representative
SEQUENCES = {
    name: "ACGT" * 9 + tail
    for name, tail in (("aa", "AAAA"), ("bb", "CCCC"), ("ff", "GGGG"),
                       ("gg", "TTTT"), ("ss", "ACAC"), ("tt", "GTGT"))
}

# Case 1, a network swarm 3.1.7 produces: gg (40 reads); ff (6) one
# difference from gg; bb (6) one difference from ff, two from gg, so
# bb hangs under ff although it sorts first. ff is a per-sample seed in
# s2 and s3 (2 of 4 samples, threshold 0.5 x 4 = 2); bb is one in s4
# only.
TIE = {
    "stats": "3\t52\tgg\t40\t0\t2\t2\n",
    "struct": "gg\tff\t1\t1\t1\nff\tbb\t1\t1\t2\n",
    "swarms": "gg;size=40 ff;size=6 bb;size=6\n",
    "per_sample": (
        "s1\t1\t20\tgg\t20\t0\t0\t0\n"
        "s2\t2\t4\tff\t3\t1\t1\t1\n"
        "s3\t2\t4\tff\t3\t1\t1\t1\n"
        "s4\t1\t20\tgg\t20\t0\t0\t0\n"
        "s4\t1\t4\tbb\t4\t0\t0\t0\n"
    ),
    "percentage": 0.5,
    "distribution": (
        "gg\ts1\t20\ngg\ts4\t20\n"
        "ff\ts2\t3\nff\ts3\t3\n"
        "bb\ts2\t1\nbb\ts3\t1\nbb\ts4\t4\n"
    ),
}

# The root sub-cluster's leader is not the global seed: gg (3 reads)
# is the global seed; the light swarm aa (3) + tt (1) is grafted on gg
# through tt; aa ties with gg and sorts first. ss (2), a per-sample
# seed in s2, is the sub-seed. Rare in real runs: a light swarm holds
# fewer than 3 reads with swarm's default boundary.
GRAFT_TIE = {
    "stats": "4\t9\tgg\t3\t1\t1\t1\n",
    "struct": "gg\tss\t1\t1\t1\ngg\ttt\t2\t1\t1\naa\ttt\t1\t1\t1\n",
    "swarms": "gg;size=3 aa;size=3 ss;size=2 tt;size=1\n",
    "per_sample": (
        "s1\t1\t3\tgg\t3\t0\t0\t0\n"
        "s2\t1\t2\tss\t2\t0\t0\t0\n"
    ),
    "percentage": 0.05,
    "distribution": "gg\ts1\t3\naa\ts1\t3\ntt\ts1\t1\nss\ts2\t2\n",
}


def _abundances(swarms: str) -> dict[str, int]:
    return {
        name: int(size)
        for name, _, size in (token.rpartition(";size=")
                              for token in swarms.split())
    }


def _cleave(
    tmp_path: Path,
    *,
    stats: str,
    struct: str,
    swarms: str,
    per_sample: str,
    percentage: float,
    **_: str,
) -> tuple[str, str, list[str]]:
    """Run the cleaver; return .stats2, .swarms2 and the .fas2 headers."""
    fasta = "".join(
        f">{name};size={n}\n{SEQUENCES[name]}\n"
        for name, n in sorted(_abundances(swarms).items(),
                              key=lambda x: (-x[1], x[0])))
    files = {
        "global_stats": ("g_1f.stats", stats),
        "struct": ("g_1f.struct", struct),
        "swarms": ("g_1f.swarms", swarms),
        "per_sample_stats": ("per_sample.stats", per_sample),
        "fasta": ("g.fas", fasta),
    }
    command = [sys.executable, str(CLEAVER), "--percentage", str(percentage)]
    for option, (name, text) in files.items():
        (tmp_path / name).write_text(text)
        command += [f"--{option}", str(tmp_path / name)]
    subprocess.run(command, cwd=tmp_path, check=True, capture_output=True)
    headers = [line for line in
               (tmp_path / "g_1f_representatives.fas2").read_text()
               .splitlines() if line.startswith(">")]
    return (
        (tmp_path / "g_1f.stats2").read_text(),
        (tmp_path / "g_1f.swarms2").read_text(),
        headers,
    )


def _leaders(stats2: str, swarms2: str, headers: list[str]) -> None:
    """The three files name the same leader for each sub-cluster."""
    from_stats = sorted(line.split("\t")[2] for line in stats2.splitlines())
    from_swarms = sorted(line.split(";size=")[0]
                         for line in swarms2.splitlines())
    from_fasta = sorted(h[1:].split(";size=")[0] for h in headers)
    assert from_stats == from_swarms == from_fasta


def _uchime(labels: list[str]) -> str:
    """Minimal uchime_denovo rows: label in column 2, status N in 18."""
    rows = []
    for label in labels:
        cols = ["0"] * 18
        cols[1] = label
        cols[17] = "N"
        rows.append("\t".join(cols))
    return "\n".join(rows) + "\n"


def _table(tmp_path: Path, case: dict) -> list[dict[str, str]]:
    """Cleave ``case``, then build the table as build_occurrence_table."""
    _cleave(tmp_path, **case)
    abundances = _abundances(case["swarms"])
    seed, mass = case["stats"].split("\t")[2], case["stats"].split("\t")[1]
    cleaved = [line.split("\t") for line in
               (tmp_path / "g_1f.stats2").read_text().splitlines()]
    inputs = {
        "representatives": (
            f">{seed};size={mass}\n{SEQUENCES[seed]}\n"
            + (tmp_path / "g_1f_representatives.fas2").read_text()),
        "stats": case["stats"] + (tmp_path / "g_1f.stats2").read_text(),
        "swarms": case["swarms"] + (tmp_path / "g_1f.swarms2").read_text(),
        "chimera": (
            _uchime([f"{seed};size={mass}"])
            + _uchime([f"{row[2]};size={row[1]}" for row in cleaved])),
        "quality": "".join(f"{name}\t0.0\t40\n" for name in abundances),
        "distribution": case["distribution"],
    }
    command = [sys.executable, str(TABLE), "--min-abundance", "1"]
    for option, text in inputs.items():
        (tmp_path / option).write_text(text)
        command += [f"--{option}", str(tmp_path / option)]
    result = subprocess.run(command, cwd=tmp_path, check=True,
                            capture_output=True, text=True)
    lines = result.stdout.splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def test_a_member_tied_with_the_sub_seed_leads_if_it_sorts_first(
    tmp_path: Path,
) -> None:
    stats2, swarms2, headers = _cleave(tmp_path, **TIE)
    assert swarms2 == "gg;size=40\nbb;size=6 ff;size=6\n"
    assert stats2 == (
        "1\t40\tgg\t40\t0\t0\t0\n"
        "2\t12\tbb\t6\t0\t0\t0\n"
    )
    assert headers == [">gg;size=40", ">bb;size=12"]
    _leaders(stats2, swarms2, headers)


def test_a_grafted_member_that_outnumbers_the_sub_seed_leads(
    tmp_path: Path,
) -> None:
    # sub-seed ss (1 read); light swarm aa (2) + tt (1) grafted on ss
    # through tt, so aa joins ss's sub-cluster and outnumbers it
    stats2, swarms2, headers = _cleave(
        tmp_path,
        stats="4\t24\tgg\t20\t2\t1\t1\n",
        struct="gg\tss\t1\t1\t1\nss\ttt\t2\t1\t2\naa\ttt\t1\t1\t1\n",
        swarms="gg;size=20 ss;size=1 aa;size=2 tt;size=1\n",
        per_sample=(
            "s1\t1\t20\tgg\t20\t0\t0\t0\n"
            "s2\t1\t1\tss\t1\t1\t0\t0\n"
        ),
        percentage=0.05,
    )
    assert swarms2 == "gg;size=20\naa;size=2 ss;size=1 tt;size=1\n"
    assert stats2 == (
        "1\t20\tgg\t20\t0\t0\t0\n"
        "3\t4\taa\t2\t2\t0\t0\n"
    )
    assert headers == [">gg;size=20", ">aa;size=4"]
    _leaders(stats2, swarms2, headers)


def test_a_grafted_member_tied_with_the_global_seed_leads_the_root(
    tmp_path: Path,
) -> None:
    stats2, swarms2, headers = _cleave(tmp_path, **GRAFT_TIE)
    assert swarms2 == "aa;size=3 gg;size=3 tt;size=1\nss;size=2\n"
    assert stats2 == (
        "3\t7\taa\t3\t1\t0\t0\n"
        "1\t2\tss\t2\t0\t0\t0\n"
    )
    assert headers == [">aa;size=7", ">ss;size=2"]
    _leaders(stats2, swarms2, headers)


def test_table_root_led_by_the_global_seed_replaces_the_cluster(
    tmp_path: Path,
) -> None:
    rows = _table(tmp_path, TIE)
    assert [(r["amplicon"], r["total"]) for r in rows] == [
        ("gg", "40"), ("bb", "12")]
    assert [[r[s] for s in ("s1", "s2", "s3", "s4")] for r in rows] == [
        ["20", "0", "0", "20"], ["0", "4", "4", "4"]]
    assert [r["sequence"] for r in rows] == [
        SEQUENCES["gg"], SEQUENCES["bb"]]


def test_table_root_led_by_another_member_drops_the_global_seed_row(
    tmp_path: Path,
) -> None:
    # the run-wide gg row (9 reads) must not survive next to aa's
    rows = _table(tmp_path, GRAFT_TIE)
    assert [(r["amplicon"], r["total"]) for r in rows] == [
        ("aa", "7"), ("ss", "2")]
    assert [[r["s1"], r["s2"]] for r in rows] == [["7", "0"], ["0", "2"]]
    assert [r["sequence"] for r in rows] == [
        SEQUENCES["aa"], SEQUENCES["ss"]]
