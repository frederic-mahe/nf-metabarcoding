"""``bin/cluster_cleaver.py``: cases found by the D30 audit.

Each test writes a small global swarm result (stats, struct, swarms,
fasta) and per-sample stats, runs the cleaver, and checks its three
outputs. Amplicon names start with two hex-like characters, as sha1
names do. Struct lines with 2 differences are fastidious grafts:
``heavy<TAB>target<TAB>2`` followed by the light swarm's own line
``light_seed<TAB>target<TAB>1`` (swarm 3, ``-f``).
"""

# COVERAGE: [S22]

import subprocess
import sys
from pathlib import Path
from typing import Optional

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "bin" / "cluster_cleaver.py"
TABLE = REPO / "bin" / "build_filtered_contingency_table.py"
SEQUENCE = "ACGT" * 10


def _fasta(abundances: dict[str, int]) -> str:
    """Global fasta, by decreasing abundance, one line per sequence."""
    ordered = sorted(abundances.items(), key=lambda x: (-x[1], x[0]))
    return "".join(f">{name};size={n}\n{SEQUENCE}\n" for name, n in ordered)


def _run(
    tmp_path: Path,
    *,
    stats: str,
    struct: str,
    swarms: str,
    per_sample: str,
    fasta: str,
    percentage: float = 0.05,
    samples: Optional[int] = None,
) -> subprocess.CompletedProcess:
    files = {
        "global_stats": ("g_1f.stats", stats),
        "struct": ("g_1f.struct", struct),
        "swarms": ("g_1f.swarms", swarms),
        "per_sample_stats": ("per_sample.stats", per_sample),
        "fasta": ("g.fas", fasta),
    }
    command = [sys.executable, str(SCRIPT), "--percentage", str(percentage)]
    if samples is not None:
        command += ["--samples", str(samples)]
    for option, (name, text) in files.items():
        (tmp_path / name).write_text(text)
        command += [f"--{option}", str(tmp_path / name)]
    return subprocess.run(command, cwd=tmp_path, capture_output=True,
                          text=True)


def _outputs(tmp_path: Path) -> tuple[str, str, str]:
    return (
        (tmp_path / "g_1f.stats2").read_text(),
        (tmp_path / "g_1f.swarms2").read_text(),
        (tmp_path / "g_1f_representatives.fas2").read_text(),
    )


# ---------------------------------------------------------------------------
# sub-cluster membership: grafts, orphans, nesting
# ---------------------------------------------------------------------------

GRAFT_TARGET = dict(
    # cluster gg: gg (20) -[graft]- tt (1) - ll (1); tt and ll are both
    # per-sample seeds (possible with --min_cluster_size 0)
    stats="3\t22\tgg\t20\t2\t1\t1\n",
    struct="gg\ttt\t2\t1\t1\nll\ttt\t1\t1\t1\n",
    swarms="gg;size=20 ll;size=1 tt;size=1\n",
    per_sample=(
        "s1\t1\t20\tgg\t20\t0\t0\t0\n"
        "s2\t1\t1\ttt\t1\t1\t0\t0\n"
        "s3\t1\t1\tll\t1\t1\t0\t0\n"
    ),
    fasta=_fasta({"gg": 20, "ll": 1, "tt": 1}),
)


def test_graft_target_sub_seed_keeps_every_amplicon(tmp_path: Path) -> None:
    # D30 item 2 (B3): tt is met twice as a son; ll must not be lost.
    result = _run(tmp_path, **GRAFT_TARGET)
    assert result.returncode == 0, result.stderr
    stats2, swarms2, _ = _outputs(tmp_path)
    assert swarms2 == "gg;size=20\ntt;size=1\nll;size=1\n"
    assert stats2 == (
        "1\t20\tgg\t20\t0\t0\t0\n"
        "1\t1\tll\t1\t1\t0\t0\n"
        "1\t1\ttt\t1\t1\t0\t0\n"
    )


def test_sub_seed_met_only_as_a_father_is_split_off(tmp_path: Path) -> None:
    # D30 item 3 (B4): ab, the light swarm's seed, is never a son.
    result = _run(
        tmp_path,
        stats="3\t22\tgg\t20\t2\t0\t0\n",
        struct="gg\tll\t2\t1\t1\nab\tll\t1\t1\t1\n",
        swarms="gg;size=20 ab;size=1 ll;size=1\n",
        per_sample=(
            "s1\t1\t20\tgg\t20\t0\t0\t0\n"
            "s2\t2\t2\tab\t1\t2\t1\t1\n"
        ),
        fasta=_fasta({"gg": 20, "ab": 1, "ll": 1}),
    )
    assert result.returncode == 0, result.stderr
    stats2, swarms2, _ = _outputs(tmp_path)
    # ll's path to gg holds no sub-seed: it stays with gg
    assert swarms2 == "gg;size=20 ll;size=1\nab;size=1\n"
    assert stats2 == (
        "2\t21\tgg\t20\t1\t0\t0\n"
        "1\t1\tab\t1\t1\t0\t0\n"
    )


def test_orphan_light_seed_joins_the_sub_cluster_of_its_target(
    tmp_path: Path,
) -> None:
    # Ordinary graft: light swarm ll + tt grafted on gg through tt; the
    # sub-seed ss is elsewhere, so ll and tt stay with gg.
    result = _run(
        tmp_path,
        stats="4\t27\tgg\t20\t2\t1\t1\n",
        struct="gg\tss\t1\t1\t1\ngg\ttt\t2\t1\t1\nll\ttt\t1\t1\t1\n",
        swarms="gg;size=20 ss;size=5 ll;size=1 tt;size=1\n",
        per_sample=(
            "s1\t1\t20\tgg\t20\t0\t0\t0\n"
            "s2\t1\t5\tss\t5\t0\t0\t0\n"
        ),
        fasta=_fasta({"gg": 20, "ss": 5, "ll": 1, "tt": 1}),
    )
    assert result.returncode == 0, result.stderr
    stats2, swarms2, _ = _outputs(tmp_path)
    assert swarms2 == "gg;size=20 ll;size=1 tt;size=1\nss;size=5\n"
    assert stats2 == (
        "3\t22\tgg\t20\t2\t0\t0\n"
        "1\t5\tss\t5\t0\t0\t0\n"
    )


def test_nested_and_several_sub_seeds(tmp_path: Path) -> None:
    # s1 and s3 hang from gg, s2 from s1 (nested), zz from s2.
    result = _run(
        tmp_path,
        stats="5\t67\tgg\t31\t1\t3\t3\n",
        struct=(
            "gg\ts1\t1\t1\t1\n"
            "gg\ts3\t1\t1\t1\n"
            "s1\ts2\t1\t1\t2\n"
            "s2\tzz\t1\t1\t3\n"
        ),
        swarms="gg;size=31 s1;size=15 s3;size=8 s2;size=12 zz;size=1\n",
        per_sample=(
            "a1\t2\t32\tgg\t30\t0\t1\t1\n"
            "a2\t2\t15\ts1\t12\t0\t1\t1\n"
            "a3\t3\t11\ts2\t9\t2\t1\t1\n"
            "a4\t2\t9\ts3\t8\t1\t1\t1\n"
        ),
        fasta=_fasta({"gg": 31, "s1": 15, "s2": 12, "s3": 8, "zz": 1}),
    )
    assert result.returncode == 0, result.stderr
    stats2, swarms2, fas2 = _outputs(tmp_path)
    assert swarms2 == (
        "gg;size=31\ns1;size=15\ns3;size=8\ns2;size=12 zz;size=1\n"
    )
    assert stats2 == (
        "1\t31\tgg\t31\t0\t0\t0\n"
        "1\t15\ts1\t15\t0\t0\t0\n"
        "2\t13\ts2\t12\t1\t0\t0\n"
        "1\t8\ts3\t8\t0\t0\t0\n"
    )
    assert [h for h in fas2.splitlines() if h.startswith(">")] == [
        ">gg;size=31", ">s1;size=15", ">s2;size=13", ">s3;size=8",
    ]


def test_cluster_without_a_sub_seed_is_not_written(tmp_path: Path) -> None:
    # D30 item 4 (B5): the only per-sample seed is the global seed.
    result = _run(
        tmp_path,
        stats="3\t3\taa\t1\t3\t2\t2\n",
        struct="aa\tbb\t1\t1\t1\nbb\tcc\t1\t1\t2\n",
        swarms="aa;size=1 bb;size=1 cc;size=1\n",
        per_sample="s1\t3\t3\taa\t1\t3\t2\t2\n",
        fasta=_fasta({"aa": 1, "bb": 1, "cc": 1}),
    )
    assert result.returncode == 0, result.stderr
    assert _outputs(tmp_path) == ("", "", "")


# ---------------------------------------------------------------------------
# threshold
# ---------------------------------------------------------------------------

ONE_SPLIT = dict(
    stats="2\t29\taa01\t15\t0\t1\t1\n",
    struct="aa01\tbb01\t1\t1\t1\n",
    swarms="aa01;size=15 bb01;size=14\n",
    fasta=_fasta({"aa01": 15, "bb01": 14}),
)


def _per_sample(seeds: list[str]) -> str:
    """One per-sample row per entry: sample i's seed is seeds[i]."""
    return "".join(
        f"x{i:03d}\t1\t10\t{seed}\t10\t0\t0\t0\n"
        for i, seed in enumerate(seeds)
    )


def _cleaved(tmp_path: Path, **kwargs) -> bool:
    result = _run(tmp_path, **ONE_SPLIT, **kwargs)
    assert result.returncode == 0, result.stderr
    return _outputs(tmp_path)[1] != ""


def test_seed_exactly_at_the_threshold_is_kept(tmp_path: Path) -> None:
    # 0.07 x 100 is 7.000000000000001 in floating point
    seeds = ["bb01"] * 7 + ["aa01"] * 93
    assert _cleaved(tmp_path, per_sample=_per_sample(seeds), percentage=0.07)


def test_seed_just_below_the_threshold_is_dropped(tmp_path: Path) -> None:
    seeds = ["bb01"] * 6 + ["aa01"] * 94
    assert not _cleaved(
        tmp_path, per_sample=_per_sample(seeds), percentage=0.07)


def test_empty_samples_count_through_samples_option(tmp_path: Path) -> None:
    # 10 samples with rows, 30 more without: 1 of 40 is below 5 %
    seeds = ["bb01"] + ["aa01"] * 9
    assert not _cleaved(
        tmp_path, per_sample=_per_sample(seeds), samples=40)


def test_without_samples_option_distinct_names_count(tmp_path: Path) -> None:
    # rows not grouped by sample: 2 samples, not 4 changes of name
    per_sample = (
        "p1\t1\t10\taa01\t10\t0\t0\t0\n"
        "p2\t1\t10\tbb01\t10\t0\t0\t0\n"
        "p1\t1\t3\tcc01\t3\t0\t0\t0\n"
        "p2\t1\t3\tdd01\t3\t0\t0\t0\n"
    )
    # bb01 in 1 of 2 samples: 0.5 >= 0.5
    assert _cleaved(tmp_path, per_sample=per_sample, percentage=0.5)


def test_blank_lines_in_per_sample_stats_are_skipped(tmp_path: Path) -> None:
    per_sample = (
        "\n"
        "p1\t1\t10\taa01\t10\t0\t0\t0\n"
        "\n"
        "p2\t1\t10\tbb01\t10\t0\t0\t0\n"
    )
    assert _cleaved(tmp_path, per_sample=per_sample, percentage=0.5)


# ---------------------------------------------------------------------------
# parsing and errors
# ---------------------------------------------------------------------------

def test_names_with_underscores_are_cleaved(tmp_path: Path) -> None:
    result = _run(
        tmp_path,
        stats="2\t29\taa_1\t15\t0\t1\t1\n",
        struct="aa_1\tbb_1\t1\t1\t1\n",
        swarms="aa_1;size=15 bb_1;size=14\n",
        per_sample=(
            "p1\t1\t10\taa_1\t10\t0\t0\t0\n"
            "p2\t1\t10\tbb_1\t10\t0\t0\t0\n"
        ),
        fasta=_fasta({"aa_1": 15, "bb_1": 14}),
    )
    assert result.returncode == 0, result.stderr
    assert _outputs(tmp_path)[1] == "aa_1;size=15\nbb_1;size=14\n"


def test_seed_missing_from_the_fasta_stops_with_a_message(
    tmp_path: Path,
) -> None:
    result = _run(
        tmp_path,
        **{**ONE_SPLIT, "fasta": _fasta({"aa01": 15})},
        per_sample=(
            "p1\t1\t10\taa01\t10\t0\t0\t0\n"
            "p2\t1\t10\tbb01\t10\t0\t0\t0\n"
        ),
    )
    assert result.returncode != 0
    assert "bb01" in result.stderr
    assert result.stdout == ""


# ---------------------------------------------------------------------------
# downstream contract: every read counted once in the occurrence table
# ---------------------------------------------------------------------------

def test_occurrence_table_counts_every_read_once(tmp_path: Path) -> None:
    # The graft-target case, run through the table builder as
    # build_occurrence_table.nf does (original files, then cleaved ones).
    result = _run(tmp_path, **GRAFT_TARGET)
    assert result.returncode == 0, result.stderr
    distribution = {("gg", "s1"): 20, ("tt", "s2"): 1, ("ll", "s3"): 1}
    (tmp_path / "g.distr").write_text("".join(
        f"{a}\t{s}\t{n}\n" for (a, s), n in distribution.items()))
    (tmp_path / "g.qual").write_text("".join(
        f"{a}\t0.0\t{len(SEQUENCE)}\n" for a in ("gg", "ll", "tt")))

    def cat(*names: str) -> Path:
        path = tmp_path / ("cat_" + names[0])
        path.write_text("".join((tmp_path / n).read_text() for n in names))
        return path

    # the original representatives: the seed of each global cluster
    (tmp_path / "reps.fas").write_text(f">gg;size=22\n{SEQUENCE}\n")
    representatives = cat("reps.fas", "g_1f_representatives.fas2")
    chimera = tmp_path / "chimera.uchime"
    # uchime rows: score, query, 15 unused columns, status N
    chimera.write_text("".join(
        "0.0\t" + header[1:] + "\t*" * 15 + "\tN\n"
        for header in representatives.read_text().splitlines()
        if header.startswith(">")
    ))
    table = subprocess.run(
        [sys.executable, str(TABLE),
         "--representatives", str(representatives),
         "--stats", str(cat("g_1f.stats", "g_1f.stats2")),
         "--swarms", str(cat("g_1f.swarms", "g_1f.swarms2")),
         "--chimera", str(chimera),
         "--quality", str(tmp_path / "g.qual"),
         "--distribution", str(tmp_path / "g.distr"),
         "--samples", "s1,s2,s3",
         "--max-ee", "1", "--min-abundance", "1", "--min-spread", "1"],
        capture_output=True, text=True,
    )
    assert table.returncode == 0, table.stderr
    rows = [line.split("\t") for line in table.stdout.splitlines()]
    header = rows[0]
    samples = [header.index(s) for s in ("s1", "s2", "s3")]
    total = header.index("total")
    for row in rows[1:]:
        assert int(row[total]) == sum(int(row[i]) for i in samples), row
    assert sum(int(row[total]) for row in rows[1:]) == sum(
        distribution.values())
    assert len(rows) - 1 == 3
