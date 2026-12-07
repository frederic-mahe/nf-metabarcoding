# Contributing to nf-metabarcoding

This file is for developers (and AI agents) working on the pipeline
itself. To *use* the pipeline, start with [`README.md`](README.md).

Authoritative documents:

- [`SPECIFICATIONS.md`](SPECIFICATIONS.md) — what the workflow must
  do, with stable `[Sxx]` IDs (single source of truth)
- [`DECISIONS.md`](DECISIONS.md) — open questions that block one or
  more `[Sxx]` IDs
- [`tests/README.md`](tests/README.md) — how to run the suite, the TDD
  workflow and the pending-test convention
- [`tests/COVERAGE.md`](tests/COVERAGE.md) — `[Sxx]` → test mapping
- [`CHANGELOG.md`](CHANGELOG.md) — what changed in each release
- [`CLAUDE.md`](CLAUDE.md) — working rules for AI agents (TDD cycle,
  branching, bash and python conventions)


## Project layout

```
main.nf                <- entry workflow + fetch / Part B/C standalone routers
nextflow.config        <- manifest, parameter defaults, profiles
nextflow_schema.json   <- parameter schema (nf-schema validation + --help)
nf-test.config         <- nf-test wiring
modules/local/         <- one .nf per process; functions.nf holds the
                          Groovy helpers (normalize_path, validate_params, ...)
subworkflows/local/    <- part_a / part_b / part_c / fetch subworkflow wiring
SPECIFICATIONS.md      <- behaviour spec (single source of truth)
DECISIONS.md           <- open spec questions blocking [Sxx] IDs
tests/
  README.md            <- how to run the tests
  COVERAGE.md          <- [Sxx] -> test mapping
  coverage-gate.sh     <- audit script (run in CI)
  main.nf.test         <- workflow-level test
  functions/           <- .nf.test for the Groovy helpers
  processes/           <- one .nf.test per process (mirrors modules/local)
  data/
    README.md          <- description of each fixture
    generate.sh        <- reproducible fixture generation
```


## Prerequisites

On top of the [runtime prerequisites](README.md#prerequisites),
running the test suite and the linters requires:

- `nf-test >= 0.9.0` (install with
  `curl -fsSL https://code.askimed.com/install/nf-test | bash`)
- `bats >= 1.10` (install with `apt-get install bats` or from
  [bats-core](https://github.com/bats-core/bats-core)) — for
  `tests/bin/*.bats`
- `python >= 3.10` with `pytest` — for `tests/python/test_*.py`
- `flake8` — lints `bin/*.py`
- `shellcheck` — lints `bin/*.sh`


## How to test

```bash
# generate test fixtures (one-time)
bash tests/data/generate.sh

# run the CI-tagged tests (pending tests excluded)
nf-test test --tag ci

# run a single test file
nf-test test tests/processes/part_a/merge_fastq_pairs.nf.test

# audit spec <-> test coverage
bash tests/coverage-gate.sh
```

To run the pipeline itself on the bundled fixtures
(`paired_merge_ok` matches canonical row 7 — no `--fastq_pattern`
needed):

```bash
nextflow run main.nf \
    --fastq_folder  tests/data \
    --outdir        results \
    --threads       1
```

To validate the whole Part A→B→C **wiring** without installing any tool
or staging real data — handy as a first check on a new machine/cluster —
run the pipeline in stub mode (`[S85]`); every process ships a `stub:`
that produces placeholder outputs:

```bash
nextflow run main.nf -profile demo -stub-run   # seconds, no vsearch/swarm/cutadapt/mumu
```

See [`tests/README.md`](tests/README.md) for the TDD workflow and the
pending-test convention.


## Cleaning up after tests

On top of the [run clean-up](README.md#cleaning-up-after-a-run), the
test runners leave some state behind:

```bash
# published outputs land in --fastq_folder; remove them from the
# bundled fixture dir after demo runs
rm -f tests/data/*.fas tests/data/*.qual tests/data/*.stats

# nf-test runs
rm -rf .nf-test/ .nf-test.log

# pytest cache
rm -rf .pytest_cache/ tests/python/__pycache__/
```


## Releasing

The version number lives in two files that must be kept in sync:
[`nextflow.config`](nextflow.config) (`manifest.version`) and
[`CITATION.cff`](CITATION.cff) (`version:`). When bumping, update
both and also refresh `CITATION.cff`'s `date-released`. CI enforces
that the two versions match (`[S77]`,
`tests/python/test_version_sync.py`), so a half-finished bump fails the
build rather than shipping.

The "Try it" section of [`README.md`](README.md) pins the release in
its `nextflow run frederic-mahe/nf-metabarcoding -r vX.Y.Z` examples:
bump that tag too once the new release is tagged. CI does not check it.


## Status

The authoritative, per-specification status lives in
[`tests/COVERAGE.md`](tests/COVERAGE.md) (each `[Sxx]` ID → its
test(s) → `done` / `TODO` / `blocked`), and what each release added is
in [`CHANGELOG.md`](CHANGELOG.md).

Planned / not yet done:

- Multiplexed-input subworkflow (demultiplexing is out of scope,
  `[S16]`)
- Reference database auto-deduction from primers
- Force-rerun controls (see "Re-run policy" below)


## Re-run policy

These inputs should trigger a complete or partial re-run when they
change (currently a developer note — not yet enforced by the
workflow):

- new versions of `vsearch`, `cutadapt`, `swarm`
- new versions of external python scripts
- new version of the reference database
- new set of fastq files
- user-requested global or partial re-run
