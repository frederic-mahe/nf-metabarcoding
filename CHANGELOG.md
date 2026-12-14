# Changelog

All notable changes to `nf-metabarcoding` are documented here. The
format follows [Keep a Changelog](https://keepachangelog.com/), and the
project adheres to [Semantic Versioning](https://semver.org/). The
version here must match `manifest.version` in
[`nextflow.config`](nextflow.config) and `version` in
[`CITATION.cff`](CITATION.cff) (enforced by `[S77]` / `[S80]`).

## [Unreleased]

## [0.11.0] - 2026-12-14

### Added

- `bigouest` cluster profile (`-profile bigouest,singularity`): the
  ABiMS Roscoff cluster is now part of bigouest. Values checked on the
  cluster on 2026-12-14: 510 usable cores and 1450 GB per task (one
  `cpu` node), `fast` (≤ 1 d) or `long` partition by wall-time, no
  `bigmem` partition, binds `/shared` and `/scratch`;
  `--slurm_account` stays mandatory (`[S87]`, `[S92]`).

### Removed

- The `abims` profile: use `-profile bigouest` instead (`[S87]`).

## [0.10.0] - 2026-12-14

### Added

- `--split_occurrence_table` publishes Part B's occurrence table as
  two files instead of `<basename>_table.tsv`:
  `<basename>_clusters.tsv`, the per-OTU metadata, and
  `<basename>_occurrences.tsv`, one `OTU`, `sample`, `abundance` row
  for each non-zero count. The shadow path is split the same way. Part
  C then publishes `<basename>_clusters_assigned.tsv` instead of
  `<basename>_table_assigned.tsv`, and a standalone Part C run reads a
  `_clusters.tsv` given with the flag; the two must agree, and the
  file must have the 13 metadata columns (`D05`, `[S15]`, `[S146]`).

### Changed

- Require `mumu` 1.2.0: the exact pins in `environment.yml` and the CI
  workflow (`.github/workflows/test.yml`) move from `1.1.4` to `1.2.0`
  (`[S69]`). mumu 1.2.0 stops with an error on invalid abundance or
  similarity values that 1.1.4 read silently, and parses the OTU table
  about 1.2 times faster.
- Under `-profile slurm`, the whole-dataset Part B steps (global
  dereplication and clustering, both chimera searches, the
  all-vs-all search, mumu, occurrence-table assembly and the optional
  reclustering) now ask for a multiple of the size of the files they
  receive (at least 2 GB, times the attempt number on retries), with
  multiples measured on 22 runs. Until now they asked for a multiple
  of `--dataset_size_gb`, a value nobody could measure precisely, or
  for 16 to 64 GB when it was unset. The shadow-path clustering gets
  its own multiple (8×), and the post-cleaving chimera search, which
  had the default 4 GB, now follows its input too. The startup
  warning for an unset `--dataset_size_gb` is gone (`D32`, `[S79]`).

### Deprecated

- `--dataset_size_gb` still works, and still sets the memory of the
  whole-dataset Part B steps, but logs a warning: leave it unset, the
  memory now follows the input files (`D32`, `[S147]`).

## [0.9.0] - 2026-12-03

### Added

- Part B now warns when the occurrence-table filter keeps no cluster
  (`occurrence table is empty, details in .nextflow.log`). The log
  file gives how many clusters each filter rejected (chimera status,
  `--max_ee`, `--min_abundance` / `--min_spread`). Until now, such a
  run ended without any error and with no taxonomic assignment, which
  happens with noisy reads such as Nanopore (`D24`, `[S135]`).
- The run stops right after start when vsearch is older than 2.32.0,
  missing, or reports no readable version, and suggests a conda or
  container profile. Older versions abort on quality scores above 41,
  common in Nanopore and PacBio HiFi reads (`D25`, `[S136]`).
- `--skip_mumu` turns off the mumu post-clustering curation, for mock
  communities and other runs where nearly every OTU is found in every
  sample. The occurrence table keeps its format, and the curation log
  says that mumu was skipped. `--similar_id`, `--similar_query_cov`
  and `--similar_maxhits` must then stay at their defaults (`D26`,
  `[S137]`, `[S138]`).
- Part B warns when a run has fewer than three samples, since mumu then
  merges similar OTUs almost systematically, and points to
  `--skip_mumu` (`D27`, `[S140]`).
- `--skip_trimming` skips the primer trimming step. It replaces
  `--no_trimming` (`D26`, `[S139]`).
- `execution_trace.txt` now also records each task's requested
  wall-time (`time` column, next to `memory`), so a task's `realtime`
  can be compared with its limit from the trace alone (`[S84]`).

### Changed

- Under `-profile slurm`, stampa and sintax now ask for 4× the
  uncompressed size of their own reference (at least 2 GB, times the
  attempt number on retries), measured when the reference is checked. Until now, one
  `--reference_size_gb` value sized both, so a large sintax reference
  next to a small stampa one ran out of memory on the first attempt.
  The startup warning for an unset `--reference_size_gb` is gone
  (`D28`, `[S79]`, `[S141]`).

- With `--pool_fastq_by_folder`, when no subfolder holds fastq files
  but a scanned folder holds some directly (`--fastq_folder` pointed
  at `fastq_pass/barcode09` instead of `fastq_pass/`), the discovery
  error now ends with a hint to point `--fastq_folder` at the parent
  folder (`[S128]`).

### Deprecated

- `--no_trimming` still works but logs a warning; use `--skip_trimming`
  instead. Giving both flags with different values stops the run
  (`[S139]`).
- `--reference_size_gb` still works, and still sets the memory of the
  taxonomic assignment, but logs a warning: leave it unset, the memory
  now follows the reference file (`D28`, `[S142]`).

### Fixed

- Cleaving now splits the cluster that holds the last sub-seed. The
  cleaver used to stop reading before saving that cluster, so in most
  runs one sub-seed stayed merged into its global seed: two amplicons
  one nucleotide apart, each dominant in a different sample, came out
  as one OTU (`D29`, `[S22]`, `[S143]`).
- Cleaving (`D30`, `[S22]`):
  - a sub-seed is no longer lost when it is the target of a graft or
    appears only as a father in the struct file (possible with
    `--min_cluster_size` at most 1); before, one amplicon could drop
    out of the cleaved cluster, and the occurrence table's `total` no
    longer matched its sample columns;
  - a cluster without a real sub-seed is no longer written out
    unsplit;
  - `--percentage` now counts every sample of the run, empty ones
    included, and a seed exactly at the threshold is kept
    (`0.07 × 100` was `7.000000000000001`);
  - amplicon names holding `_` are cleaved, blank lines in the
    per-sample stats are skipped, and a missing seed sequence is
    reported in the cleaving log.
- A cleaved sub-cluster is now led by its most abundant member, ties
  broken by name, the order swarm uses for its seeds. The
  sub-cluster's `.stats2`, `.swarms2` and `.fas2` records name that
  amplicon, and the occurrence table gives one row per sub-cluster in
  place of the run-wide cluster's row (`D30`, `[S144]`).
- The post-cleave chimera search no longer sees the run-wide
  representative of a cleaved cluster, only its sub-clusters, each
  with its own abundance. That representative, at the mass of the
  whole cluster, could be picked as the parent of a chimera that no
  final OTU is abundant enough to parent. The cleaver lists the
  replaced seeds in `<basename>_<sfx>.cleaved` (`D31`, `[S145]`).

## [0.8.0] - 2026-11-04

### Added

- `bin/prepare_silva.py`, a standalone tool that builds the stampa and
  sintax references from a SILVA SSU release (taxonomy, taxmap and
  fasta files). The pipeline does not call it. It was tested with
  SILVA 138.1, 138.2 and 144, and both of its outputs pass the
  reference check (`D21`, `[S119]`–`[S122]`). In the sintax output,
  placeholder names (`Incertae Sedis`, `uncultured`, ...) are prefixed
  with their nearest named ancestor, the organism becomes a species
  (`s:Genus_epithet`) only when it agrees with the lineage, and the
  remaining homonyms can be listed with `--homonyms`
  (`[S123]`–`[S125]`).
- Experimental support for Nanopore runs (`D23`). With
  `--pool_fastq_by_folder`, each subfolder of `--fastq_folder` (e.g.
  `fastq_pass/barcode01/`) becomes one single-end sample, and its
  fastq chunks are pooled into one file (`[S128]`, `[S129]`). Without
  the flag, discovery warns about a numbered file series (`_0`, `_1`,
  `_2`, ...) instead of pairing `_1` with `_2` silently (`[S130]`).
  An `--input` samplesheet may repeat a sample on several single-end
  rows to pool them (`[S132]`). `--fastq_recursive` scans subfolders
  at any depth (`[S131]`). The two flags are mutually exclusive and
  cannot be combined with `--input` (`[S133]`). Default settings stay
  tuned for Illumina reads.

### Changed

- Clearer task names in the log, trace and reports. The run-mode
  workflows in `main.nf` are now named after their input:
  `from_fastq`, `from_fasta`, `from_table` and `from_representatives`
  (were `part_a`, `part_b`, `part_c` and `part_c_fasta`), and Part C's
  internal `part_C_assign` is now `assign`. A task that used to appear
  as `part_a:part_C:part_C_assign:assign_taxonomy_stampa` now appears
  as `from_fastq:part_C:assign:assign_taxonomy_stampa`. Outputs are
  unchanged; site configs with `withName:` selectors on full task
  names need the new names (bare process names are unaffected).

- Part A prints a single summary line for fastq pooling instead of
  one line per pooled sample (`[S129]`), and the pooling notice,
  the fastq discovery warnings (`[S126]`) and the reference-check
  warnings (`[S117]`) now go through the Nextflow logger. They no
  longer garble the interactive progress display, and they are also
  recorded in `.nextflow.log`. Warnings now read `WARN:` instead of
  `WARNING:`. The pooling line carries no path, and the console shows
  the fastq discovery warnings as one short line with their count
  (`fastq discovery: 2 warnings, details in .nextflow.log`), the full
  messages going to `.nextflow.log` only: lines wider than the
  terminal wrap and garble the progress display. The reference-check
  warning gets the same treatment (`stampa reference check: 1
  warning, details in .nextflow.log`).
- All warnings now share Nextflow's `WARN:` prefix: the startup
  warnings (unset slurm size hints, deprecated `--results_folder`,
  bzip2 reference) also go through `log.warn` and were shortened.
  Every console warning fits in 80 columns (`[S134]`).

### Removed

- Part B's `fake_taxonomic_assignment` and `fake_taxonomic_assignment2`
  processes (`[S33]`, `[S36]`, now retired). The occurrence table
  builder writes the placeholder identity / taxonomy / references
  (`0.0` / `NA` / `NA`) itself, and its `--assignments` option is
  now optional (`[S127]`). Part B output is unchanged, and each run
  has up to four fewer tasks.

### Fixed

- Part C standalone runs (and every other run without `--fastq_folder`)
  no longer log `WARN: Access to undefined parameter fastq_folder`.
  `fastq_folder`, `forward_primer` and `reverse_primer` are now
  declared `null` in `nextflow.config`, like the other input selectors;
  Part A still requires them (`[S18]`, `[S118]`).

## [0.7.0] - 2026-10-31

### Added

- Part C checks every header of its reference before any assignment
  (`[S114]`–`[S117]`, `D22`). A new `check_reference` task reads the
  whole file (plain, `.gz` or `.bz2`) with the rules of the method that
  uses it (stampa or sintax, shadow path included). Errors stop the run
  before the assignment: `format`, `invalid_utf8`, `control_char`,
  `duplicate_accession`, `comma_in_accession` (with
  `--majority_assignment`) and `whitespace` (extra or trailing spaces
  around a stampa lineage, which used to change results silently).
  Warnings (`empty_rank`, `star_in_lineage`) are printed and the run
  continues. Every finding goes to
  `logs/part_c/<basename>_reference_check.tsv`, published even when the
  run stops. Previously, a bad header after the first one crashed the
  run after the vsearch search, or silently changed the results. The
  check cannot be turned off; `-resume` reuses its result.
- `--majority_assignment` aborts at startup when the `--reference_dataset`
  accessions contain commas, as in a hybrid `>id;tax=...; lineage`
  header (`[S111]`). The majority step used to crash at the very end of
  the run.
- README: a "Reference datasets and the reference check" section
  describes the two reference formats, hybrid files and the check.
- Every `bin/*.py` helper now checks the Python version before anything
  else and, on Python < 3.10, exits with status 1 and a one-line message
  naming the script, the required and the found version, and suggesting
  an engine profile (`[S109]`). Previously such a run crashed with a
  `SyntaxError` or `TypeError` deep in the file. This happens when no
  container or conda profile is enabled and tasks use the host's
  `python3`, e.g. `-profile genotoul,demo`, where the compute nodes ship
  Python 3.6. The helpers no longer use
  `from __future__ import annotations`, which is itself a `SyntaxError`
  on Python < 3.7 and would hide the check.

### Changed

- An empty rank in a stampa lineage (`A||C`) is now specified: it stays
  an empty name, `*` when the top hits disagree, and the majority step
  counts it like any other name (`[S113]`). Behaviour is unchanged.
- `[S64]` now explains why two reference flags exist and documents
  hybrid references.

### Fixed

- `stampa_merge.py`, `update_occurrence_table.py` and
  `majority_assignment.py` no longer crash on reference headers that
  are not valid UTF-8 (e.g. a Latin-1 `é`); they pass those bytes
  through unchanged, whatever the locale (`[S112]`).
- `main.nf` failed to compile on Nextflow 26.10+ (`Return statement
  cannot be used in a workflow body`). The entry workflow now selects
  its run mode with an `if` / `else if` / `else` chain, and the Part A
  end-to-end path moves into a named `workflow part_a` ([S110]). A new
  CI check (`tests/check-compile.sh`) compiles `main.nf` on Nextflow
  25.10.2 and on the latest stable release.

## [0.6.0] - 2026-10-10

### Changed

- Require `vsearch` 2.32.0: the exact pins in `environment.yml` and the
  CI workflow (`.github/workflows/test.yml`) move from `2.31.0` to
  `2.32.0` ([S69]). The modules-profile examples in `README.md` and
  `conf/site.config.example` are bumped to match.
- Require `swarm` 3.2.0: the exact pins in `environment.yml` and the CI
  workflow move from `3.1.7` to `3.2.0` ([S69]), with the
  modules-profile examples in `README.md` and `conf/site.config.example`.
  swarm 3.2.0 fixes a data race in the fastidious phase that could
  silently drop light amplicons (making `--fastidious` results depend on
  thread timing), reports failed writes with a non-zero exit status,
  respects container memory limits, and is two to three times faster
  with `d` > 1.
- `merge_fastq_pairs`, `strip_reads` and `filter_and_convert_to_fasta`
  no longer pass `--fastq_qmax`: vsearch 2.32.0 defaults it to the
  highest quality the encoding can represent, which is the value the
  modules derived (`[S106]`). `merge_fastq_pairs` keeps its derived
  `--fastq_qmaxout`, whose default stays at 41 for `--fastq_mergepairs`.
- sintax classifications with a non-zero `--sintax_randseed` are now
  identical whatever the thread count (`[S91]`). vsearch 2.32.0 seeds a
  random substream per query, so bootstrap values, and occasionally the
  assignment retained at `--sintax_cutoff`, differ from those produced
  with vsearch 2.31.0 for the same seed.

### Fixed

- stampa (`assign_taxonomy_stampa`) now passes `--minwordmatches 0` to
  `vsearch --usearch_global` ([S108]). `--maxaccepts 0 --maxrejects 0`
  alone left vsearch's k-mer pre-filter on: a reference sharing fewer
  than 12 distinct 8-mers with the amplicon was never aligned, so short
  or divergent amplicons could miss their best reference or come out as
  `No_hit`. On 167 real 18S V4 amplicons against the V4 region of PR2
  5.0.0, 10 got a better top hit (5 of them previously `No_hit`), none
  got worse, and run time grew by about 4 %. Assignments can therefore
  change for such amplicons.
- `join_notmerged` wrote the join-padding quality as a fixed `I`, which
  is Q40 at `--fastq_encoding 33` but Q9 at `64`: the eight padding
  bases then added about 1.0 expected error per read, enough to drop
  every shadow cluster at the `max_ee` filter. The padding quality is
  now Q40 under either encoding (`h` at offset 64) ([S63]).

## [0.5.0] - 2026-07-23

### Changed

- Require `swarm` 3.1.7: the exact pins in `environment.yml` and the CI
  workflow (`.github/workflows/test.yml`) move from `3.1.6` to `3.1.7`
  ([S69]). The modules-profile examples in `README.md` and
  `conf/site.config.example` are bumped to match.

## [0.4.0] - 2026-07-10

### Added

- Optional, terminal post-mumu re-clustering pass for divergent markers
  (`[S102]`–`[S105]`, D20). `--recluster_id` (a real in `(0, 1]`, default
  `null` = OFF) is the master switch and the `vsearch --cluster_size`
  identity threshold; `--recluster_iddef` (int `[0, 4]`, default `2`)
  tunes the identity definition and is rejected without `--recluster_id`.
  When enabled, `recluster_search` runs abundance-based greedy clustering
  on the post-mumu FASTA and `recluster_merge`
  (`bin/recluster_otu_table.py`) folds each member OTU onto its centroid
  (samples + total summed, `spread` recomputed, metadata from the
  centroid, `cloud` left `NA`, OTUs renumbered `1..N`, read count
  asserted conserved). The reclustered table **replaces** Part B's
  emitted table and is fed to Part C, with a matching coarse
  `<basename>_table.fas` and a `<basename>_reclustering.log`. Default OFF
  keeps Part B's output byte-identical. Gated symmetrically on the shadow
  Part B path.

## [0.3.0] - 2026-07-02

### Fixed

- `--fastq_folder` / `--fasta_folder` now accept a Groovy list
  (`fastq_folder = ['a', 'b']`) as `[S10]` / `[S27]` document, not only
  a comma-separated string. The nf-schema migration had typed these
  params as `string`, so `validateParameters()` rejected an array
  (`Value is [array] but should be [string]`) before the discovery
  processes — which already handle a list — ever ran. The schema type is
  widened to `["string", "array"]`; the comma-separated string form is
  unaffected.

## [0.2.0] - 2026-06-30

### Added

- `--sintax_randseed` (`[S91]`, default `0`): seeds vsearch's PRNG for
  the sintax classifier so the bootstrap classification is reproducible
  across runs. The default `0` is vsearch's "use a random data source"
  sentinel, preserving the previous non-deterministic behaviour. Shared
  by the regular Part C sintax path and the shadow path.
- Stub blocks on every tool-invoking process (`[S85]`): the whole
  Part A→B→C pipeline now runs under `nextflow run -profile demo
  -stub-run` with none of vsearch / swarm / cutadapt / mumu installed,
  producing placeholder outputs in seconds. Validates the channel
  topology without tools or real data — a fast topology-CI job and an
  onboarding smoke check. The input-discovery / samplesheet processes are
  exempt (pure-Python glue that bootstraps the sample channel).
- Nextflow execution reports (`[S84]`): every run now writes
  `execution_timeline.html`, `execution_report.html`,
  `execution_trace.txt`, and `pipeline_dag.html` to
  `<outdir>/pipeline_info/`. The trace/report give per-task `peak_rss` /
  `realtime` against the requested CPU/memory — the primary input for
  sizing `--dataset_size_gb` / `--reference_size_gb` and per-step
  overrides on a new cluster.
- Documented an air-gapped / offline container path (`[S83]`): build the
  Wave image once on a connected node and reuse it from the shared
  container cache, or supply a pre-pulled `process.container` image via a
  `-c site.config` composed with `-profile slurm` (no Wave). See the
  README "Air-gapped clusters" section and `conf/site.config.example`.

### Fixed

- A Part A-only run (`--fastq_folder` without `--project_name`) now
  publishes `pipeline_info/software_versions.yml`, as `[S68]` requires
  on every entry point. The version dump was previously skipped outside
  the Part B / Part C paths.
- Every piped process script now runs under `set -euo pipefail`
  (`[S81]`), so a failure in any stage of a pipe fails the task instead
  of being masked by the last stage's exit status (e.g. a crashed
  `vsearch --fastx_filter` feeding `vsearch --uchime_denovo` in
  `chimera_detection` no longer silently truncates the `.uchime` table).
  Fixed a latent SIGPIPE abort in `chimera_detection_post_cleave`'s
  minimum-size computation (`sort -n | head -n 1` →
  `sort -n | sed -n '1p'`) that would bite large datasets, and guarded
  `fake_taxonomic_assignment`'s `grep` so a header-less input still
  yields an empty `.results`.

### Changed

- `run_mumu` now passes `--minimum_relative_cooccurrence` explicitly,
  coupled to the cleaving threshold `--percentage` (`[S43]` / `[S22]`)
  as `1 - percentage`. The default cleaving `0.05` yields `0.95` —
  mumu's own default — so behaviour at the default is unchanged, but the
  threshold now tracks `--percentage` and no longer silently inherits a
  future change to mumu's built-in default.
- **`cleanup` now defaults to `false`** (`[S82]`, was `true`). A
  successful run keeps its per-task `work/` directories, so `-resume`
  works across separate invocations and a run stays inspectable. Clean
  `work/` by hand when done, or set `cleanup = true` in a `-c` override
  for throwaway runs that should auto-reclaim it.
- Repository metadata made internally consistent (`[S80]`):
  `manifest.homePage` and the `nextflow_schema.json` `$id` now point at
  the canonical `frederic-mahe/nf-metabarcoding` repository on its
  `main` default branch (added `manifest.defaultBranch`), matching
  `CITATION.cff`.

## [0.1.0] - 2026-06-18

Initial release.

- Part A — per-sample processing (read merging, primer trimming,
  dereplication, quality extraction, local clustering with swarm), plus
  the opt-in experimental shadow pipeline for unmergeable pairs
  (`--recover_unmerged`).
- Part B — occurrence-table assembly (global dereplication + swarm
  clustering, cluster cleaving, chimera detection, substring-OTU
  merging, mumu post-clustering curation).
- Part C — taxonomic assignment (stampa scatter-gather and the sintax
  shadow path), with optional majority-rule assignment.
- `--input` samplesheet input and the unified `--outdir` output layout.
  **Breaking:** earlier versions published Part A artefacts back into
  `--fastq_folder` and Part B/C artefacts into `--results_folder`. As
  of 0.1.0 everything goes under `--outdir`. `--results_folder` still
  works as a **deprecated alias** for `--outdir` (with a warning), but
  the files now live in the `occurrence_table/` sub-directory rather
  than at the top level — update any scripts that read
  `<results_folder>/*.tsv` to `<outdir>/occurrence_table/*.tsv`.
  Per-step `*.log` files also moved out of the data directories into a
  dedicated `<outdir>/logs/` tree grouped by pipeline stage
  (`logs/part_a/per_sample/`, `logs/part_b/`, `logs/part_c/`), and the
  read-count summary is published to
  `logs/part_a/<basename>_read_counts.tsv` — update any scripts that
  read logs from `per_sample/` or `occurrence_table/`.
- Execution profiles: `slurm`, `conda`, `modules`, container engines
  (`docker` / `podman` / `singularity` / `apptainer` via Seqera Wave),
  and a self-contained `demo` profile.
- `nf-schema` parameter validation driven by `nextflow_schema.json`.
- Multi-layer test suite (nf-test, bats, pytest) with shellcheck /
  flake8 linting and a spec ↔ test coverage gate.
