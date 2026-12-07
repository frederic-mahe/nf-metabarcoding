# Open questions / blocked spec items

Each entry below is a decision the workflow can't make for itself. As
long as a question is `open`, the `[Sxx]` IDs it lists cannot have a
green test — they show up as `blocked` in
[`tests/COVERAGE.md`](tests/COVERAGE.md).

When a decision lands, record the resolution inline (do **not** delete
the entry) and update the matching bullets in
[`SPECIFICATIONS.md`](SPECIFICATIONS.md) in the same commit.

| Status legend |
|---------------|
| `open`        | nobody has answered yet                       |
| `proposed`    | a draft answer exists, awaiting confirmation  |
| `resolved`    | answer is final; spec and tests reflect it    |


## D01 — N↔A round-trip for unmerged pairs

**Blocks:** `[S04]` (resolved), `[S05]` (resolved by `D02`)
**Status:** `resolved` — **superseded by `[S04]` / `[S63]` (A-padding redesign, 2026-05-23)**

> **Superseded.** The N→A mask described below was retired by the
> A-padding redesign in `[S04]` / `[S63]`. Shadow Part A now injects
> the padding directly via `vsearch --fastq_join --join_padgap`, so
> there is no mask, no rewrite, and no round-trip to track. The
> resolution body is kept for historical context only —
> `[S04]` / `[S63]` in [`SPECIFICATIONS.md`](SPECIFICATIONS.md) are
> the current contract.

**Resolution (2026-05-18):** the `N→A` rewrite is applied uniformly
to **every** `N` in the fasta sequence lines (no per-position
tracking, no sidecar). The masked fasta is consumed only by `swarm`
and is **not** published; the original (N-containing) fasta is the
one published as `<sampleId>_notmerged.fas`. There is no `A→N` round
trip back, since the `.fas` is preserved through dereplication and
serves as the authoritative shadow-pipeline artefact. The swarm
`.stats` SHA1 IDs match the `.fas` IDs because the SHA1 is computed
in `filter_and_convert_to_fasta` (before the mask step) and the mask
step rewrites only sequence lines, never headers.

A new `[S23]` reserves the `notmerged` suffix so a user-supplied
sample ID can never collide with a shadow-pipeline artefact.

Sub-questions, retained for the record:

- **Which positions get rewritten?** Every `N` (the rewrite is fed
  only to swarm; the published artefact keeps the original `N`s).
- **How is the round-trip tracked?** It isn't — the original is
  preserved upstream, so no tracking is needed.
- **Failure mode** if a sequence acquires unexpected `N`s mid-pipeline:
  vsearch's `--fastq_maxns 8` (shadow) / `--fastq_maxns 0` (regular)
  drops any read with too many `N`s before fasta conversion.


## D02 — Marker for unmerged-pair clusters

**Blocks:** `[S05]`
**Status:** `resolved` — the marker is the `_notmerged` suffix, in a
separate table (developer, 2026-12-04)

`SPECIFICATIONS.md` notes the placeholder name. A short marker
suffix (e.g. `+partial`) on the sample column in the occurrence
table would make spreadsheet filtering easier than a separate column.

To decide: keep `_partial`, switch to `+partial`, or add a boolean
`unmerged` column. Decision must be reflected in the occurrence table
schema in [`SPECIFICATIONS.md`](SPECIFICATIONS.md).

**Resolution (2026-12-04):** the question assumed that unmerged-pair
clusters share the regular occurrence table. They do not: the shadow
pipeline ([S04], [S56], opt-in via `--recover_unmerged`, [S78])
clusters them on their own and publishes
`<basename>_notmerged_table.tsv`, whose sample columns are named
`<sampleId>_notmerged`. The reserved `_notmerged` suffix ([S23]) is
therefore the marker, and none of the three candidates is adopted.
Merging both tables into one, with a marker column, was rejected: the
two clusterings are independent (an amplicon can be an OTU in both),
shadow sequences carry artificial `A` padding ([S63]), and read
counts, mumu and Part C (stampa vs sintax, [S50]) would all have to
change. `[S05]` is reworded to state the current behaviour.


## D03 — Collision policy for same-named samples

**Blocks:** `[S13]`, `[S14]`
**Status:** `resolved`

**Resolution (2026-05-19):** **refuse**. Sample IDs **must** be
unique. When `bin/discover_fastq.py` (Part A) or
`bin/discover_fasta.py` (Part B) finds two or more input files that
derive to the same sample ID, the workflow exits non-zero **before
any process runs** and the error message lists every offending file
path so the user can rename / move / remove the duplicate.

Rationale: silent merge (option 1) is destructive and loses
provenance; suffix-disambiguation (option 3) hides the conflict and
makes downstream artefacts (logs, occurrence-table columns) hard to
trace back to the original fastq. Refusing keeps the input → sample
mapping injective and forces the user to resolve the conflict
explicitly.

Sub-decisions:

- **Where the check runs:** Part A — inside `bin/discover_fastq.py`
  (after `check_reserved_suffix`). Part B — inside
  `bin/discover_fasta.py`. Both expose a CLI that exits non-zero on
  duplicates and an importable `check_unique_sample_ids()` helper.
- **Error format:** stderr names every offending path, grouped by
  the colliding sample ID, e.g.

  ```
  error: duplicate sample IDs (each sample ID must be unique):
    A: /run1/A_1.fastq.gz, /run2/A_R1.fastq.gz
  ```

  This format is asserted by the unit tests, so future tweaks must
  stay backward compatible.

**Amendment (2026-11-03, confirmed by the developer; see `D23`):**
the refusal applies to sample IDs the pipeline **derives** from file
or folder names (folder scan, including `--pool_fastq_by_folder` and
`--fastq_recursive`). An `--input` samplesheet may repeat a `sample`
value on several rows: that is an explicit request to pool those
files into one sample, not a silent merge. Pooling is allowed only
when every row of that sample is single-end (empty `fastq_2`); two
paired rows, or a paired and a single-end row, still abort with the
duplicate error. Every pooled sample is reported (one stderr line and
a per-sample pooling log) so an accidental repeat stays visible.
Specified as `[S132]`.


## D04 — Part C input mode and output policy

**Blocks:** `[S48]`
**Status:** `resolved` — sub-question 2 (2026-05-19), sub-question 1 (2026-06-30)

**Resolution of sub-question 2 (2026-05-19):** Part C publishes its
updated table as a **sibling file** named
`<basename>_table_assigned.tsv` rather than overwriting Part B's
`<basename>_table.tsv` in place. Rationale: keeping both artefacts in
the results folder preserves the unannotated Part B output for
inspection / debugging and makes the Part B → Part C handoff
non-destructive when the two parts run end-to-end. The `_assigned`
suffix signals that the `identity` / `taxonomy` / `references`
columns have been populated with real assignments. `[S51]` reflects
this output policy and is no longer blocked by D04.

**Resolution of sub-question 1 (2026-06-30):** a dedicated
`--representatives_fasta /path/to/representatives.fas` flag selects
fasta input. It is mutually exclusive with `--occurrence_table` and the
other input-mode selectors ([S02]); `--fasta_folder` is **not** reused
(it is a Part B directory input with a different cardinality and role).
When `--representatives_fasta` is set, Part C skips the occurrence-table
extraction and the join, running the assignment selected by
`--taxonomy_method` directly on the supplied fasta.

**Fasta-input output policy:** with no occurrence table to splice onto,
fasta-input Part C does **not** synthesise a table. Its sole deliverable
is the standalone `<basename>_taxonomy_<method>.tsv` that the assignment
step already publishes (the same artefact the table-input path emits
alongside `_table_assigned.tsv`): the 5-column, headered
`_taxonomy_stampa.tsv` for stampa, or the 4-column `_taxonomy_sintax.tsv`
for sintax. `<basename>` is derived from the fasta filename.
`--majority_assignment` is rejected in this mode (no table to compute a
per-OTU majority on). `[S48]` reflects this and is no longer blocked.

For the record, the original sub-question-1 flag candidates were a
dedicated mutually-exclusive flag (the option taken, named
`--representatives_fasta`) versus reusing `--fasta_folder`; and the
original fasta-output candidates were a legacy `*.results`-shaped TSV, a
synthesised minimal occurrence table, or a hard startup failure — all
superseded by the `_taxonomy_<method>.tsv` policy once the per-method
standalone tables landed.


## D05 — Two-table occurrence output (`--split-occurrence-table`)

**Blocks:** `[S15]` (sub-questions 1–5 resolved, unblocking Part B
implementation; sub-question 6 affects Part C output only and is
deferred)
**Status:** `resolved` — sub-questions 1–5 resolved 2026-05-24, Part B
details and sub-questions 6–7 settled 2026-12-04; Part C side to be
specified and implemented

`[S15]` promises a wide single-table form and a sparse two-table form
selected by `--split-occurrence-table`. The original spec wording
left the filenames, replacement semantics, and column projections
unspecified. The scoping pass on 2026-05-24 settled the following:

**Resolution of sub-question 1 — filename convention (2026-05-24):**
`<basename>_clusters.tsv` and `<basename>_occurrences.tsv`. Matches
the `<basename>_*` pattern every other Part B artefact follows
(`[S46]`'s `_table.tsv`, `[S45]`'s step logs, the shadow path's
`_notmerged` token), so a results folder for project `X` stays
grep-friendly per basename.

**Resolution of sub-question 2 — coexist vs replace (2026-05-24):**
**replace**. When the flag is set, only the split pair is published;
`_table.tsv` stays in the Nextflow work directory but does not reach
`--results_folder`. Rationale: the user picked a mode; publishing
both forms doubles the artefact count without giving downstream
consumers a stable contract about which to read.

**Resolution of sub-question 3 — long-format cluster key
(2026-05-24):** the `OTU` column (the renumbered 1..N integer). It
matches what users read off the wide-format table and is the natural
join key against `_clusters.tsv`. The SHA1 `amplicon` column lives
only in `_clusters.tsv` (recoverable via the join when needed).

**Resolution of sub-question 4 — zero-abundance rows in the
long-format (2026-05-24):** dropped. `[S09]` already states this
for empty samples ("not in the two-table mode long-format"); the
same rule applies to zero cells in non-empty samples for
consistency. The long form is sparse by design.

**Resolution of sub-question 5 — schema-section reconciliation
(2026-05-24):** the spec's "Occurrence table schema" section follows
the code (the 13 real metadata columns), not the other way round.
The original section listed four idealised columns (`cluster_id`,
`sequence`, `abundance_total`, `taxonomy`) that never matched the
bash port; the rewrite is honest about the legacy bookkeeping
columns (`cloud`, `length`, `abundance`, `chimera`, `spread`,
`quality`, `identity`, `references`) that downstream consumers
already rely on. Changing the published shape would be a separate
breaking-change decision.

**Sub-question 6 — Part C output shape in split mode (OPEN):**
should `update_occurrence_table` (`[S51]`) emit a split pair
(`<basename>_clusters_assigned.tsv` +
`<basename>_occurrences_assigned.tsv`) when the upstream Part B ran
in split mode, or always emit a single
`<basename>_table_assigned.tsv` regardless of upstream mode? The
working default (and what the current `[S15]` spec wording assumes)
is "Part C always emits a single assigned table", because:

  - Part C's contract is "splice taxonomy onto the per-cluster
    metadata columns" — those columns live in `_clusters.tsv`, so
    the long form is unaffected by Part C and would just be passed
    through unchanged.
  - Users who picked split mode for Part B may want the same layout
    for Part C, but that is a usage assumption, not a structural
    necessity.

This sub-question does not block `[S15]` (which scopes Part B's
output only). It can be resolved once Part B split lands and a real
consumer asks for split assigned output.

**Part B details settled (2026-12-04, developer):**

- the flag is `--split_occurrence_table`, with underscores like every
  other parameter;
- the pair goes to `<outdir>/occurrence_table/` ([S71]), as
  `--results_folder` no longer names the output root;
- `_clusters.tsv` keeps the single table's 13 metadata columns, names
  and order unchanged; `_occurrences.tsv` has the header `OTU`,
  `sample`, `abundance`, rows in the single table's order (row by row,
  sample columns left to right).

**Sub-question 6, direction (2026-12-04, developer):** in split mode
Part C writes an assigned `<basename>_clusters_assigned.tsv`; the
long form does not change with the assignment, so it is not written
again. Still open: whether `_table_assigned.tsv` is then still
published (add) or not (replace, as Part B does).

**Resolution of sub-question 6 (2026-12-04, developer):** **replace**.
In split mode Part C publishes `<basename>_clusters_assigned.tsv` and
no `<basename>_table_assigned.tsv`, the same rule as Part B's pair.

**Sub-question 7 — Part C standalone on a split run (OPEN, goal
agreed 2026-12-04):** standalone Part C reads a single table
(`--occurrence_table`, `[S48]`) and finds the shadow table as a
`_notmerged_table.tsv` sibling (`[S62]`); a split run publishes
neither. The goal is for Part C standalone to accept the
`_clusters.tsv` + `_occurrences.tsv` pair, reached in steps. To
decide: how the pair is passed (one flag naming either file and the
sibling found by name, or two flags), how the shadow pair is found,
and whether `--majority_assignment` (`[S66]`), which needs the
per-sample counts, rebuilds the single table or reads the long form.

**Resolution of sub-question 7 (2026-12-04, developer):**

- **input:** `--occurrence_table` is reused. Given a file named
  `<basename>_clusters.tsv`, Part C runs in split mode and reads the
  `<basename>_occurrences.tsv` sibling, found by name; no new
  input-mode flag ([S02]). Assignment needs only the metadata
  columns, so a missing `_occurrences.tsv` is ignored (developer,
  2026-12-04). `--split_occurrence_table` and the file name must agree,
  and the structure of the `_clusters.tsv`, the only file read, is
  checked (13 metadata columns) (developer, 2026-12-04).
- **shadow pair:** found by name, as in `[S62]`:
  `<basename>_notmerged_clusters.tsv` next to the regular file runs
  shadow Part C on it.
- **`--majority_assignment`:** the premise above was wrong.
  `bin/majority_assignment.py` reads only the `OTU`, `amplicon` and
  `references` columns, by header name, and never the per-sample
  counts. In split mode it reads `_clusters_assigned.tsv` as it is: no
  wide table is rebuilt, the long form is not needed, and the helper
  does not change. (The developer had picked "read the long form",
  i.e. no intermediate wide table; this meets that choice.)

Specified as `[S146]`.


## D06 — Input model: validated samplesheet vs in-process folder-glob

**Blocks:** a new input-contract `[Sxx]` (next free is `[S70]`)
**Revises:** `[S10]`, `[S11]`, `[S12]`, `[S27]`; adds `[S70]`
**Status:** `resolved` — option 3 (2026-06-18)

**Resolution (2026-06-18):** option 3, implemented in two slices.
Slice 1: `bin/parse_samplesheet.py` (stdlib, pytest-tested) does
structural validation of the `--input` samplesheet in two profiles
(fastq → Part A, fasta → Part B), inferred from columns; single
`--input`, profile inferred from columns; launchDir-relative paths;
`run` column carried as provenance. Slice 2: wiring —
`validate_samplesheet` process (staged input); `part_A` and `part_b`
source their per-sample channels from `--input` *or* the folder scan
(`discover_*` paths left byte-identical as the fallback);
`samplesheet_profile()` drives the dispatch; mutual exclusion with
`--fastq_folder` / `--fasta_folder` asserted in `validate_params()`.
Full ci suite (47 tests) green.

Coupling found with **D09**: Part A publishes its per-sample artefacts
into `--fastq_folder`, which is null under `--input`. Three Part A
data-file modules (`extract_expected_error_values`, `dereplicate_fasta`,
`list_local_clusters`) published *without* an `enabled:` guard and so
hard-crashed ("publishDir target cannot be null") on a null
`fastq_folder` — a latent inconsistency, since `merge_fastq_pairs` /
`trim_primers` already had the guard. Added the guard to all three:
`--fastq_folder` runs publish as before; `--input` runs skip Part A
per-sample publishing until the unified `--outdir` lands (D09). The
end-to-end `--results_folder` outputs (Part B table, Part C,
`software_versions.yml`) are unaffected. This makes D09 the natural
next step.

The original analysis follows, for the record.

Discovery is performed *inside* processes that declare **no path
inputs** and glob `params.fastq_folder` / `params.fasta_folder` off
the launch filesystem (`modules/local/part_a/discover_inputs.nf`,
`modules/local/part_b/discover_part_b_fasta.nf` — both call the
`bin/discover_*.py` helpers on raw absolute paths). Consequences:

- Nextflow stages and hashes nothing, so `-resume` cannot detect that
  the input set changed, and provenance is opaque.
- On slurm/cloud executors the task may land on a node that cannot see
  the path unless the fastq/fasta dir is on shared storage (the README
  quietly requires exactly this). It would not work on an
  object-store-backed executor at all.

**Question:** adopt an nf-core-style validated samplesheet CSV as the
primary input, keep the folder-glob, or both?

1. **Samplesheet-only.** `--input samplesheet.csv`
   (`sampleId,forward,reverse,run`); discovery becomes channel logic
   (`splitCsv` / `Channel.fromPath`), so inputs are staged and hashed.
   Gains provenance, working `-resume`, cloud/object-store support, and
   an explicit per-run/batch column. Breaking UX change; the carefully
   specified pattern table (`[S11]` / `[S12]`) becomes legacy/optional.
2. **Keep folder-glob, fix staging only.** Move the globbing out of a
   process into a build-time Groovy function. Smaller change, but still
   reads the launch FS and still leaves `-resume` blind to directory
   contents; does not fix cloud / object-store.
3. **Both (recommended).** Samplesheet is the primary, staged,
   hashed input; folder discovery is retained as a convenience that
   *generates* a samplesheet-shaped channel up front, feeding the same
   downstream channels. Keeps the existing UX and the `[S11]` / `[S12]`
   pattern table as the single source of truth for auto-pairing, while
   gaining provenance and resume-correctness.

**Proposed resolution:** option 3.

Sub-questions for the human:
- Final samplesheet columns, and whether a `run`/`batch` column should
  drive per-run chimera/clustering grouping (it does not today).
- Whether duplicate-sample-ID refusal (`[S13]` / `[S14]` / D03) moves
  into samplesheet validation or stays in the discovery helpers.
- Whether `--fastq_folder` / `--fasta_folder` survive as sugar or are
  deprecated with a window.

Until D06 lands the discovery processes stay as-is; the current
`[S10]`–`[S12]` / `[S27]` tests remain valid and green.


## D07 — Shadow Part C standalone toggle: parse-time disk probe vs channel

**Revises:** `[S62]` (replaced the parse-time shadow probe in
`workflow part_c`, `main.nf`)
**Status:** `resolved` — option 2 (2026-06-18)

**Resolution (2026-06-18):** option 2. Replaced the
`shadow_table_path.exists()` parse-time branch with channel logic:
`part_C_shadow` is wired unconditionally whenever
`--reference_dataset_sintax` is set (a param/config check), and the
sibling is routed through
`Channel.fromPath(..., checkIfExists: false).filter { it.exists() }`,
which empties at runtime when the sibling is absent so the branch
self-suppresses. The DAG shape now depends only on the parameter, not
on head-node disk state at parse time. `[S62]` was reworded to match.

Note: `Channel.fromPath` on a literal **absent** path with
`checkIfExists: false` phantom-emits the path (it does *not* yield an
empty channel), so the runtime `.filter { it.exists() }` is required —
verified empirically before wiring. The existing `[S62]` tests (sibling
present + sintax ref; sintax ref set + no sibling; no sibling, no
sintax ref) are unchanged and stay green; the "sintax ref set + no
sibling" case is the regression guard for the new empty-channel path.

The original analysis follows, for the record.

`[S62]` specified that standalone Part C decides whether to run the
shadow path by testing `shadow_table_path.exists()` **at workflow-build
time** (`main.nf:48-55`), and branches the DAG topology on the result.
The DAG shape therefore depends on head-node disk state at parse time:
this defeats `-resume` reproducibility and breaks when the input table
/ results folder is remote.

**Question:** keep the parse-time `.exists()` probe, or express the
toggle as channel logic so topology is data-driven?

1. **Keep `[S62]` as-is.** Simplest; brittle as above.
2. **Channel logic (recommended).** Build the shadow branch
   unconditionally from `Channel.fromPath(sibling, checkIfExists:
   false)`; an empty channel self-suppresses the branch (no work, no
   output). Topology becomes static and the toggle becomes *data
   presence*, not a `java.io.File` call in the workflow body.
3. **Explicit flag.** Replace the implicit sibling-probe with an
   explicit `--shadow_table PATH` (or `--with-shadow`). Less magic, a
   small UX change; composes with option 2.

**Proposed resolution:** option 2, optionally with the explicit
override from option 3. `[S62]` reworded so the sibling is discovered
through a staged channel and the branch self-suppresses on an empty
channel — no `File.exists()` in the workflow body.

The current `[S62]` test stays green until the reword lands.


## D08 — Results-folder creation: build-time `mkdirs()` vs `publishDir`

**Revises:** `[S26]` (removed the `new File(...).mkdirs()` calls from
the three workflow-body sites in `main.nf`)
**Status:** `resolved` — option 2 (2026-06-18)

**Resolution (2026-06-18):** option 2. Dropped the three
`results_dir.mkdirs()` calls from the workflow body; `publishDir`
creates the results folder (and any missing parents) on first publish,
so the workflow performs no filesystem I/O at parse time. `[S26]` was
reworded to match. The `[S26]` integration test
(`tests/main.nf.test`, "Part B standalone …") is unchanged and stays
green — its `file(resultDir).exists()` assertion holds because the run
publishes artefacts into the folder, which `publishDir` materialises.
No new test was added: the change is behaviour-preserving by design (it
swaps the creation mechanism, not the observable contract), and the
existing test is the regression guard. The required-param assert
(`assert params.results_folder`) is untouched.

The original analysis follows, for the record.

`[S26]` mandated that the workflow "creates the folder (and any missing
parent directories) at startup." It was implemented as side-effecting
`java.io.File.mkdirs()` in the workflow body (three sites). Build-time
filesystem I/O runs on the head node only, so it breaks for a remote /
object-store `--results_folder` and is non-idiomatic — Nextflow's
`publishDir` already creates the directory tree itself.

**Question:** keep the explicit startup `mkdirs()`, or let `publishDir`
materialise the folder?

1. **Keep `[S26]` startup `mkdirs()`.** Works on local/shared FS;
   head-node only.
2. **Drop `mkdirs()`; rely on `publishDir` (recommended).** It creates
   the directory on first publish. Removes build-time FS I/O and works
   wherever the executor's publish layer works. Edge case: a run that
   publishes nothing leaves no folder — acceptable, since there is
   nothing to hold.
3. **Creation process.** Materialise the folder inside a tiny process
   so it runs in the task environment (consistent with remote
   executors). Heavier; rarely needed if option 2 suffices.

**Proposed resolution:** option 2; `[S26]` reworded to "`publishDir`
materialises the results folder; the workflow performs no filesystem
I/O at parse time." Coordinate with D09 (`--outdir`).

The current `[S26]` test stays green until the reword lands.


## D09 — Output routing: unified `--outdir` vs publishing into the input folder

**Blocks:** a new output-routing `[Sxx]` (next free after D06's
allocation, i.e. `[S71]`)
**Revises on resolution:** `[S19]` (Part A publishes into
`params.fastq_folder`); touches `[S45]`, `[S46]`, `[S58]`, `[S59]`, and
`[S68]`'s "the Part A-only path has no results folder yet" note
**Status:** `resolved` — option 2 (unified `--outdir`), specified as
`[S71]` and implemented (2026-06-18; commits `30e8233`, `1353cd0`)

> **Note (2026-06-18):** the `[S68]` version-capture step publishes
> `pipeline_info/software_versions.yml` into `--results_folder`, which
> the `[S59]` closed whitelist must now permit. Allowing `pipeline_info/`
> in `[S59]` is a down-payment on this decision (the `pipeline_info`
> directory moves under `--outdir` when D09 lands).

Part A publishes its per-sample artefacts **back into**
`--fastq_folder` (`modules/local/part_a/trim_primers.nf:9` and
siblings, `[S19]`), while Part B/C publish to `--results_folder`. There
is no single `--outdir`. Publishing into the input directory mutates
the user's data, mixes inputs with derived files, complicates cleanup
(the README carries a manual "remove them from the fixture dir" step)
and re-runs, and leaves a Part A-only run with nowhere to put
`software_versions.yml` (`[S68]`).

**Question:** introduce a unified `--outdir` (nf-core convention:
inputs immutable, all outputs under `--outdir/<subdir>`) and stop
writing into `--fastq_folder`?

1. **Status quo.** Familiar to current users; the smells above persist.
2. **Unified `--outdir` (recommended).** Per-part subfolders, e.g.
   `<outdir>/part_a`, `<outdir>/part_b`, `<outdir>/pipeline_info`. Part
   A no longer writes into `--fastq_folder`; `--results_folder` becomes
   a back-compat alias. Gives `[S68]` a home on the Part A-only path,
   makes inputs immutable, and unifies cleanup. The `[S59]` whitelist
   anchors to `<outdir>/part_b` instead of `--results_folder`.
3. **Hybrid.** Keep Part A → `fastq_folder` by default, allow
   `--outdir` to override. A half-measure that keeps the
   input-mutation default.

**Proposed resolution:** option 2. This is a breaking change to output
locations, so it needs a version bump and a README/migration note.
Coordinate with D08 (folder creation).

Sub-questions for the human:
- The subfolder layout and names.
- Whether `--results_folder` / the `--fastq_folder` publish location
  survive as deprecated aliases for one release.
- Migration: which existing user scripts break, and whether a
  deprecation window is needed.

Until D09 lands, `[S19]`'s publish-into-`fastq_folder` contract stands
and its tests remain green.


## D10 — Container packaging strategy

**Blocks:** `[S08]` (container profiles)
**Status:** `resolved` — option 1 (Wave, no freeze) (2026-06-19)

**Question:** how should the `docker` / `podman` / `singularity` /
`apptainer` profiles obtain the tool images — given that `mumu` is now
on bioconda (so every dependency is conda-installable), the two adopting
labs run on slurm with **outbound network on the compute nodes**, and
the project values a single pinned source of truth (`[S69]`) without
nf-core membership?

1. **Seqera Wave, no freeze (chosen).** Wave builds the image on the
   fly from `environment.yml` and caches it; the same pinned spec that
   drives `-profile conda` drives the container build. No Dockerfile, no
   registry, no manual image bump. Rebuilds are deterministic from the
   exact conda pins, so tool versions never drift (only the image digest
   may differ). Cost: a soft dependency on the Wave service and outbound
   network at task start — acceptable here (compute nodes are online).
2. **Wave + freeze to a registry (ghcr.io).** Same declarative build,
   but Wave pushes each image into a repo the project owns, for
   permanent self-owned artefacts. Deferred: needs a registry + token;
   can be layered on later (flip `wave.freeze` + `wave.build.repository`)
   without changing the profiles or the workflow.
3. **Self-built Dockerfile on ghcr.io.** Full control and fully
   offline-capable, but the project maintains a Dockerfile + a
   build/push workflow and bumps the image tag with every
   `environment.yml` change. Rejected as more maintenance than the labs
   want.

**Resolution (2026-06-19):** option 1. Each engine profile enables its
engine + `wave.enabled` + `conda.enabled` + `process.conda =
environment.yml`, scoped inside the profile so a plain `nextflow run`
stays bare-PATH. Option 2 is the documented upgrade path if a
permanent image archive is later wanted. See `[S08]` in
[`SPECIFICATIONS.md`](SPECIFICATIONS.md).


## D11 — Shadow pipeline: always-on vs opt-in

**Blocks:** `[S04]`, `[S78]` (and touches `[S05]`, `[S50]`, `[S56]`,
`[S62]`, `[S64]`)
**Status:** `resolved` — opt-in, default off (2026-06-20)

**Question:** the shadow pipeline ([S04]) — recovering unmergeable read
pairs by A-padded joining — fired automatically whenever a pair failed
to merge, and (as seen on the `demo` profile, where 100 % of pairs
merge) `part_B_shadow` / `part_C_shadow` were invoked even with **zero**
not-merged reads, publishing empty `_notmerged` artefacts. The path is
explicitly experimental and its output carries a caveat (the run of
`A`s is artificial padding, not biological sequence). Should it stay
always-on, or become opt-in?

1. **Always-on (status quo).** No flag. But the experimental, caveated
   output is produced unasked, empty `_notmerged` files clutter the
   output even when nothing failed to merge, and the extra
   `part_B_shadow` / `part_C_shadow` work runs needlessly.
2. **Opt-in via `--recover_unmerged` (default `false`) (chosen).** The
   shadow path is off unless the user explicitly asks for it. Default
   runs are simpler (no `_notmerged` artefacts, no wasted shadow work),
   and enabling it is a deliberate, documented acknowledgement of the
   experimental caveat — "hard to misuse". Cost: a breaking change to
   default behaviour for anyone who relied on the shadow output, and a
   migration of the shadow tests to set the flag.

**Resolution (2026-06-20):** option 2. `params.recover_unmerged`
(default `false`) gates the whole shadow path: Part A drops the
not-merged reads instead of routing them into the A-padded join, and the
three entry points only invoke `part_B_shadow` / `part_C_shadow` when it
is set. The `[S23]` reserved-suffix guard stays always-on (independent
of the flag) so a user sample can never collide with shadow naming if
the flag is later enabled. See `[S78]` and the gated clauses on `[S04]`
/ `[S50]` / `[S56]` / `[S62]` / `[S64]` in
[`SPECIFICATIONS.md`](SPECIFICATIONS.md).


## D12 — Strict bash (`pipefail`) for piped process scripts

**Blocks:** `[S81]`
**Revises:** the piped `script:` / `shell:` blocks listed in the audit
below
**Status:** `resolved` — per-script `set -euo pipefail` (option 1),
implemented 2026-06-21 (`[S81]`)

**Resolution (2026-06-21):** option 1, implemented across all 15 piped
process scripts. Every piped `script:` / `shell:` block now carries
`set -euo pipefail`. The two pre-existing lines
(`chimera_detection_post_cleave`, `merge_substring_otus`) stay; nine
scripts (Bucket A) gained the line with no other change; the three
already-`|| true`-guarded scripts (`fake_taxonomic_assignment2`,
`build_distribution_file`, `search_for_terminal_gaps`) gained it on top
of their guards so the invariant is uniform. Bucket B
(`fake_taxonomic_assignment`) gained the `: >` pre-create + `|| true`
guard its sibling already had, so a header-less input still yields an
empty `.results`. Bucket C (`chimera_detection_post_cleave`) had its
`sort -n | head -n 1` minimum swapped to the SIGPIPE-safe
`sort -n | sed -n '1p'`. Covered by `[S81]` (three nf-test cases:
left-pipe failure propagates, header-less Bucket-B guard, large-cleaved
SIGPIPE regression). `-u` was kept (matches the two original scripts;
the audit confirmed no Bucket-A script references an unset var). The
global `process.shell` route (option 2) was rejected: a `#!/bin/bash`
shebang overrides `process.shell`, so it would silently skip the four
shebang-carrying scripts. The original analysis follows, for the record.

Nextflow does not enable `pipefail` for task scripts by default, and the
pipeline sets no global `process.shell`. So in a pipe like
`chimera_detection`'s

```
vsearch --fastx_filter ... --fastaout - | vsearch --uchime_denovo - ...
```

the task's exit status is the **right-hand** command's. If the left
`vsearch` dies (bad input, partial OOM), the task is still marked
successful and a silently truncated `.uchime` table flows into the
occurrence table — exactly the failure mode that goes unnoticed on a
large dataset. There are 15 piped process scripts; only **two**
(`chimera_detection_post_cleave`, `merge_substring_otus`) currently set
`set -euo pipefail`, so protection is inconsistent.

**Question:** make strict-bash uniform via a global `process.shell`, or
per-script `set -euo pipefail`?

1. **Per-script `set -euo pipefail` (chosen).** Add the line to each
   piped script (matching the two that already have it). Explicit,
   visible at the point of use, and — crucially — the only approach that
   actually works uniformly (see the shebang finding below).
2. **Global `process.shell = ['/bin/bash', '-e', '-o', 'pipefail']`.**
   One config line. **Rejected:** the audit found a `#!/bin/bash`
   shebang at the top of a script *overrides* `process.shell` entirely
   (verified empirically — a shebang script ignored a global pipefail),
   so this would silently skip the 4 scripts that carry a shebang
   (`trim_primers`, `list_local_clusters`, and the two already-protected
   ones). A global flag that covers only 11 of 15 scripts is worse than
   an explicit per-script line.

**Audit (2026-06-21).** Empirically established, in this environment:
`swarm`, all five piped `vsearch` subcommands, `cat`, `sort`, `awk` all
exit 0 on empty input; `grep` with no match exits 1; a `#!/bin/bash`
shebang overrides `process.shell`; a SIGPIPE in `cmd | sort -n | head`
aborts under `pipefail` **even inside a `$()` assignment**, but a
failing/SIGPIPE `$()` in a *printf-argument* position does **not** abort.
With those facts, adding `set -euo pipefail` is **not** uniformly "just
add a line" — the 15 scripts split into three buckets:

- **Bucket A — add the line, no other change (9 scripts):**
  `chimera_detection` (the headline win), `rebuild_post_mumu_table`
  (also catches a currently-masked python failure), `global_dereplication`,
  `find_similar_sequences`, `build_expected_error_file`,
  `extract_expected_error_values`, `dump_software_versions` (its
  `$(tool --version | head)` is in printf-argument position, verified to
  survive a missing tool → the `[S68]` `n/a` path is preserved),
  `trim_primers` and `list_local_clusters` (both already carry a
  `#!/bin/bash` shebang but **no** `set` line — add it there).
- **Bucket B — needs a guard *before* the line (1 script):**
  `fake_taxonomic_assignment` pipes `grep "^>" | sed`; `grep` exits 1 on
  a header-less representatives fasta, so the bare `set -euo pipefail`
  would turn a legitimate empty result into a task failure. Mirror the
  `: > file` pre-create + trailing `|| true` that its sibling
  `fake_taxonomic_assignment2` already uses, *then* the line is safe.
- **Bucket C — the line is already present and is itself the hazard
  (1 script):** `chimera_detection_post_cleave` already has
  `set -euo pipefail` **and** a latent SIGPIPE bug —
  `lowest="$(sed ... | sort -n | head -n 1)"`. On the tiny CI fixture the
  sorted output fits the 64 KB pipe buffer so `sort` finishes before
  `head` closes (exit 0); on a real study with enough distinct cleaved
  sizes, `head` closing early SIGPIPEs `sort` (exit 141) and `pipefail`
  aborts the task. This is a **pre-existing bug** (independent of this
  rollout) that bites exactly the large-dataset case the adopting labs
  care about. Fix with a SIGPIPE-safe minimum (`sort -n | sed -n 1p`, or
  a one-pass `awk` min) — *not* another `set` line.

The remaining 4 are already correct: `merge_substring_otus` (already
`set -euo pipefail`; its `head` reads a file, not a pipe);
`fake_taxonomic_assignment2`, `build_distribution_file`,
`search_for_terminal_gaps` (each already guards its pipe with `|| true`).
Minor note: `search_for_terminal_gaps`'s `|| true` is over-broad — it
masks a `vsearch` failure as well as the intended `grep "^H"` no-match;
narrowing it to the `grep` is an optional cleanup.

So the user's instinct — per-script `set -euo pipefail` on the
safe scripts — is the right direction *and* the right approach, but it
is a one-liner only for Bucket A (9 of 15). Bucket B needs a guard in
the same change; Bucket C is a separate SIGPIPE fix that should ship
alongside. `-u` is safe for every Bucket-A script: each uses only
Nextflow `!{...}` / `${...}` interpolation or locally-assigned bash vars
(no unset references), matching the two scripts that already carry
`set -euo pipefail`.

**Proposed resolution:** option 1, in one change covering all three
buckets. New `[Sxx]`: "every piped process script runs under
`set -euo pipefail`; a failure in any stage of a pipe fails the task,
and the documented empty-result pipes (`grep` no-match) stay guarded."
Tests: (a) a process whose first pipe stage is forced to fail exits
non-zero instead of publishing a truncated artefact; (b) the
`fake_taxonomic_assignment` Bucket-B guard keeps a header-less input
succeeding with an empty `.results`; (c) a `chimera_detection_post_cleave`
fixture large enough to exceed the pipe buffer no longer aborts (the
SIGPIPE regression guard). Touching the existing `script:` blocks and
their comments needs the usual authorization.

Until D12 lands, the two per-process `set` lines stand (Bucket C's bug
included) and the other piped scripts remain unprotected.


## D13 — Default run-directory retention (`cleanup`) vs `-resume`

**Blocks:** `[S82]`
**Revises:** `cleanup` in `nextflow.config`; the README cleanup/`-resume`
notes
**Status:** `resolved` — option 2 (default off), implemented 2026-06-21
(`[S82]`)

**Resolution (2026-06-21):** option 2. `cleanup` flipped from `true` to
`false` in `nextflow.config`, so a successful run retains its `work/`
directories and `-resume` works across separate invocations. The option-3
`--cleanup` param knob was **dropped**: a top-level `cleanup` directive
reads `params` at config-parse time (it does not defer like a process
closure), so a `--cleanup`/`-c` param override would not reliably reach
it, and `nextflow config` cannot validate a param-driven value anyway.
Sites that want auto-reclaim set `cleanup = true` directly in their
`-c site.config` ([S75]) — the established override mechanism. Guarded by
`[S82]` (`tests/check-cleanup-default.sh`: `nextflow config` resolves
`cleanup = false` with no profile and under `-profile test`). The
original analysis follows, for the record.

`nextflow.config` sets `cleanup = true` at top level (the `test` profile
overrides it to `false` so nf-test can read work files). `cleanup`
deletes the per-task `work/` directories on **successful** completion.
For the target use case — multi-hour/day runs on very large datasets —
this has two costs the README already warns about but the default works
against:

- `-resume` across separate invocations needs `work/` to survive; with
  `cleanup = true` a successful run leaves nothing to resume from, so a
  follow-up run (e.g. adding Part C, or re-running after a downstream
  tweak) recomputes everything.
- a run that "succeeded but produced something wrong" has no work
  directories left for post-mortem inspection.

A footgun-by-default sits awkwardly against the project's "hard to
misuse" goal, and nf-core ships `cleanup` **off** by default for exactly
these reasons.

**Question:** keep `cleanup = true`, flip it off, or make it a knob?

1. **Status quo (`cleanup = true`).** Tidy by default; defeats `-resume`
   and forensics, as above. Documented but easy to get bitten by.
2. **Default `cleanup = false` (recommended).** Matches nf-core; serves
   the large-dataset / `-resume` workflow out of the box; post-mortem
   debugging stays possible. Cost: `work/` accumulates on scratch and
   must be cleaned by hand (the README already documents `rm -rf work/`),
   so it trades silent disk reclamation for resume-correctness.
3. **Expose `--cleanup` (param, default off).** Same default as option 2
   but lets a user opt back into auto-clean for throwaway runs. Cheap;
   composes with option 2.

**Proposed resolution:** option 2, optionally with the option-3 knob.
This changes a default, so it warrants a CHANGELOG entry and a one-line
README note ("`work/` is no longer auto-deleted; clean it by hand, or
set `cleanup = true` in a `-c` override / `--cleanup` for throwaway
runs"). The `test` profile's explicit `cleanup = false` is unaffected.
New `[Sxx]`: "`cleanup` defaults to `false`; a successful run retains
`work/` so `-resume` works across invocations." Testable via
`nextflow config` resolving `cleanup = false` with no profile (mirrors
the `tests/check-*.sh` config-resolution style).

Until D13 lands, `cleanup = true` stands.


## D14 — Offline / air-gapped container path

**Revises:** `[S08]` (extends it with `[S83]`); extends D10
**Status:** `resolved` — options 1 + 3, implemented 2026-06-21 (`[S83]`)

**Resolution (2026-06-21):** options 1 + 3, both realised **without new
code in the engine profiles**. (1) Documented the build-once-online,
run-offline-from-cache recipe in the README — it uses the existing [S08]
Wave profiles unchanged. (3) The "site-supplied image" override is
realised through the existing `-c site.config` mechanism ([S75]) rather
than a dedicated `--container` flag: a site enables the engine and sets
`process.container` in its `-c` and composes it with `-profile slurm`
(the executor profile), so Wave is never turned on. A dedicated
`--container` param was **rejected**: a lone flag could not also disable
Wave (the engine profiles hard-enable it), and a param read inside a
profile block evaluates at config-parse time so it would not reliably
reflect a CLI/`-c` override anyway (the same eval-order limitation that
sank D13's `--cleanup` knob). The `-c` path sidesteps both issues — it
sets the engine, the image, and (by not using an engine profile) leaves
Wave off, all in one place. Covered by `[S83]`
(`tests/check-offline-container.sh`: a site `-c` resolves
`process.container` + the engine with no `wave.enabled`; a plain
`-profile slurm` resolves no container). `conf/site.config.example` and
the README "Air-gapped clusters" section document both paths. Option 2
(freeze to a project-owned registry) remains the documented upgrade path
from D10 if a site cannot build its own image. The original analysis
follows, for the record.

D10 chose Wave-from-`environment.yml` with no freeze and no registry,
explicitly on the assumption that "the two adopting labs run on slurm
with **outbound network on the compute nodes**." For the broader
"portability to other HPC setups" goal, that assumption does not hold
everywhere: many clusters air-gap their compute nodes (and sometimes the
login node), so Wave — which resolves and builds the image at task start
— cannot reach the network from where tasks run. Such a site is left
with `-profile modules` as the only option, since `conda` may also be
blocked. There is currently no way to point the workflow at a
pre-built image.

**Question:** what offline story should the container profiles support?

1. **Document a "build once online, run offline" recipe (recommended,
   cheap).** On a connected node, run the pipeline (or `nextflow inspect`
   / a Wave pull) once so the Wave-built image lands in
   `singularity.cacheDir` / `apptainer.cacheDir` on shared scratch; then
   compute nodes reuse the cached `.sif` with no further network. Pure
   documentation + a note in `conf/site.config.example`.
2. **Freeze to a project-owned registry (D10 option 2).** Flip
   `wave.freeze` + `wave.build.repository` so Wave pushes a permanent
   image to ghcr.io. Self-owned artefacts, but needs a registry + token
   and a release step — heavier; deferrable.
3. **Add an optional `--container <uri>` override (recommended,
   cheap).** Let a site set `process.container` to a pre-pulled `.sif`
   path or a registry URI, bypassing Wave entirely. One param + a
   `withName`-free `process.container = params.container ?: null`,
   scoped so it is null (Wave path unchanged) unless set.

**Proposed resolution:** options 1 + 3 together — they are both low-cost
and cover the realistic air-gapped cases without committing to running a
registry (option 2 stays the documented upgrade path from D10). New
`[Sxx]`: "an air-gapped site can run from a pre-built image via the
container cache (build-once recipe) or a `--container` override, with no
network from compute nodes." Wiring is testable by `nextflow config`
(the override resolves to `process.container`); execution stays a manual
cluster smoke test, as for the rest of `[S08]`.

Sub-questions for the human:
- Is `--container` a single image for all tools (matches the single
  `environment.yml` image Wave builds today), or per-process? Single is
  almost certainly right here.
- Should the project commit to publishing a frozen image per release
  (option 2) for sites that cannot build their own, or leave that to the
  site? This is the only part that adds ongoing maintenance.

Until D14 lands, the Wave-online assumption from D10 stands and
air-gapped sites use `-profile modules`.


## D15 — Group step logs under a dedicated `<outdir>/logs/` tree

**Blocks:** no new `[Sxx]` (refines the existing layout authority `[S71]`)
**Revises on resolution:** `[S19]`, `[S04]`, `[S45]`, `[S59]`, `[S71]`, and
Part C's `_taxonomy.log` publish location (`[S61]`/`[S50]` sintax path)
**Status:** `superseded by [D16]` — the dedicated `logs/` tree stands, but
its internal `per_sample` / `occurrence_table` (data-mirroring) sub-layout
was replaced by the stage-based `part_a` / `part_b` / `part_c` layout
(2026-06-22, before any release). Originally: `resolved` — option 2
selected (2026-06-22).

`[S71]` routes every published artefact under `<outdir>`, but the
per-step **log** files sit interleaved with the data files they
describe: Part A logs land in `<outdir>/per_sample/` next to
`<sample>.{fas,qual,stats}` (`[S19]`), and the Part B six step logs
(`[S45]`) plus Part C's `_taxonomy.log` land in
`<outdir>/occurrence_table/` next to the tables and FASTA. A user who
wants only the results, or only the logs, has to filter by extension
across two directories.

**Question:** keep logs interleaved with data, or collect them under a
single dedicated directory?

1. **Status quo.** Logs stay beside the data they describe; no change.
2. **Dedicated `<outdir>/logs/` tree mirroring the data subdirs
   (recommended).** Step logs move to `<outdir>/logs/per_sample/`
   (Part A) and `<outdir>/logs/occurrence_table/` (Part B/C). Data
   files stay where they are. A second helper `log_dir('<subdir>')`
   (sibling of `publish_dir`) keeps routing in one place. Nextflow's
   `pipeline_info/` reports are unaffected — they are not step logs.
3. **Flat `<outdir>/logs/`.** All logs in one directory, no
   sub-structure. Simpler tree but mixes per-sample and global logs;
   filenames already disambiguate them.

**Resolution:** option 2 (2026-06-22, confirmed by the developer). The
existing `per_sample` / `occurrence_table` subdir names are reused under
`logs/` to minimise spec and test churn. This is a breaking change to
output locations for anyone scripting against the old log paths; it is
grouped with the other `[S71]` breaking changes in the migration note.

Consequences for the spec:
- `[S71]` gains the `<outdir>/logs/{per_sample,occurrence_table}/`
  layer and the `log_dir('<subdir>')` helper.
- `[S19]` / `[S04]`: Part A (and shadow) step logs move to
  `<outdir>/logs/per_sample/`; the data files (`.fas` / `.qual` /
  `.stats`) stay in `<outdir>/per_sample/`.
- `[S45]`: the six Part B step logs move to
  `<outdir>/logs/occurrence_table/`.
- `[S59]`: the closed `<outdir>/occurrence_table/` whitelist drops the
  six step logs (now data-only: `_table.tsv`, `_table.fas`, and the
  Part C assigned tables); a complementary guarantee is that
  `<outdir>/occurrence_table/` contains **no** `*.log`.
- Part C's `_taxonomy.log` moves to `<outdir>/logs/occurrence_table/`.


## D16 — Organise `<outdir>/logs/` by pipeline stage, not by data directory

**Blocks:** no new `[Sxx]` (refines `[S71]`; supersedes [D15]'s sub-layout)
**Revises on resolution:** `[S19]`, `[S04]`, `[S45]`, `[S59]`, `[S71]`,
`[S86]`, and Part C's `_taxonomy.log` location
**Status:** `resolved` — option 2 selected (2026-06-22); spec + code in
this commit series

[D15] created the dedicated `<outdir>/logs/` tree but named its
sub-directories after the **data** directories they mirror —
`logs/per_sample/` (Part A) and `logs/occurrence_table/` (Part B + Part
C). That mirroring has three frictions: `logs/occurrence_table/` holds
no occurrence table and commingles Part B with Part C; the `[S86]`
read-count summary — a Part A artefact — was published into
`logs/occurrence_table/`, so a Part A-only run created an
`occurrence_table` log directory with no occurrence table; and there is
no single place to see "everything one stage did".

**Question:** keep the data-mirroring sub-layout ([D15]) or regroup the
logs by the pipeline stage that produced them?

1. **Status quo ([D15]).** `logs/per_sample/` + `logs/occurrence_table/`.
2. **Stage-based layout (recommended).** Regroup as:
   - `logs/part_a/per_sample/` — Part A per-sample step logs ([S19],
     including `_notmerged` shadow siblings [S04]);
   - `logs/part_a/<basename>_read_counts.tsv` — the Part A-wide
     read-count summary ([S86]), a sibling of `per_sample/` (it is
     project-wide, not per-sample);
   - `logs/part_b/` — Part B's six step logs ([S45]);
   - `logs/part_c/` — Part C's `<basename>_taxonomy.log` (the sintax
     path's vsearch `--log`, or the stampa path's per-chunk
     `vsearch.log` slices gathered into one file).
   Only stages that actually run produce a directory, so the tree is
   truthful about what executed.
3. **Flat `logs/`** with stage-prefixed filenames. Rejected — loses the
   per-sample grouping and reads worse than sub-directories.

**Resolution:** option 2, snake_case (`part_a` / `part_b` / `part_c`) to
match the repository's `modules/local/part_*` filesystem convention.

Trade-off accepted: the logs tree no longer mirrors the **data** tree
(`per_sample/`, `occurrence_table/` are unchanged — renaming those is
`[S71]`'s much larger blast radius and out of scope), so finding a
result's build log now goes by stage (table → Part B → `logs/part_b/`)
rather than by matching leaf name. The data-dir/log-dir asymmetry is the
price of the more honest, stage-centric grouping. Done now, before any
release, so no published output path is broken twice.


## D17 — Which hard-coded threshold values stay fixed (not exposed)

**Blocks:** no new `[Sxx]` (records the boundary of the parameter
surface added for `[S17]`, `[S35]`, `[S42]`, `[S88]`–`[S90]`)
**Status:** `resolved` — fixed-constant list confirmed (2026-06-24)

Exposing the tunable thresholds (`[S88]`–`[S90]`, plus `[S17]`/`[S35]`/
`[S42]` promotions) raised the question of where to stop. The following
values were reviewed and deliberately **left hard-coded** because they
are structural to the method rather than knobs a user would tune:

1. **swarm `--differences 1`** (`global_clustering`,
   `list_local_clusters`). `d = 1` *is* the ASV definition this pipeline
   implements; changing it changes the method, not a threshold.
2. **vsearch `--id 1.0`** in `search_for_terminal_gaps`. The step detects
   sequences identical modulo terminal gaps — only `1.0` is meaningful.
3. **vsearch `--fastq_maxns 0`** in `filter_and_convert_to_fasta`. "Any
   ambiguous base drops the read" is intrinsic to exact ASVs (`[S65]`).
4. **vsearch sentinels** `--maxaccepts 0`, `--fasta_width 0`,
   `--rowlen 0`, and `--differences`/`--iddef` defaults that are not
   abundance/identity thresholds. These select "no limit" / "unwrapped"
   behaviour, not a tunable cutoff.

**Resolution:** keep 1–4 fixed. If a future use-case needs one of them,
re-open this decision and promote it the same way (`params` default +
schema range + `[Sxx]` + test) rather than editing the module in place.


## D18 — Delegate stampa's LCA to vsearch `--lcaout` instead of `bin/stampa_merge.py`?

**Blocks:** no new `[Sxx]` (evaluates whether `[S49]`'s last-common-ancestor
step could drop `bin/stampa_merge.py` in favour of vsearch's native
`--lcaout` / `--lca_cutoff`)
**Status:** `resolved` — option 1, keep `bin/stampa_merge.py`; the swap
is not behaviour-preserving and does not simplify (confirmed by the
developer, 2026-12-03)

Recent vsearch versions grow a native LCA facility on `--usearch_global`
(and `--search_exact`): `--lcaout FILENAME` writes one
`query\tlineage` row per query, and `--lca_cutoff REAL` (default `1.0`,
must be `> 0.5` and `<= 1.0`) sets the fraction of top hits that must
agree at a rank for that rank to survive. The question is whether the
`[S49]` scatter — currently `vsearch --usearch_global ... --userout` +
`bin/stampa_merge.py` — could collapse to a single vsearch call and
delete the helper.

**Question:** replace the `--userout` + `stampa_merge.py` LCA step with
vsearch `--lcaout`, or keep the current helper?

1. **Keep `bin/stampa_merge.py` (recommended).** The investigation
   (2026-06-30) found four obstacles, the first two decisive:

   - **Different LCA semantics — changes biological output and breaks a
     pinned test.** `stampa_merge.py`
     (`bin/stampa_merge.py:61-70`) wildcards each *disagreeing* rank with
     `*` but **keeps deeper agreeing ranks**: two hits `K|P1|C` + `K|P2|C`
     → `K|*|C`. vsearch `--lcaout` (`vsearch/src/results.cc:640-657`)
     walks ranks and **`break`s at the first rank below `--lca_cutoff`**,
     i.e. it *truncates*: the same two hits → `d:K` only (Class `C` is
     dropped). vsearch's default `--lca_cutoff 1.0` does match stampa's
     "all must agree" threshold — the divergence is purely
     truncate-vs-wildcard. `tests/python/test_stampa_merge.py` pins the
     `K|*|C` shape, so the swap would change results and fail `[S49]`.
   - **Forces a reference-format change that erases the stampa/sintax
     split.** `--lcaout` reads taxonomy from **sintax-format** DB headers
     (`tax=d:Bacteria,p:...`, parsed by `tax_split`). The stampa path
     deliberately consumes the *other* format — `>id <space> k|p|c|...`
     (`[S47]`, `--reference_dataset`) — and the workflow already has a
     separate sintax path (`--reference_dataset_sintax` +
     `--taxonomy_method=sintax`, `[S50]`/`[S61]`) for the sintax format.
     Routing stampa through `--lcaout` would require the sintax reference,
     collapsing the two methods into one and defeating the reason both
     reference flags exist.
   - **`--lcaout` emits only 2 columns; the `[S46]`/`[S49]` contract needs
     5.** `--lcaout` writes `query\tlineage` (`results.cc:531`), dropping
     **abundance**, **identity**, and the **references** accession list
     that `amplicon\tabundance\tidentity\ttaxonomy\treferences` requires.
     Recovering those three still needs `--userout` + a merge — so
     `stampa_merge.py` would not disappear; the design would gain a second
     output stream and a join (more moving parts, not fewer).
   - **Format / no-hit mismatches.** `--lcaout` lineages are
     comma-separated with rank prefixes (`d:..,p:..`), not the
     `|`-separated bare names stampa emits; and a no-hit query gets an
     empty second field (`results.cc:533-536`), whereas stampa emits the
     literal `No_hit` that `[S51]` / `[S66]` downstream depend on.

   The LCA *computation* in `stampa_merge.py` is ~10 trivial lines; the
   helper's real work is row assembly (parsing `;size=`, joining
   accessions, threshold→`No_hit`, pipe-delimited lineage). `--lcaout`
   replaces only the trivial part.

2. **Adopt vsearch `--lcaout`.** Single vsearch call, no helper, LCA
   maintained upstream. Costs: change `[S49]`'s documented LCA behaviour
   from wildcard-and-keep to truncate-at-first-disagreement (a method
   change, not a refactor — needs its own decision and re-pinned tests);
   require the sintax-format reference for the stampa method; and re-add a
   `--userout` join to recover abundance / identity / references. Net: not
   simpler and not behaviour-preserving.

**Proposed resolution:** option 1 — keep `bin/stampa_merge.py`. If the
project ever *wants* vsearch-native LCA, the real decision to make first
is "should the stampa method's truncate-vs-wildcard LCA behaviour change?"
— a `[S49]` spec change with new fixtures, not a mechanical swap. Re-open
this entry at that point.

Until D18 lands, the `--userout` + `bin/stampa_merge.py` scatter (`[S49]`)
stands and its tests stay green.


## D19 — fetch sub-workflow: provider, network testing, chaining, failures

**Blocks:** `[S97]`, `[S98]`, `[S99]`, `[S100]`, `[S101]`
**Status:** `resolved` — implemented, spec and tests reflect it.

Adds a standalone `fetch` entry workflow that downloads fastq files
for ENA/SRA bioproject and study accessions by wrapping `fastq-dl`.

**Resolution (developer, this thread):**

- **Accepted accessions** — bioproject `^PRJ(E|D|N)[A-Z][0-9]+$`
  (PRJEB / PRJNA / PRJDB) and study `^(E|D|S)RP[0-9]{6,}$`
  (ERP / DRP / SRP); run / sample / experiment accessions are
  rejected (`[S98]`). Both regexes are anchored and case-sensitive.
- **Tool + pin** — `fastq-dl=4.0.1`, declared as a per-process `conda`
  directive, not in `environment.yml` (`[S101]`).
- **Provider** — default `--provider ena`.
- **Input** — `--accession`, a single accession or a comma-separated
  list (`[S97]`).
- **Output layout** — one subfolder per accession, named after the
  accession (`[S100]`).
- **Testing boundary** — stub the network (both the resolve and the
  download stage) and test only the glue we own: validation (`[S98]`),
  entry isolation and per-accession fan-out (`[S97]`), the
  resolve→per-run topology (`[S99]`), the conda-directive /
  `environment.yml` invariant and the per-run failure behaviour
  (`[S101]`), and the published subfolder layout (`[S100]`). We do not
  re-test `fastq-dl`'s own download behaviour, per `[S00]`.
- **Invocation** — dispatched by `--accession` presence inside the
  entry workflow (`nextflow run main.nf --accession ...`), the same
  param-dispatch mechanism as the other modes (`[S02]`). Not `-entry
  fetch`: Nextflow's strict config parser (25.10+, default in 26.04)
  drops the `-entry` option ("use a param to run a named workflow").
  `--accession` is added as the sixth mutually-exclusive input-mode
  selector of `[S02]`.
- **Chaining** — the fetch mode is standalone for now; feeding fetched
  reads into Part A in one invocation is deferred to a later spec.
- **Partial failure / resume** — per-run tasks (a resolve stage feeds
  one download task per run). A failed run fails only its own task;
  runs that succeeded are published and cached; `-resume` retries only
  the failed runs. Chosen over a single per-accession task, which
  cannot both publish partial successes and retry only the missing
  runs under `-resume` (a zero-exit task is cached whole, so `-resume`
  would skip it; a non-zero task publishes nothing).

Resolved 2026-07-02: the fetch mode is implemented (`--accession`
dispatch, `resolve_runs` → per-run `download_run`), `[S97]`–`[S101]`
carry green `ci` tests, and their COVERAGE rows are `done`.


## D20 — optional post-mumu re-clustering for divergent markers

**Blocks:** `[S102]`, `[S103]`, `[S104]`, `[S105]`
**Status:** `resolved` — implemented, spec and tests reflect it.

Requested by Frédéric Mahé on behalf of a colleague (2026-07-09). For
very variable / fast-mutating marker genes (e.g. viral protein-coding
markers) swarm `d=1` ([S32]) over-splits into one fine OTU per variant
and mumu ([S43]) collapses only some of them by co-occurrence; a large
tail of near-identical variants remains. An **optional** coarse
clustering pass at a user-chosen similarity threshold (vsearch
`--cluster_size`, abundance-based greedy clustering) lumps that tail
into broader OTUs, further reducing the dataset before Part C.

It is deliberately **not** a replacement for swarm and **must stay
terminal and opt-in**: fixed-threshold greedy clustering is the
arbitrary-threshold approach swarm/mumu were designed to move past, so
it runs last, on the fully-curated post-mumu table, and is never
layered *inside* the curation chain (not before mumu / substring-
merge). Default OFF — when off, Part B's output is byte-identical to
before.

**Resolution — the four locked decisions (2026-07-09):**

- **D-a — Output mode: replace + feed Part C.** When enabled, the
  reclustered table becomes `part_B.out.table`; Part C and the final
  deliverable use the reduced set. The fine pre-recluster table is
  **not** published. Implemented by gating
  `rebuild_post_mumu_table` / `extract_mumu_fasta`'s `publishDir` on
  `!params.recluster_id` and publishing the coarse `_table.tsv` /
  `_table.fas` from `recluster_merge` / the aliased fasta extractor
  instead (`[S105]`).
- **D-b — Enable style: opt-in by value.** A single param
  `--recluster_id` doubles as the on/off switch and the identity
  threshold (`null` default = OFF; e.g. `0.97` enables). Matches the
  `--slurm_array_size` (null=off) precedent. Gating in the subworkflow
  is a single compile-time param check (`[S102]`).
- **D-c — Merge metadata: centroid wins.** Per-OTU metadata is taken
  from the vsearch centroid (the most abundant member under
  `--cluster_size --sizein`). Members' distinct sequences are
  discarded; only their read counts are summed into the sample columns
  (`[S104]`).
- **D-d — Renumber, restart at 1.** OTUs are renumbered `1..N` after
  the collapse, like `[S44]`; contiguous IDs, no gaps (`[S104]`).

`0.97` is documented as a *starting* value only — divergent viral
markers often need lower (0.90–0.95); `--recluster_iddef` (default `2`,
the vsearch default excluding terminal gaps) matters for markers with
indels / length variation. The `recluster_*` tuning knob is inert
without the master switch: `--recluster_iddef` at a non-default value
with no `--recluster_id` aborts at startup (`[S102]`).

Resolved 2026-07-10: the pass is implemented (`recluster_search` →
`recluster_merge`, `bin/recluster_otu_table.py`), gated in both
`part_B` and `part_B_shadow`, `[S102]`–`[S105]` carry green tests, and
their COVERAGE rows are `done`.


## D21 — reference preparation: standalone `bin/` tool first

**Blocks:** `[S119]`, `[S120]`, `[S121]`, `[S122]`, `[S123]`, `[S124]`,
`[S125]`. Related: `[S47]`,
`[S73]`, `[S114]`–`[S117]`, `[S109]`.
**Status:** `resolved` — standalone tool, no pipeline mode
(developer, 2026-11-02).

Raised 2026-09-22 (draft plan `TBD_20260922_databases.md`, not
committed). SILVA, PR2, UNITE and BoLD do not ship the stampa or sintax
header formats that Part C reads (`[S47]`), so users reformat
references by hand, and `check_reference` (`[S114]`) rejects the
mistakes late. Measured on a hand-made SILVA 144 sintax reference
(`sed` rewrite of rank names): 235,288 headers rejected as `format`.
The hand-made stampa reference passed the check but gave 8,933
sequences the lineage of another rRNA copy of the same genome (the
taxmap was keyed on the accession alone), which no header check can
see.

**Resolution (developer, 2026-11-02):**

- **Shape** — a standalone helper, `bin/prepare_silva.py`, documented
  in the README and tested with pytest. The workflow does not call it:
  no selector, no process, no `[S02]` change. A pipeline mode (draft
  plan, Q9) is deferred until a second source (PR2, UNITE) gives a
  shared converter to wrap.
- **Source** — SILVA SSU only, from the three files of a release:
  `tax_slv_ssu_<release>.txt`, `taxmap_slv_ssu_ref_nr_<release>.txt`
  and a `SILVA_<release>_SSURef*_tax_silva*.fasta`. No download
  (draft plan §3).
- **Two outputs, not one hybrid file** (draft plan, Q2) — the stampa
  and the sintax lineage keep different ranks and replace different
  characters, so one header cannot serve both.
- **Ranks** (Q4) — stampa keeps every SILVA rank, annotated as
  `rank__name`, and SILVA's names as they are; sintax keeps the ranks
  vsearch reads (`d k p c o f g`), because vsearch silently ignores any
  other rank letter.
- **Sintax placeholders and organisms** (developer, 2026-11-02) —
  vsearch counts the names of each rank independently, so a name
  shared by unrelated lineages pools their votes. In SILVA 144,
  1,642 paths end in `Incertae Sedis` (up to six in a row), and
  `uncultured bacterium` is the organism of 187,609 sequences in 4,707
  lineages. Two rules apply to the sintax output only; stampa is left
  as is for now:
  - placeholders (`uncultured`, `Incertae Sedis`, `Unknown Family`,
    `X--other`) take the name of their nearest non-placeholder
    ancestor as a prefix (`[S123]`): `c:Fidelibacterota_Incertae_Sedis`.
    An `X--other` name also serves as an ancestor, under its own name:
    it names a group ("other members of X"), and skipping it left 82
    placeholder homonyms in SILVA 144;
    The word is kept (not PR2's `_X`), because `uncultured` and
    `Incertae Sedis` do not mean the same thing. Measured on 138.1,
    138.2 and 144: no renamed placeholder ends up under two parents,
    and 2 `--other` names do (SILVA 144, reported by `[S125]`);
  - the organism becomes `s:Genus_epithet` only when its genus agrees
    with the lineage's genus and its second word is an epithet;
    otherwise it is omitted (`[S124]`). SILVA's organism is the source
    organism of the record (host genomes, `metagenome`), not a species
    of the lineage. Kept: 24.8% (138.1), 24.4% (138.2) and 9.4% (144)
    of the sequences. Species whose genus SILVA renamed
    (`Lactiplantibacillus / Lactobacillus plantarum`) are lost: mapping
    them needs a synonym table (NCBI, LPSN), a separate decision. An
    omitted `s:` counts as a vote against the species in vsearch, so
    the omission makes species calls more cautious, never more
    confident (measured with vsearch 2.32);
  - the remaining homonyms (true homonyms such as the genus
    *Tricholoma*, species split across SILVA clades such as
    *Candida albicans*) are reported, not renamed (`[S125]`).
- **Sequences** (Q6) — `U` becomes `T`; nothing else changes.
- **Identifiers** (Q5) — SILVA's `accession.start.stop`, which must be
  unique; a duplicate stops the tool.
- **Releases** — checked against SILVA 138.1, 138.2 and 144, whose
  files differ (rank sets, NR99 or full SSURef fasta, `trunc` or not;
  `[S122]`).


## D22 — full-reference check before Part C assignment

**Blocks:** `[S114]`, `[S115]`, `[S116]`, `[S117]`. Related: `[S73]`,
`[S94]`, `[S111]`, `[S112]`, `[S113]`, `D08`.
**Status:** `resolved` — implemented, spec and tests reflect it
(2026-10-31, `[S114]`–`[S117]`).

Raised 2026-10-31. The startup checks (`[S73]` format sniff, `[S111]`
majority guard) read only the **first** header of a reference, by
design: `D08` forbids parse-time filesystem work beyond a declared
input's header, and `[S94]` bounds that read. Defects further down the
file therefore surface late, or not at all. Measured on the stampa path
(`vsearch --usearch_global` + `bin/stampa_merge.py`, `LC_ALL=C`):

| Header defect (not on line 1)        | Outcome today                               |
|--------------------------------------|---------------------------------------------|
| non-ASCII, valid UTF-8               | works                                       |
| CRLF line endings                    | works (vsearch strips the `\r`)             |
| empty rank (`A\|\|C`)                | passed through as is                        |
| invalid UTF-8 (Latin-1 `é`)          | crashed after vsearch; fixed by `[S112]`     |
| tab in a header                      | crash (`ValueError`) after vsearch          |
| header without a lineage             | crash (`ValueError`) after vsearch          |
| trailing space after the lineage     | **silent**: last rank becomes `Genus ` |
| two spaces after the accession       | **silent**: lineage starts with a space     |

The crashes happen after the most expensive step (exhaustive search,
`[S108]`); the silent cases change the LCA (`[S49]`, `D18`) without any
signal. `[S112]` already makes the helpers pass non-UTF-8 bytes through
unchanged; silently *repairing* taxonomy (trimming spaces, etc.) is
ruled out, because it would change scientific results invisibly.

**Proposal.** A `check_reference` process at the start of Part C reads
the whole reference once (plain, `.gz`, `.bz2`) as an ordinary task
(compute node, not parse time), gates the assignment (the assignment
consumes its output), and writes a short report under `logs/part_c/`
(line numbers, first few offending headers). `-resume` reuses its
result. Draft classification:

- **Errors (abort before assignment):**
  - a header that does not match the method's format (stampa:
    `>id <lineage>`; sintax: `>id;tax=…;`), on any line;
  - invalid UTF-8;
  - a tab or another control character in a header;
  - duplicate accessions (the majority step currently overwrites
    them silently);
  - with `--majority_assignment`, a comma in any accession (`[S111]`
    extended to the whole file).
- **Warnings (reported, run continues):**
  - extra or trailing whitespace around the lineage;
  - empty ranks;
  - `*` inside a lineage (collides with the LCA wildcard);
  - very uneven lineage depth across the file.

Rejected alternative: a "check and normalise" process that also writes
a cleaned copy used downstream. More forgiving, but it copies a
multi-GB reference on every run and still rewrites headers behind the
user's back. A cleaned reference belongs to the preparation mode
(`TBD_20260922_databases.md`, proposed `D21`), whose output would pass
this check by construction.

**Open questions:**

1. Is the error / warning split above right? In particular, should
   the whitespace cases (silent result changes) be errors rather than
   warnings?
2. Should warnings be promotable to errors (e.g. a
   `--strict_reference` flag), or stay advisory?
3. Report format and location: a TSV (`line`, `accession`, `issue`)
   under `logs/part_c/`, or only a summary in the error message?
4. Should the shadow path's sintax reference (`[S50]`, `[S64]`) be
   checked by the same process (same rules, sintax grammar)?
5. Does the check run on every Part C run, or can it be skipped
   (`--skip_reference_check`) for references already known to be
   clean, given that `-resume` already caches it?

**Resolution (2026-10-31, confirmed by the developer):**

1. **Error / warning split.** Extra or trailing whitespace around the
   lineage becomes an **error**: it changes results silently, and the
   fix is easy for the user. Empty ranks stay a **warning**: tested
   (`[S113]`), they neither crash nor shift columns; the only oddity is
   a nameless majority winner (` (2/3)`). A `*` inside a lineage stays
   a **warning**: users may use it. Uneven lineage depth is expected
   and is **not reported** at all.
2. **No `--strict_reference`.** Warnings stay advisory; anything that
   changes results is an error by definition (answer 1).
3. **Report:** a TSV (`line`, `accession`, `issue`) under
   `logs/part_c/`, plus a short summary (counts, first few offending
   headers) in the abort or warning message.
4. **Shadow reference:** checked by the same process, with the sintax
   rules; a file passed to both flags is checked once per grammar.
5. **No `--skip_reference_check`.** The check runs on every Part C run;
   `-resume` caches it, so its cost is paid once per reference.

Specified as `[S114]` (process, scope, gating), `[S115]` (errors),
`[S116]` (warnings) and `[S117]` (report and messages).


## D23 — Nanopore layout: pooling fastq chunks, recursive discovery

**Blocks:** `[S128]`, `[S129]`, `[S130]`, `[S131]`, `[S132]`,
`[S133]`. Related: `[S13]`, `[S14]`, `[S70]`, `[S126]`, `D03`.
**Status:** `resolved` — confirmed by the developer (2026-11-03).

Raised 2026-11-03 from a user report. MinKNOW writes demultiplexed
reads as `fastq_pass/barcodeNN/<prefix>_0.fastq.gz`,
`<prefix>_1.fastq.gz`, `<prefix>_2.fastq.gz`, ... (one file per chunk
of reads). Pointed at a barcode folder, discovery pairs `_1` with
`_2` through canonical row 7 (`[._]1.<ext>`) and sends them to
`merge_fastq_pairs`, where almost nothing merges; `_0`, `_3`, ...
become separate single-end samples named after the chunk files. No
warning is printed, because every R1 found its R2.

Automatic pooling was rejected: MinKNOW and dorado naming varies
across versions, and a false positive would silently pool distinct
samples. Detection is used only to warn. The current defaults
(`--max_ee`, swarm `d`) are tuned for Illumina reads; the goal here is
to let users experiment with Nanopore data, not to tune for it.

**Resolution:**

1. **`--pool_fastq_by_folder`** (default `false`), a layout flag:
   each first-level subfolder of each `--fastq_folder` entry becomes
   one single-end sample named after the subfolder; all its fastq
   files are pooled; pairing is off (`[S128]`). `unclassified/` is
   treated like any other subfolder. Fastq files sitting directly in
   a listed folder are ignored with a warning; a subfolder holding no
   fastq file is skipped with a warning; when no subfolder holds a
   fastq file the run stops, as in `[S126]`.
2. **Pooling process** `pool_fastq` (`[S129]`): concatenates the
   files in sorted path order into `<sample>.fastq.gz` (`.gz` copied
   as is, plain files gzipped, `.bz2` re-compressed to gzip) and
   writes `<sample>_pooling.log` with the file count. It runs for
   every sample with more than one fastq file. Inspired by the
   developer's pooling script.
3. **Chunk-series warning** (`[S130]`): without pooling, a folder
   holding `<prefix>_0`, `<prefix>_1`, `<prefix>_2`, ... (same
   prefix, `_0` present, at least three numbers) triggers a warning
   that names the folder and the flag; the run carries on. A plain
   `_1` / `_2` pair stays silent. An error was rejected: a legitimate
   `sample_1` / `sample_2` pair must not block a run.
4. **`--fastq_recursive`** (default `false`, `[S131]`): discovery
   descends into every subfolder; pairing stays within one folder;
   name collisions abort per `[S13]`. Opt-in because a recursive
   scan from a run root would pick up `fastq_fail/`, Nextflow `work/`
   folders or old results.
5. **Samplesheet pooling** (`[S132]`, amends `D03`): several
   single-end rows sharing a `sample` value are pooled.
6. **`--fastq_recursive` and `--pool_fastq_by_folder` are mutually
   exclusive** (`[S133]`): pooling already looks one level below
   `fastq_pass/`; combining them would turn `fastq_fail/` barcodes,
   `work/` subfolders and nested folders into samples. Both are
   folder-scan options, so setting either with `--input` also stops
   at startup.


## D24 — Silent empty occurrence table

**Blocks:** `[S135]`. Related: `[S35]`, `[S34]`, `[S126]`, `[S134]`,
`D23`.
**Status:** `resolved` — confirmed by the developer (2026-11-09);
implemented, spec and tests reflect it.

Raised 2026-11-09 from a user report: Nanopore 16S/18S amplicons
(515F/926R, about 550 bp), basecalled with a fast model because the
on-board GPU is limited. Part A and Part B finished without any
error, but Part C produced no assignment. The only hint was buried
in `<basename>_superstring_clustering.log`: vsearch reported
`0 clusters, 0 singletons`, because the occurrence table it reads was
already empty.

The `[S35]` filter (`chimera == "N" && ee/length <= --max_ee &&
(abundance >= --min_abundance || spread >= --min_spread)`) rejected
every cluster: with a few percent of errors per base, nearly every
read is a unique sequence, swarm (`d = 1`) builds tiny clusters,
representatives below `--chimera_minsize` get no uchime status
(`NA`), and the abundance / spread arm fails. Nothing tells the user
which filter emptied the table, or that it is empty at all.

**Open questions:**

1. Warn and continue, abort, or warn without details?
2. Where do the per-filter counts live?

**Resolution (2026-11-09, confirmed by the developer):**

1. **Warn and continue.** The run goes on (Part C on an empty
   table, as today), but Part B logs one short console warning
   (`[S134]`) and writes the details to `.nextflow.log` (`[S126]`
   pattern). Aborting was rejected: a Part B-only run with an empty
   table is still a legitimate (if disappointing) result, and the
   published logs are useful for diagnosis.
2. **Per-filter counts.** `bin/build_filtered_contingency_table.py`
   prints one summary line on stderr: clusters reaching the filter,
   clusters kept, and clusters rejected by each arm (not exclusive:
   a cluster failing several arms counts under each). The line is
   captured by `build_occurrence_table` in an internal (unpublished)
   log, so `logs/part_b/` keeps its current file list (`[S45]`), and
   the warning's detail text in `.nextflow.log` carries the counts
   and names the flags to relax.

Specified as `[S135]`.


## D25 — Minimum vsearch version

**Blocks:** `[S136]`. Related: `[S68]`, `[S69]`, `[S106]`.
**Status:** `resolved` — confirmed by the developer (2026-11-09);
implemented, spec and tests reflect it.

Raised 2026-11-09 from the same user report. The user ran the
workflow with a vsearch older than 2.32.0 (the `[S69]` pin) taken
from their own PATH. Before 2.32.0, `--fastq_qmax` defaults to 41
and vsearch aborts on any higher score; Nanopore (and PacBio HiFi)
reads exceed it, so `filter_and_convert_to_fasta` crashed. The user
patched the module (`--fastq_qmax 90`) instead of switching to the
pinned environment. `[S68]` records the versions but checks nothing.

**Open questions:**

1. Abort, warn, or warn on any difference from the exact pins?
2. Which tools are checked?

**Resolution (2026-11-09, confirmed by the developer):**

1. **Abort** when vsearch is older than **2.32.0** (or missing, or
   its version is unreadable), with a message naming the version
   found, the minimum, and the conda / container profiles. A
   warning was rejected: the run would crash later anyway, with a
   cryptic vsearch error. An exact-pin comparison was rejected: a
   newer vsearch is fine, and users on HPC module systems rarely get
   the exact pinned build.
2. **Only vsearch.** It is the only tool with a known
   version-dependent failure (`[S106]`). The other tools stay
   recorded only (`[S68]`).
3. The check is a process (tools may only be visible on compute
   nodes, through conda, modules or containers), run once per run
   in every mode that uses vsearch (not the standalone fetch mode).
   It does not gate the other processes: the run stops as soon as
   the check completes, which is seconds after start. The minimum
   stays 2.32.0 when the `[S69]` pin moves forward: it records the
   oldest version the workflow works with, not the pinned one.

Specified as `[S136]`.


## D26 — Skipping mumu (`--skip_mumu`), and `--skip_trimming`

**Blocks:** `[S137]`, `[S138]`, `[S139]`. Related: `[S20]`, `[S40]`–`[S45]`,
`[S56]`, `[S102]`, `[S105]`, `[S107]`.
**Status:** `resolved` — confirmed by the developer (2026-11-18).

mumu ([S43]) merges a less abundant OTU into a similar parent when the
child co-occurs with the parent in at least `1 - --percentage` of the
child's samples. In a mock community, or any dataset whose samples
barely differ, almost every OTU co-occurs with every other: distinct
strains and species then get merged, which is exactly what a mock
study measures. With one or two samples, co-occurrence is 100% by
construction. The only way to cancel mumu today is
`--similar_id 1.0` (checked on a 3-OTU table: no match, table
unchanged), but mumu and the similarity search still run, and the
results do not record that curation was off.

**Open questions:**

1. Option name.
2. What the `cloud` and `chimera` columns hold when mumu is skipped.
3. What happens when `--similar_id`, `--similar_query_cov` or
   `--similar_maxhits` is set together with the option.
4. What happens to `<basename>_post_clustering_curation.log` ([S45]).
5. What happens to the `clusters_mumu` column of
   `<basename>_read_counts.tsv` ([S107]).
6. Interaction with re-clustering (`--recluster_id`, [S102]).
7. Interaction with the shadow Part B path ([S56]).

**Resolution (2026-11-18, confirmed by the developer):**

1. **`--skip_mumu`** (default `false`), following the nf-core
   `skip_` convention. For consistency, `--no_trimming` becomes a
   deprecated alias of a new **`--skip_trimming`** ([S20]): it keeps
   working but logs a deprecation warning, and setting the two flags
   to different values stops the run at startup.
2. **Same as after mumu** (`cloud = "NA"`, `chimera = "N"`). The
   workflow skips `extract_otu_fasta`, `find_similar_sequences` and
   `run_mumu`, and hands the `trim_metadata_for_mumu` table (same
   shape as mumu's output) straight to `rebuild_post_mumu_table`. The
   result is exactly the table of a mumu run that merged nothing.
   Keeping the swarm cloud sizes was rejected: it needs a separate
   finalize step for little gain.
3. **Abort at startup**, naming `--skip_mumu`, when one of them has a
   non-default value (the `[S102]` rule for inert knobs).
4. **Published, with a one-line notice** (`mumu skipped
   (--skip_mumu)`), so the results record the choice and `[S45]`'s
   six non-empty step logs stay six.
5. **Kept**, with the same values as `clusters_merged` (nothing was
   merged): the header stays stable for downstream scripts.
6. **Allowed.** Re-clustering runs on the table after substring
   merging, as rebuilt by `rebuild_post_mumu_table`.
7. **Same switch**: the shadow path also skips mumu.

A startup warning for runs with very few samples is recorded
separately as `D27`.

Specified as `[S137]` (wiring and output), `[S138]` (inert knobs) and
`[S139]` (`--skip_trimming`).


## D27 — Warning for runs with very few samples

**Blocks:** `[S140]`. Related: `[S43]`, `[S134]`, `[S137]`, `D26`.
**Status:** `resolved` — requested by the developer (2026-11-20); the
details below were chosen during implementation and are up for
review.

With one or two samples, mumu's co-occurrence test ([S43]) is
satisfied trivially, so mumu merges every similar OTU pair whose
abundances allow it. Users may not know that `--skip_mumu` exists.

**Resolution (2026-11-20):**

1. **Warn and continue** (no abort): a one-sample or two-sample run is
   legitimate, and the user may want mumu anyway.
2. **Threshold:** fewer than 3 samples (the `<project>_<N>_samples`
   count, empty samples included, [S09]).
3. **Silent with `--skip_mumu`**, since the advice is already
   followed.
4. **Regular Part B path only.** The shadow samples mirror the regular
   ones ([S04]), so a second warning would repeat the first.
5. One console line, at most 73 characters ([S134]), with no detail
   line in `.nextflow.log`.

Specified as `[S140]`.


## D28 — Reference-bound memory from the reference file itself

**Blocks:** a change to `[S79]` (and `[S07]`'s taxonomic-assignment
tier). Related: `[S47]`, `[S49]`, `[S50]`, `[S64]`, `[S75]`, `[S114]`.
**Status:** `resolved` — requested by the developer (2026-12-02).

Under `-profile slurm`, `assign_taxonomy_stampa` and
`assign_taxonomy_sintax` both ask for `--reference_size_gb × 4 ×
attempt` GB (8 GB × attempt when unset). One value cannot fit two
references of different sizes. On GenoToul (IRIS runs, 2026-11), the
value was chosen from the stampa reference, so every shadow sintax
task was killed on its first attempt (exit 137, 4 GB) and succeeded
on retry (8 GB):

| step   | reference                     | on disk  | uncompressed | peak_rss | peak / uncompressed |
|--------|-------------------------------|----------|--------------|----------|---------------------|
| stampa | SILVA 144, V4-trimmed `.fas`  | 333 MB   | 333 MB       | ~0.7 GB  | ~2.3×               |
| sintax | SILVA 144 sintax `.fasta.gz`  | 322 MB   | 1518 MB      | 4.7 GB   | ~3.3×               |

(`peak_rss` as printed by the Nextflow trace, in binary units.)

**Proposal:** each process computes its memory from the reference it
actually receives (its `reference_dataset` input; a dynamic directive
can read a task input, checked on Nextflow 26.04):
`uncompressed size × 4 × attempt`, with a floor. The factor 4 is the
current one and covers both observed ratios.

Questions:

1. **Compressed references** (`.gz` / `.bz2`, accepted by `[S47]` /
   `[S64]`). The size on disk underestimates the memory need (4.7× here
   for gzip). Options:
   - (a) a fixed ratio per format. Simple, but a guess: a ratio of 4
     would have given 5.1 GB here, just above the peak.
   - (b) the gzip trailer (uncompressed size modulo 4 GiB). Wrong
     for references over 4 GiB and for multi-member files (bgzip);
     no equivalent for bz2.
   - (c) `check_reference` (`[S114]`) already reads the whole
     reference: it also reports the uncompressed byte count, passed
     to the assignment processes as a value input. Exact for every
     format, at the cost of one more process output.
   Proposed: (c).
2. **`--reference_size_gb`**: deprecated but still honoured as an
   override (warning, like `--results_folder`, `[S71]`), deprecated
   and ignored, or removed? Proposed: deprecated, still honoured for
   one release.
3. **Floor** for tiny references (test fixtures, small custom
   databases). Proposed: 2 GB × attempt.
4. **The `[S79]` startup warning** for an unset `--reference_size_gb`
   no longer has a reason to exist. Proposed: drop it; keep the
   `--dataset_size_gb` one.

**Resolution (2026-12-02):** the developer chose every proposal:

1. **(c)** `check_reference` counts the uncompressed bytes while it
   reads the reference and writes them to a file; the subworkflow
   passes the count to `assign_taxonomy_stampa` /
   `assign_taxonomy_sintax` as a value input
   (`val reference_bytes`), read by their slurm `memory` rule.
2. `--reference_size_gb` is **deprecated but still honoured** for one
   release: when set, it overrides the computed value
   (`reference_size_gb × 4 × attempt` GB, as before) and the run logs
   a one-line deprecation warning.
3. Floor: **2 GB × attempt**.
4. The `[S79]` warning for an unset `--reference_size_gb` is
   **dropped**; `resource_size_warnings` keeps the `--dataset_size_gb`
   warning only. The developer authorized rewriting the existing
   `resource_size_warnings` tests and adding the new input to the
   existing `assign_taxonomy_*` process tests.

Specified as `[S79]` (amended), `[S141]` and `[S142]`.


## D29 — Cluster cleaver loses the cluster of the last sub-seed

**Blocks:** a change to `[S22]`; `[S143]`. Related: `[S32]`.
**Status:** `resolved` — found while writing `[S143]`, fix requested
by the developer (2026-12-02).

`bin/cluster_cleaver.py` (`struct_parse`) stops reading the struct
file as soon as it has met every sub-seed: on the line after the last
one, it checks `number_of_seeds == 0` and breaks **before** the
current cluster is saved. A cluster is saved only when the next
cluster starts. So the cluster holding the last sub-seed (in struct
order) is cleaved only if that sub-seed is its last struct line and
another cluster follows; a cluster at the end of the file is never
saved. In practice, a run usually loses one cleaved cluster: its
sub-seed stays merged into the global seed.

Reproduction (2026-12-02): two single-end samples, amplicons A and B
one substitution apart, A dominant in sample 1 and B in sample 2.
`swarm` puts both in one global cluster, the cleaver selects B (a
per-sample seed in 1 of 2 samples), and the occurrence table still
has one OTU. With one unrelated cluster appended to the struct file,
the split appears.

The legacy `OTU_cleaver.py` behaves the same way, and `[S22]` asks for
its byte-exact output. The golden fixture of
`tests/python/test_cluster_cleaver.py` avoids the bug on purpose
(clusters Z and W).

**Resolution (2026-12-02):** fix it. `struct_parse` saves the current
cluster before it stops reading, and saves the last cluster at the end
of the file. It stops only at a cluster transition once every sub-seed
has been met, so the cluster of the last sub-seed is read to its end.
`[S22]` keeps the legacy output for every input the legacy handled
correctly (the golden fixture), and adds the two cases above.
`[S143]` pins the end-to-end consequence.


## D30 — Cluster cleaver audit

**Blocks:** a change to `[S22]`; `[S144]`. Related: `D29`, `[S09]`,
`[S25]`, `[S17]`.
**Status:** `resolved` (developer: items 2 to 6 on 2026-12-02,
item 1 on 2026-12-03).

A coverage audit of `bin/cluster_cleaver.py` (2026-12-02: real
`swarm`/`vsearch` inputs, 900 random cases plus hand-made ones, run
through `build_filtered_contingency_table.py`) found no lost or
double-counted read with default settings, and these defects:

1. **Representative of a sub-cluster (B1, B2).** Members are sorted by
   decreasing abundance, then name, and the first one becomes the
   seed. A member that ties with the sub-seed and sorts first by name,
   or a grafted amplicon more abundant than the sub-seed, takes its
   place (15 of 900 random cases). The tables stay correct; the OTU
   takes the name and sequence of an amplicon that did not define the
   split. **Decision (2026-12-03):** keep that order, the most
   abundant member leads, ties broken by name (`[S144]`). swarm picks
   its seeds by decreasing abundance, then name (checked with swarm
   3.1.7), so the global seed always leads its root sub-cluster; it
   can lose only to a grafted member tied with it, which needs a
   global seed of at most 2 reads. A first decision (2026-12-02: the
   sub-seed always leads) was dropped: it changed golden cluster F,
   which the developer kept untouched. A sub-seed can tie with a
   member that sorts first by name in real swarm output (gg 40, ff 6
   one difference away, bb 6 one difference from ff only): bb leads.
   `build_filtered_contingency_table.py` keys OTUs by name, cleaved
   files last: a root sub-cluster that keeps the global seed's name
   replaces the run-wide row, otherwise that row has no reads left and
   is skipped; tested in `[S144]`.
2. **Graft target that is a sub-seed (B3).** With `--min_cluster_size
   0`, a sub-seed that is the target of a graft is met twice as a son:
   its sub-cluster is reset and the light swarm's seed is lost from
   the output, so `total` no longer matches the sample columns.
   **Fix.**
3. **Sub-seed met only as a father (B4).** With `--min_cluster_size`
   at most 1, a light swarm's seed that is a sub-seed is never a son,
   so it is never detected. **Fix.**
4. **Clusters re-emitted without a split (B5).** A global seed that
   is also a per-sample seed can stay in the sub-seed list; its
   cluster is then written out whole, contrary to `[S22]`. **Fix:**
   only clusters with at least one sub-seed other than their global
   seed are written out.
5. **Threshold denominator (B6).** The threshold counted only samples
   with per-sample rows (empty samples left out), counted them as
   changes of sample name between lines, and compared a float product
   (`0.07 × 100 = 7.000000000000001` rejects 7 of 100). **Fix:** the
   denominator is the run's sample count, empty samples included
   (`[S09]`), passed as `--samples` (the `N` of the basename, `[S25]`);
   without `--samples`, the number of distinct sample names; the
   comparison is exact.
6. **Robustness (B7).** A fasta problem was reported on stdout (lost
   from the log); a blank line in the per-sample stats crashed; an
   amplicon name holding `_` silently disabled cleaving. **Fix:**
   message on stderr and non-zero exit; blank lines skipped; names
   parsed on `;size=` only.

**Resolution of items 2 to 4:** sub-clusters are built from the
cluster's tree, its struct links (graft links included) read as
undirected edges: each amplicon joins the sub-cluster of the nearest
sub-seed on its path to the global seed, itself if it is a sub-seed,
the global seed's otherwise. This gives the same result as the former
father-son walk on every tree it handled, regardless of line order.



## D31 — Post-cleave chimera search sees stale run-wide seeds

**Blocks:** `[S145]`. Related: `[S22]`, `[S37]`, `[S144]`, `D30`.
**Status:** `resolved` — found while auditing the cleaver, fix
approved by the developer (2026-12-03).

`chimera_detection_post_cleave` runs uchime_denovo on the pre-cleave
representatives plus the cleaver's `.fas2`. A cleaved cluster is then
present twice: its run-wide representative, at the mass of the whole
cluster, and its sub-clusters, at their own masses. The run-wide
record does not become an OTU (`[S144]`), but uchime can still use it
as a parent, at an abundance no final OTU has.

Reproduction (2026-12-03, vsearch, default `--abskew 2`): pre-cleave
`pp` (20 reads), `gg` (10) and `qq` (3), `qq` the first half of `gg`
joined to the second half of `pp`; `gg` cleaved into `gg` (5), `bb`
(3) and `cc` (2). With the run-wide `gg;size=10` in the input, `qq` is
flagged `Y`; without it, `N` (no final OTU but `pp` holds at least
twice `qq`'s reads). The legacy pipeline behaves the same way.

**Resolution (2026-12-03):** the cleaver also writes
`<basename>_<sfx>.cleaved`, the global seed of each cluster it
cleaved; `chimera_detection_post_cleave` drops those records from the
pre-cleave representatives before adding the `.fas2`. The list names
the global seed even when the root sub-cluster is led by another
member (`[S144]`), which a match on the `.fas2` names would miss.
`build_occurrence_table` stays as it is: it already skips the
replaced seeds (developer, 2026-12-03).


## D32 — Dataset-bound memory from the data itself

**Blocks:** a change to `[S79]` (and `[S07]`'s dataset-bound tiers).
Related: `[S27]`, `[S75]`, `[S84]`, `[S103]`, `[S104]`, `[S141]`, `[S142]`, `[S145]`, `D28`.
**Status:** `resolved` — requested and answered by the developer
(2026-12-07). Specified as `[S79]` (amended) and `[S147]`.

Under `-profile slurm`, the dataset-bound Part B steps ask for a
multiple of `--dataset_size_gb` (`conf/slurm.config`), or a fixed
amount when the hint is unset:

| step(s)                                                              | with the hint      | unset          |
|----------------------------------------------------------------------|--------------------|----------------|
| `global_clustering`                                                  | 3 × hint × attempt | 64 GB × attempt |
| `find_similar_sequences`, `recluster_search`, `chimera_detection*`   | 1 × hint × attempt | 32 GB × attempt |
| `global_dereplication`, `build_occurrence_table`, `run_mumu`, `recluster_merge` | 1 × hint × attempt | 16 GB × attempt |

Two problems:

- **The hint is not defined.** The schema says "Approximate input
  dataset size in GB" without saying which input. Users are likely to
  give the size of their raw `fastq.gz` files, but the steps above
  read Part B's input: one dereplicated, primer-trimmed `.fas` per
  sample (`[S27]`), usually much smaller. Two careful users can give
  values several-fold apart for the same run.
- **The value is known to the pipeline.** Part B only reads plain
  `.fas` files (from Part A, or globbed from `--fasta_folder`), so
  their size on disk is their real size: the compression problem that
  led `D28` to count bytes in `check_reference` does not apply. Every
  step above has at least one file input, and a dynamic directive can
  read a task input (`D28`, checked on Nextflow 26.04).

The factors 3× and 1× are estimates written in the config comments,
not measurements. Unlike `D28` (2.3× and 3.3×, from GenoToul traces),
no `peak_rss` / input-size ratio has been recorded for Part B.

**Observations (2026-12-07).** The developer supplied the
`execution_trace.txt` files of 22 recent slurm runs, small to middle
size, with `--dataset_size_gb 8` (runs 1 and 22 are identical; 4, 14
and 17 look like one dataset). The traces carry `rchar` / `wchar`
but no work directory, so a step's input size is the upstream step's
`wchar` where the chain is unambiguous (`global_clustering` ←
`global_dereplication`; `find_similar_sequences` ←
`extract_otu_fasta`; `run_mumu` ← `trim_metadata_for_mumu` +
`find_similar_sequences`; `build_occurrence_table` ← its six
producers), and the task's own `rchar` corrected for its pipes
otherwise (`global_dereplication`: `cat | vsearch` reads its input
twice; the chimera steps: an upper and a lower bound). Ratios below
use inputs above ~50 MB; under that, the tools' fixed footprint
(3–20 MB) swamps the ratio, and every task stayed under ~0.7 GB.

| step                            | peak_rss / input, largest runs        | former factor  |
|---------------------------------|---------------------------------------|----------------|
| `global_dereplication`          | 1.4–1.8 regular, up to 2.3 shadow     | 1×             |
| `global_clustering`, regular    | 0.6–2.0 (2.0 at 3.7 and 11.9 GB)      | 3×             |
| `global_clustering`, shadow     | 5.8–6.7, in every large run           | 3×             |
| `chimera_detection`             | ≤ 1.7 regular, ≤ 0.2 shadow           | 1×             |
| `chimera_detection_post_cleave` | ≤ 2.2 (three-way pipe, rough)         | none, see below |
| `find_similar_sequences`        | 6.4–6.7 (vsearch k-mer index)         | 1×             |
| `run_mumu`                      | 1.6                                   | 1×             |
| `build_occurrence_table`        | ≤ 0.8 regular, 1.3–1.6 shadow         | 1×             |

Run 21's `global_dereplication` (14 GB read, 9.8 GB peak) was killed
at 8 GB and succeeded on its second attempt. No trace covers the
optional `recluster_search` / `recluster_merge` (`[S103]`, `[S104]`).

**`chimera_detection_post_cleave` is not in the chimera tier.** The
`conf/slurm.config` comment says `withName: 'chimera_detection'` also
matches it, but `withName` matches the whole process name: in all 21
runs it asked for the default 4 GB × attempt while `chimera_detection`
asked for 8 GB. It peaked at 1.3 GB, so nothing failed, but its
memory does not follow the dataset.

**Proposal:** each dataset-bound step computes its memory from the
size of what it reads, `input bytes × factor × attempt`, with a floor,
as `[S141]` does for the references.

Questions:

1. **What is measured.** Options:
   - (a) each step's own staged inputs (e.g. `global_dereplication`:
     every per-sample `.fas`; `global_clustering`: the dereplicated
     fasta; `run_mumu`: the table and the match list). Tight, no new
     process input, no change to the subworkflows.
   - (b) one study-wide number, the total size of Part B's `.fas`
     inputs, computed once in the subworkflow and passed to every
     step as a `val` input (the `[S141]` pattern). One number to
     reason about, but it over-asks for the steps that read
     dereplicated or clustered data.
   - (c) nothing measured: keep the user hint and define it (Part B's
     `.fas` total) in the schema and the README.
2. **The factors.** Options:
   - (a) keep 3× (swarm) and 1× (the others) for now, and revisit
     after a large run's `execution_trace.txt` (`[S84]`).
   - (b) measure first: block this entry until a real run gives
     `peak_rss` / input ratios per step.
3. **The floor** for tiny datasets. Options: 2 GB × attempt (as
   `[S141]`), 4 GB × attempt, or the current fixed amounts
   (16 / 32 / 64 GB) as floors.
4. **`--dataset_size_gb` and the `[S79]` warning.** Options:
   - (a) deprecated but still honoured for one release (overrides
     the computed value, one-line deprecation warning, as
     `[S142]`); the unset warning is dropped.
   - (b) removed; the unset warning is dropped.
   - (c) kept as a silent override; the unset warning is dropped.

**Resolution (2026-12-07):** the developer chose:

1. **(a)** each dataset-bound step sizes its memory from its own
   staged inputs; no new process input, no subworkflow change.
2. First **(a)**, keep 3× / 1×; then, once the traces above were
   available, the developer chose factors from them (observed
   maximum plus ~25–50 % headroom; the retries add 2× and 3×):

   | step                                         | factor |
   |----------------------------------------------|--------|
   | `global_dereplication`                       | 3×     |
   | `global_clustering`, regular path            | 3×     |
   | `global_clustering`, shadow path             | 8×     |
   | `chimera_detection`                          | 2×     |
   | `chimera_detection_post_cleave`              | 3×     |
   | `find_similar_sequences`, `recluster_search` | 8×     |
   | `run_mumu`, `recluster_merge`                | 2×     |
   | `build_occurrence_table`                     | 2×     |

   The shadow `global_clustering` gets its own selector on its full
   process name (`part_B_shadow:global_clustering`), so the regular
   path does not over-ask. `recluster_search` and `recluster_merge`
   have no data and copy the step of their tier.
3. Floor: **2 GB × attempt**, as `[S141]`.
4. **(a)** `--dataset_size_gb` is **deprecated but still honoured**
   for one release: when set, it overrides the computed value
   (`hint × former factor × attempt` GB, as before) and the run logs
   a one-line deprecation warning, as `[S142]`. The `[S79]` warning
   for an unset `--dataset_size_gb` is **dropped**. The README slurm
   example drops the flag.
5. `chimera_detection_post_cleave` becomes a dataset-bound step like
   the others (its own inputs × 3 × attempt, 2 GB floor), with a
   selector that matches it. The wrong `conf/slurm.config` comment is
   corrected; its new wording goes to the developer for approval.
