# Running on an HPC cluster (slurm)

Back to the [README](../README.md).

`[S07]`/`[S08]`. Combine the `slurm` executor profile with **one**
dependency profile (`conda`, `modules`, or a container engine —
`singularity` / `apptainer` are the usual HPC choices, see [Running
with containers](../README.md#running-with-containers) in the README):

```bash
# tools in a container, built on the fly from environment.yml via Wave
nextflow run main.nf -profile slurm,singularity \
    --fastq_folder /scratch/me/run17 \
    --slurm_queue  normal \
    --threads      8

# tools from bioconda (Nextflow builds the env once and caches it)
nextflow run main.nf -profile slurm,conda \
    --fastq_folder /scratch/me/run17 \
    --slurm_queue  normal \
    --threads      8

# tools from the cluster's module system (set the module names/versions)
nextflow run main.nf -profile slurm,modules \
    --fastq_folder    /scratch/me/run17 \
    --slurm_queue     normal \
    --module_vsearch  vsearch/2.32.0 \
    --module_swarm    swarm/3.2.0 \
    --module_cutadapt cutadapt/5.2 \
    --module_mumu     mumu/1.2.0 \
    --threads         8
```

What the `slurm` profile does:

- submits every process as an sbatch job (`process.executor =
  'slurm'`); tune the queue/account/concurrency with `--slurm_queue`,
  `--slurm_account`, `--slurm_queue_size`. For the per-sample fan-out at
  scale, `--slurm_array_size N` submits tasks as slurm **job arrays**
  (`sbatch --array`, up to `N` tasks per submission) instead of one job
  each — much gentler on the scheduler, and the pattern HPC admins ask
  for. Off by default; some cluster profiles set it (e.g. `genotoul`=50).
  The driver also ramps submissions at `submitRateLimit` (50/min).
- sets per-process resources by tier. `--threads` is the single knob
  for cores: it feeds `task.cpus`, which is what the tools actually
  request (`vsearch/swarm/cutadapt --threads`/`--cores`). The
  single-threaded `mumu` and the bash/awk/python glue stay at one
  core; the two chimera steps reserve two (each ends in a
  `uchime_denovo` pipe).
- sizes the memory of the whole-dataset Part B steps from the files
  each one receives: a multiple of their total size, at least 2 GB,
  times the attempt number on retries (`[S79]`). The multiples come
  from the traces of 22 runs (`D32` in
  [`DECISIONS.md`](../DECISIONS.md)): 3× for `vsearch` global
  dereplication and swarm global clustering (8× on the shadow path,
  `--recover_unmerged`), 2× for chimera detection, 3× after
  cleaving, 8× for the all-vs-all self-search (and the optional
  reclustering search), 2× for `mumu` (and the optional reclustering
  merge) and for occurrence-table assembly. Nothing to set by hand;
  to override one step, set its `memory` in a `-c site.config` (see
  "Tuning for your cluster" and `conf/site.config.example`). The
  former `--dataset_size_gb` hint is deprecated: it still overrides
  this rule (the hint for every step, 3× the hint for swarm), with a
  startup warning (`[S147]`).
- sizes the taxonomic-assignment steps (`vsearch
  --usearch_global`/`--sintax`) from their own reference file: they
  load the reference and a k-mer index, so each asks for 4× the
  reference's uncompressed size (at least 2 GB), measured when the
  reference is checked (`[S141]`). stampa follows
  `--reference_dataset`, sintax `--reference_dataset_sintax`. The
  former `--reference_size_gb` hint is deprecated: it still overrides
  this rule for both steps, with a startup warning (`[S142]`). On an OOM or
  timeout kill, a process retries up to twice with proportionally
  more memory and wall-time.
- keeps the `[S49]` stampa scatter at its slurm default
  (`stampa_chunk_size = 1000`); the `local` profile sets `0` to feed
  the whole fasta to a single `vsearch` instead.

## Pre-configured clusters (`-profile <name>`)

`[S87]`. If you run on a cluster the pipeline already knows about, use
its profile instead of hand-writing slurm settings. A cluster profile
**implies** `slurm` (you do not list `slurm` yourself) and sets that
site's partitions, account routing, resource ceiling, and container
bind mounts — so you just add a dependency engine:

```bash
nextflow run main.nf -profile meso,singularity \
    --fastq_folder /scratch/me/run17 \
    --forward_primer ... --reverse_primer ...
```

| Profile     | Site                                  | Engine to pair        |
|-------------|---------------------------------------|-----------------------|
| `bigouest`  | bigouest (formerly ABiMS, Roscoff)    | `singularity`³        |
| `genotoul`  | Genotoul, INRAE Toulouse              | `apptainer`²          |
| `ifb_core`  | IFB Core cluster                      | `singularity`         |
| `meso`      | meso, CIRAD                           | `singularity`         |
| `saga`      | Saga, Sigma2 / NRIS (Norway)          | `singularity`¹        |

¹ The `saga` profile's hardware/partition/scratch values come from the
[Sigma2 docs](https://documentation.sigma2.no/hpc_machines/saga.html);
confirm with a smoke run before a large production job. Saga also
requires a project account: add `--slurm_account nnXXXXk`.

² Genotoul exposes apptainer/singularity as **modules**, which the
`genotoul` profile auto-loads (via `beforeScript`) so
`-profile genotoul,apptainer` (or `,singularity`) works directly — the
Wave-built image also covers `mumu`. `-profile genotoul,conda` is an
alternative; `-profile genotoul,modules` works for `VSEARCH`/`swarm`/
`Cutadapt` but Genotoul has no `mumu` module.

³ The ABiMS cluster (Station Biologique de Roscoff) is now part of
bigouest; the former `abims` profile is replaced by `bigouest`. bigouest
charges every job to a project, so the profile requires
`--slurm_account <project>`. `-profile bigouest,modules` works for
`VSEARCH`/`swarm`/`Cutadapt`, but the only `mumu` module (1.0.2) is
older than the required 1.2.0: use `singularity` or `apptainer`.

These configs are **vendored** in [`conf/clusters/`](../conf/clusters) —
copied into the repo and pinned, not fetched from nf-core/configs at
runtime — so they work on air-gapped compute nodes (`[S83]`) and stay
auditable. To add your own site, copy
[`conf/clusters/_template.config`](../conf/clusters/_template.config),
fill in the values, and register it as a profile in `nextflow.config`
(the template documents both steps);
[`docs/clusters/discovering-cluster-values.md`](clusters/discovering-cluster-values.md)
is the command-by-command recipe for reading those values off a live
cluster (and for checking the shipped ones — every nf-core-derived value
here was stale until verified on the hardware). A cluster profile still
composes with `-c site.config` below for anything site-local you want to
layer on top (e.g. a shared image cache).

## Tuning for your cluster (`-c site.config`)

`[S75]`. You should **not** edit `nextflow.config` to adapt the
pipeline to your site. Instead copy the template
[`conf/site.config.example`](../conf/site.config.example), edit the
values for your cluster, and pass it with `-c` (native Nextflow merges
it over the defaults and the active profiles):

```bash
nextflow run main.nf -profile slurm,singularity \
    -c /path/to/my-site.config \
    --fastq_folder /scratch/me/run17 \
    --forward_primer ... --reverse_primer ...
```

The template covers the knobs a site typically overrides: the slurm
queue/account/concurrency, the resource ceiling
(`max_cpus`/`max_memory`/`max_time`) and the dataset size, the
container/conda cache directories (so the image or env is built once on
shared scratch and reused by every node), and the environment-module
names. One knob is new and has no CLI equivalent:

- `--slurm_clusterOptions` — free-form sbatch options appended verbatim
  to every job's submit line (e.g. `'--qos=long --constraint=haswell'`,
  a reservation, …). Combined automatically with `--slurm_account`. Use
  it for cluster-specific submission flags that `--slurm_queue` /
  `--slurm_account` can't express.

Launching the run:

- The `nextflow` driver process is long-lived (it stays up submitting
  and reaping sbatch jobs for the whole run), so start it from a login
  node inside `tmux` or `screen` — not as an sbatch job itself, and
  not on a session that will disconnect:

  ```bash
  tmux new -s metabarcoding
  export NXF_OPTS='-Xms512m -Xmx4g'   # cap the driver JVM heap
  nextflow run main.nf -profile slurm,conda \
      --fastq_folder /scratch/me/run17 \
      --slurm_queue  normal \
      --threads      8 \
      -resume                          # reuse cached tasks after a stop
  ```

- `-resume` lets an interrupted run pick up where it left off, but it
  needs the per-task `work/` directories to still exist. `cleanup`
  defaults to `false` (`[S82]`) precisely so `work/` survives a
  successful run and `-resume` works across separate invocations — clean
  `work/` by hand when you are done (see [Cleaning up after a run](../README.md#cleaning-up-after-a-run)). For
  throwaway runs that should auto-reclaim `work/` on success, set
  `cleanup = true` in a `-c` override.

Notes:

- Run `work/` on shared scratch visible to every compute node, and
  point `NXF_CONDA_CACHEDIR` at shared storage so the conda env is
  built once and reused.
- `publishDir` defaults to hard links (`--publish_mode link`). Switch
  to `--publish_mode copy` when `--results_folder`/`--fastq_folder`
  live on a different filesystem than `work/`.
- This path is not part of automated CI; it is exercised by a manual
  smoke test on the cluster (`[S07]`/`[S08]` in
  [`tests/COVERAGE.md`](../tests/COVERAGE.md)).

## Air-gapped clusters (no outbound network on compute nodes)

`[S83]`. Wave builds the image at task start, so it needs outbound
network from wherever tasks run. If your compute nodes are air-gapped,
use a pre-built image instead — two options, neither needing network
from the compute nodes:

1. **Build once, run offline.** On a connected node (or the login node,
   if it has network), run the pipeline once under an engine profile so
   Wave builds the image and caches it on shared scratch:

   ```bash
   # point the cache at shared scratch (see conf/site.config.example)
   nextflow run main.nf -profile slurm,singularity -c my-site.config -profile demo
   ```

   Subsequent runs reuse the cached `.sif` from `singularity.cacheDir`
   with no further network.

2. **Bring your own image.** Pre-pull/transfer an image, then enable the
   engine and set `process.container` in your `-c site.config`, and run
   with `-profile slurm` (**not** `-profile singularity`, which turns
   Wave on):

   ```groovy
   // my-site.config
   singularity.enabled    = true
   singularity.autoMounts = true
   process.container      = '/scratch/shared/nf-metabarcoding/nf-metabarcoding.sif'
   ```

   ```bash
   nextflow run main.nf -profile slurm -c my-site.config \
       --fastq_folder /scratch/me/run17 --forward_primer ... --reverse_primer ...
   ```

   `conf/site.config.example` carries a commented block for this. A plain
   `-profile slurm` with no such `-c` sets no container, so nothing
   changes for everyone else.
