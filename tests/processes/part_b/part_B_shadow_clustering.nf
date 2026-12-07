// [S79] (D32): test-only wrapper. The shadow path's global_clustering
// gets its own memory factor through a selector on its fully qualified
// name (`.*part_B_shadow:global_clustering`), which a process-level
// test cannot reach: there the task is named `global_clustering`. This
// workflow carries the real sub-workflow's name, so the task is named
// `part_B_shadow:global_clustering`, as in a pipeline run.
include { global_clustering } from '../../../modules/local/part_b/global_clustering.nf'

workflow part_B_shadow {
    take:
    global_fasta
    basename

    main:
    global_clustering(global_fasta, basename)
}
