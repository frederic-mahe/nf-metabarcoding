include { log_dir } from '../functions.nf'


process skip_mumu_log {
    // [S137] (D26): with --skip_mumu, run_mumu does not run. This process
    // writes the post-clustering curation log in its place, holding a
    // one-line notice, so the results record that mumu was skipped and
    // [S45] still lists six non-empty step logs. [D16]: logs go to
    // logs/part_b/.
    publishDir path: { log_dir('part_b') }, mode: params.publish_mode

    input:
    val basename

    output:
    path "${basename}_post_clustering_curation.log", emit: log

    script:
    """
    echo "mumu skipped (--skip_mumu)" > ${basename}_post_clustering_curation.log
    """

    stub:
    """
    touch ${basename}_post_clustering_curation.log
    """
}
