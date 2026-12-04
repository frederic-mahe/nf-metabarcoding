include { publish_dir } from '../functions.nf'


process split_occurrence_table {
    // [S15]/D05: with --split_occurrence_table, Part B publishes the
    // two-part form of its final table in place of <basename>_table.tsv
    // ([S59]): <basename>_clusters.tsv (the 13 metadata columns) and
    // <basename>_occurrences.tsv (one OTU/sample/abundance row per
    // non-zero cell). Only scheduled when the flag is set.
    publishDir path: { publish_dir('occurrence_table') }, mode: params.publish_mode

    input:
    path table
    val basename

    output:
    path "${basename}_clusters.tsv",    emit: clusters
    path "${basename}_occurrences.tsv", emit: occurrences

    script:
    """
    split_occurrence_table.py \\
        --table ${table} \\
        --clusters ${basename}_clusters.tsv \\
        --occurrences ${basename}_occurrences.tsv
    """

    stub:
    """
    touch ${basename}_clusters.tsv ${basename}_occurrences.tsv
    """
}
