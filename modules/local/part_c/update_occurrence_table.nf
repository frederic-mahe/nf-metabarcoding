include { publish_dir } from '../functions.nf'


process update_occurrence_table {
    // [S51]: splice the taxonomy assignments back onto Part B's
    // <basename>_table.tsv. The output is published as a sibling
    // file `<basename>_table_assigned.tsv` so Part B's unannotated
    // table is preserved alongside the annotated one (D04 sub-q2).
    //
    // [S146] (D05): in split mode the input is a <basename>_clusters.tsv
    // (the 13 metadata columns) and the output is named
    // <basename>_clusters_assigned.tsv instead.
    publishDir path: { publish_dir('occurrence_table') }, mode: params.publish_mode

    input:
    path occurrence_table
    path assignments
    val basename

    output:
    path "${basename}_${occurrence_table.name.endsWith('_clusters.tsv') ? 'clusters' : 'table'}_assigned.tsv", emit: table

    shell:
    kind = occurrence_table.name.endsWith('_clusters.tsv') ? 'clusters' : 'table'
    '''
    update_occurrence_table.py \
        --occurrence_table !{occurrence_table} \
        --assignments !{assignments} \
        > !{basename}_!{kind}_assigned.tsv
    '''

    stub:
    kind = occurrence_table.name.endsWith('_clusters.tsv') ? 'clusters' : 'table'
    """
    touch ${basename}_${kind}_assigned.tsv
    """
}
