process check_clusters_table {
    // [S146] (D05): in split mode Part C reads a <basename>_clusters.tsv.
    // Before any extraction or assignment, check that its header is the
    // 13 metadata columns of [S15] (names and order) and that every row
    // has 13 fields; stop the run otherwise, naming the file. Emits the
    // table unchanged, so the extraction waits for the check.

    input:
    path clusters_table

    output:
    path clusters_table, emit: table, includeInputs: true

    shell:
    '''
    awk -F '\\t' \
        -v expected="OTU total cloud amplicon length abundance chimera spread quality sequence identity taxonomy references" \
        'NR == 1 {
             header = $1
             for (i = 2; i <= NF; i++) {
                 header = header " " $i
             }
             if (header != expected) {
                 printf "%s: the header is not the 13 metadata columns (%s)\\n", FILENAME, expected > "/dev/stderr"
                 bad = 1
                 exit 1
             }
             next
         }
         NF != 13 {
             printf "%s: line %d has %d fields, expected the 13 metadata columns\\n", FILENAME, NR, NF > "/dev/stderr"
             bad = 1
             exit 1
         }
         END {
             if (bad) {
                 exit 1
             }
             if (NR == 0) {
                 printf "%s: empty file, expected a header with the 13 metadata columns\\n", FILENAME > "/dev/stderr"
                 exit 1
             }
         }' !{clusters_table}
    '''

    stub:
    """
    true
    """
}
