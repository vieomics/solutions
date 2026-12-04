nextflow.enable.dsl = 2

process COUNT_READS {
    input:
    path reads

    output:
    path "count.txt"

    script:
    """
    printf "reads\\t%s\\n" "\$(grep -c '^@' ${reads})" > count.txt
    """
}

process SUMMARY {
    input:
    path counts

    output:
    path "summary.txt"

    script:
    """
    cat ${counts} > summary.txt
    """
}

workflow {
    reads = file(params.reads)
    COUNT_READS(reads) | SUMMARY | view { it.text }
}
