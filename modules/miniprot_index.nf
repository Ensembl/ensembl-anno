process MINIPROT_INDEX {
    label 'process_medium'
    container 'docker://quay.io/biocontainers/miniprot:0.18--h577a1d6_0'

    publishDir "${params.outdir}/miniprot_index",
        mode: 'copy'

    input:
    path(masked_fasta)
 
    output:
    path("miniprot.mpi"),                              emit: index
    path("versions.yml"),                      emit: versions

    script:
    """
    miniprot \
        -t ${params.n_threads} \
        -d miniprot.mpi \
        ${masked_fasta}

    miniprot --version >> versions.yml
    """

    stub:
    """
    touch miniprot.mpi
    touch versions.yml
    """

}