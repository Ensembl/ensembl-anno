process STRINGTIE {
    label 'process_medium'
    container 'docker://quay.io/biocontainers/stringtie:2.2.3--h29c0135_1'

    publishDir "${params.outdir}/stringtie",
        mode: 'copy'

    input:
    tuple val(meta), path(bam)
 
    output:
    tuple val(meta), path("${meta.id}.stringtie.gtf"),               emit: stringtie_gtf
    path "versions.yml",                                        emit: versions

    script:
    """
    stringtie ${bam} \
    -o ${meta.id}.stringtie.gtf \
    -p ${params.n_threads} \
    -t -a 15   # disable trimming of predicted transcripts based on coverage + minimum anchor length for junctions
 

    echo 'stringtie' > versions.yml
    stringtie --version >> versions.yml
    """

    stub:
    """
    touch ${meta.id}.stringtie.gtf

    touch versions.yml
    """
}