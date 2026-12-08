process CMSEARCH {
    label 'process_high'
    container 'docker://dockerhub.ebi.ac.uk/ensembl_genebuild/ensembl-genes-containers/infernal:latest'

    publishDir "${params.outdir}/cmsearch",
        mode: 'copy'

    input:
    tuple val(coords), path(sliced_fastas)
    path(rfam_models)
 
    output:
    tuple val(coords), path('*.tblout'),          emit: tblout
    //skip versions file as no version info provided by cmsearch

    script:
    """
    /infernal-1.1.5/src/cmsearch --rfam \
        --cpu ${params.n_threads} \
        --nohmmonly \
        --cut_ga \
        --tblout ${coords}.tblout \
        ${rfam_models} ${sliced_fastas}
    """

    stub:
    """
    touch coords.tblout
    """
}