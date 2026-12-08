process SELECT_RFAM_MODELS {
    label 'process_low'
    container 'docker://dockerhub.ebi.ac.uk/ensembl_genebuild/ensembl-genes-containers/ensembl-anno-nf:latest'

    publishDir "${params.outdir}/rfam_models",
        mode: 'copy'

    input:
    path(rfam_accession_file)
    path(rfam_cm_db)
 
    output:
    path('rfam_models'),       emit: rfam_models

    script:
    """
    python3.11 /nextflow_python_scripts/select_rfam_models.py \
    --rfam_accession_file ${rfam_accession_file} \
    --rfam_cm_db ${rfam_cm_db} \
    --rfam_selected_models_file rfam_models

    """

    stub:
    """
    touch rfam_models
    """

}