process EXTRACT_NF_PARAMS_FROM_REGISTRY {

    label 'process_light'
    // TODO containerise

    publishDir "${params.outdir}/registry_nf_params",
    mode: 'copy'

    secret 'DB_HOST'
    secret 'DB_USER'
    secret 'DB_PORT'
    secret 'DB_NAME'
    
    input:
    val(gca)

    output:
    path('registry_nf_params.json'),    emit:json

    script:
    """
    python /hps/software/users/ensembl/genebuild/westoby/repos_under_active_dev/ensembl-genes/src/python/ensembl/genes/nextflowified_anno/nf_params_from_registry.py \
        --db_host \$DB_HOST \
        --db_user \$DB_USER \
        --db_port \$DB_PORT \
        --db_name \$DB_NAME \
        --gca ${gca.gca} \
        --output_json registry_nf_params.json
    """

    stub:
    """
    touch registry_nf_params.json
    """
}