process UPDATE_REGISTRY{

    label 'process_light'
    // TODO containerise

    publishDir "${params.outdir}/update_registry",
    mode: 'copy'

    secret 'DB_HOST'
    secret 'DB_USER_W'
    secret 'DB_PORT'
    secret 'DB_NAME'
    secret 'DB_PASSWORD'
    secret 'GENEBUILDER'

    input:
    val(gca)

    output:
    path('registry_update_script_run.txt')

    script:
    """
    python /hps/software/users/ensembl/genebuild/westoby/modenv/reduced_deps/ensembl-genes/src/python/ensembl/genes/info_from_registry/update_assembly_registry.py \
        --host \$DB_HOST \
        --port \$DB_PORT \
        --user \$DB_USER_W \
        --genebuilder \$GENEBUILDER \
        --password \$DB_PASSWORD \
        --database \$DB_NAME \
        --assembly ${gca.gca} \
        --status in_progress \
        --annotation_source ensembl \
        --annotation_method pending 
    
    touch 'registry_update_script_run.txt'
    """

}