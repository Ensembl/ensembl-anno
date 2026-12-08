process FILTER_CMSEARCH_GTF {
    label 'process_low'
    container 'docker://dockerhub.ebi.ac.uk/ensembl_genebuild/ensembl-genes-containers/ensembl-anno-nf:latest'

    publishDir "${params.outdir}/gtfs/rnafold_filtered_cmsearch_gtfs/",
        mode: 'copy'

    input:
    tuple val(coords), path(rnafold_results), path(input_gtf) 

    output:
    path('*.gtf'),        optional:true, emit: gtf

    script:

    """
    python3.11 /nextflow_python_scripts/filter_cmsearch_gtf.py \
    --input_gtf ${input_gtf} \
    --output_gtf ${coords}.gtf \
    --rnafold_predictions ${rnafold_results} 
    """

    stub:
    """
    touch filtered.gtf
    """

}