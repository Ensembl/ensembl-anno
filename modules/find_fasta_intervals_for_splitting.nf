process FIND_FASTA_INTERVALS {
    label 'process_light'
    container 'docker://dockerhub.ebi.ac.uk/ensembl_genebuild/ensembl-genes-containers/ensembl-anno-nf:latest'
    
    publishDir "${params.outdir}/fasta_intervals",
        mode: 'copy'
    
    input:
    path(genome_fasta)
    val(slicing_params)
 
    output:
    path('*.bed'), emit:beds

    script:
    """
    python3.11 /nextflow_python_scripts/fasta_operations.py \
    --splitFasta \
    --genome_file ${genome_fasta} \
    --min_seq_length ${slicing_params.min_seq_length} \
    --slice_size ${slicing_params.slice_size}
    """

    stub:
    """
    touch chr1_1_2.bed
    """

}