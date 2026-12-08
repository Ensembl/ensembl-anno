process CALCULATE_GENOMESAINDEXNBASES {
    label 'process_light'
    container 'docker://dockerhub.ebi.ac.uk/ensembl_genebuild/ensembl-genes-containers/ensembl-anno-nf:latest'

    publishDir "${params.outdir}/star_index",
        mode: 'copy'
    
    input:
    path(genome_fasta)
 
    output:
    stdout emit: genomeSAindexNbases

    script:
    """
    python3.11 /nextflow_python_scripts/fasta_operations.py \
    --calculate_genomeSAindexNbases --genome_file ${genome_fasta} --min_seq_length 0 --maximum_index_bases 14
    """

    stub:
    """
    echo 14
    """

}