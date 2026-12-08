process LONG_READ_BEDS_TO_GTF {
    label 'process_medium'
    container 'docker://dockerhub.ebi.ac.uk/ensembl_genebuild/ensembl-genes-containers/ensembl-anno-nf:latest'

    publishDir "${params.outdir}/long_reads_gtf",
        mode: 'copy'

    input:
    path(bed)
 
    output:
    path('long_read_transcripts.gtf'), emit: gtf

    script:
    """
    python3.11 /nextflow_python_scripts/beds_to_gtf.py \
    --bedfile_list ${bed} \
    --gtf_path long_read_transcripts.gtf
    """

    stub:
    """
    touch long_read_transcripts.gtf
    """

}