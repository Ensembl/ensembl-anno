process TRF {
    label 'process_medium'
    container 'docker://quay.io/biocontainers/trf:4.10.0rc2--h7b50bb2_0'

    publishDir "${params.outdir}/trf",
        mode: 'copy'

    input:
    tuple val(coords), path(sliced_fasta)
    val(repeats_params)
 
    output:
    tuple val(coords), path('*.dat'),          emit: trf_repeats
    path "versions.yml",                     emit: versions

    script:
    """
    bash -c 'trf ${sliced_fasta} \
        ${repeats_params.match_score} \
        ${repeats_params.mismatch_score} \
        ${repeats_params.delta} \
        ${repeats_params.pm} \
        ${repeats_params.pi} \
        ${repeats_params.minscore} \
        ${repeats_params.maxperiod} \
        -d -h' || echo 'processed \$? TRs'

    trf -v >> versions.yml
    """

    stub:
    """
    touch coords.dat
    touch versions.yml
    """
}