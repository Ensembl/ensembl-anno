process RNAFOLD {
    label 'process_medium'
    container 'docker://quay.io/biocontainers/viennarna:2.8.0--py313pl5321hba3304e_0'

    publishDir "${params.outdir}/rnafold",
        mode: 'copy'

    input:
    tuple val(coords), path(rna_fasta)
 
    output:
    tuple val(coords), path('*rnafold_energy_scores.txt'),          emit: rnafold_energy_scores
    // skipping version file, no version info output by tool

    script:
    """
    RNAfold --infile ${rna_fasta} >> ${coords}_rnafold_energy_scores.txt
    """

    stub:
    """
    touch rnafold_energy_scores.txt
    """
}