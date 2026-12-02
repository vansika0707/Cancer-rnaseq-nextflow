process TXIMPORT {
    container 'quay.io/biocontainers/bioconductor-tximport:1.38.2--r45hdfd78af_0'

    publishDir "${params.outdir}/tximport", mode: 'copy'

    input:
    path salmon_dirs
    path samplesheet
    path tx2gene

    output:
    path "txi.rds",         emit: txi
    path "gene_counts.csv", emit: counts
    path "coldata.csv",     emit: coldata
    path "gene_names.csv",  emit: gene_names

    script:
    """
    Rscript ${projectDir}/bin/tximport.R ${samplesheet} ${tx2gene}
    """
}
