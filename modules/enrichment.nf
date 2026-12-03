process ENRICHMENT {
    container 'quay.io/biocontainers/bioconductor-clusterprofiler:4.18.4--r45hdfd78af_0'

    publishDir "${params.outdir}/enrichment", mode: 'copy'

    input:
    path deseq2_results
    path genesets

    output:
    path "gsea_results.csv", emit: table
    path "gsea_dotplot.png", emit: dotplot

    script:
    """
    Rscript ${projectDir}/bin/enrichment.R ${deseq2_results} ${genesets}
    """
}
