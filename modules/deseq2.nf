process DESEQ2 {
    container 'quay.io/biocontainers/bioconductor-deseq2:1.50.2--r45ha27e39d_0'

    publishDir "${params.outdir}/deseq2", mode: 'copy'

    input:
    path txi
    path coldata
    path gene_names

    output:
    path "deseq2_results.csv",   emit: results
    path "normalized_counts.csv", emit: normalized
    path "pca.png",               emit: pca
    path "volcano.png",           emit: volcano
    path "heatmap.png",           emit: heatmap

    script:
    """
    Rscript ${projectDir}/bin/deseq2.R ${txi} ${coldata} ${gene_names}
    """
}
