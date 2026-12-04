# cancer-rnaseq-nextflow

A reproducible, containerized RNA-seq pipeline that compares **colorectal tumor tissue with normal colon tissue from the same patients**, built with Nextflow and run on an HPC cluster (SLURM + Apptainer).

**In one sentence:** the pipeline starts from raw sequencing reads and ends with the genes and biological pathways that differ between tumor and normal, and the results match what is already known about colorectal cancer.

---

## The short version (for non-specialists)

- **The question:** which genes switch on or off when a normal colon cell becomes a tumor cell?
- **The data:** public RNA-seq from 6 patients, each with a normal and a tumor sample (12 samples; GEO dataset [GSE50760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50760)). RNA-seq measures how active every gene is in a tissue sample.
- **The answer:**
  - **1,224 genes** differ clearly between tumor and normal: **429 are higher in tumor** and **795 are higher in normal**.
  - Genes of **mature colon-lining cells** (BEST4, OTOP2, CA7, ANPEP) are **lower in tumors**. Tumor cells stop maturing.
  - Genes of **growth and cell division** (ASCL2, ETV4, CLDN1, MYC and E2F targets) are **higher in tumors**. Tumor cells keep dividing.
  - At the level of whole pathways, **cell division and growth** are up in tumors, and **normal colon metabolism** (fat and bile-acid handling, oxidative energy production) is down.
- **Why this is reassuring:** none of this was told to the pipeline. It recovers known colorectal cancer biology on its own, which is a good sign that the pipeline works.

---

## Some biology, in plain language

The lining of the colon is renewed every few days. It is built from small pits called **crypts**:
stem cells at the bottom divide, their daughters move up and **mature** into specialized cells that absorb water and make mucus, and the oldest cells are shed at the top.

The "divide" signal at the bottom is the **Wnt pathway**. Its messenger is a protein called **β-catenin**. A protein called **APC** normally destroys β-catenin, so Wnt is only active when needed. **In about 80% of colorectal cancers, APC is mutated**, so the brake is gone and β-catenin keeps switching on growth genes such as **MYC** and **ASCL2**. Cells keep dividing and stop maturing, and over time further mutations (for example in KRAS and TP53) turn a small polyp into a cancer.

This is the pattern you see in the results below: **mature-cell genes down, growth genes up.**

---

## Results

All figures below come from this pipeline run on the colorectal data. Thresholds: adjusted p < 0.05 and at least a 2-fold change (|log2FC| > 1) unless stated.

### 1. Which genes differ? (volcano plot)

![Volcano plot](docs/figures/volcano.png)

*How to read it:* each dot is a gene. Left to right shows how much higher it is in normal (left) or tumor (right). Bottom to top shows how statistically reliable the difference is. Blue dots are higher in normal, red dots are higher in tumor.

*What it shows:* **429 genes higher in tumor, 795 higher in normal.** The strongest genes on the normal side are BEST4, OTOP2 and CA7 (mature colon-lining markers). On the tumor side they are ETV4, ASCL2, CLDN1, CST1 and KRT80 (growth- and Wnt-related genes).

### 2. Do the samples separate overall? (PCA)

![PCA plot](docs/figures/pca.png)

*How to read it:* each dot is one sample, and samples that are closer together have more similar gene activity overall.

*What it shows:* **normal samples cluster together, while tumors are spread out and separate only partly.** Two tumors sit among the normals. Tumors differ from each other, and each sample contains a different share of cancer cells, so this is expected. Separation is clear but not perfect.

### 3. The top genes, sample by sample (heatmap)

![Heatmap](docs/figures/heatmap.png)

*How to read it:* each row is a gene, each column a sample, with normal on the left and tumor on the right and the same patients in the same order. Red means a gene is higher in that sample than that gene's average, blue means lower. The upper half shows the top genes that are higher in tumor, the lower half the top genes higher in normal.

*What it shows:* the expected mirror pattern. The upper block is blue in normals and red in tumors, and the lower block is the reverse. Two tumors (AMC17 and AMC8) show a weaker signal, matching the PCA.

*Caution:* these genes were selected because they are the most significant, so this plot looks tidier than the data overall. The PCA, which uses all genes, is the more honest view of how well the groups separate.

### 4. Which pathways change? (gene-set enrichment)

Pathway analysis (GSEA with the MSigDB Hallmark collection) asks whether whole groups of related genes move together. **29 of the 50 Hallmark pathways** are significant (adjusted p < 0.05). The full table is in [`docs/gsea_results.csv`](docs/gsea_results.csv).

![GSEA dot plot](docs/figures/gsea_dotplot.png)

*How to read it:* each row is a pathway. The left panel ("activated") lists pathways higher in tumor, and the right panel ("suppressed") lists pathways higher in normal. Dot size is the number of genes driving the result, and color shows significance (red = most significant). The horizontal position is the fraction of the pathway's genes that drive the result, so it does not rank pathways by significance. The table below does.

| Direction in tumor | Pathways (strongest first) | What it means |
|---|---|---|
| **Up** | E2F targets, MYC targets (V1, V2), G2M checkpoint | Cells are dividing faster. MYC is a major Wnt target |
| **Up** | mTORC1 signaling, unfolded protein response, DNA repair | High demand for growth, protein production, and repair of replication damage |
| **Up** | Glycolysis | Tumors favor sugar fermentation (the "Warburg effect") |
| **Up** (weaker) | Epithelial-mesenchymal transition, angiogenesis | Likely partly reflects connective tissue and blood vessels inside tumors |
| **Down** | Fatty-acid metabolism, bile-acid metabolism, oxidative phosphorylation | Normal colon cells burn fuel through these routes, and tumor cells lose this |
| **Down** | Interferon gamma response, allograft rejection, complement, TNFα/NF-κB, IL2-STAT5 | A consistent "immune and inflammation" theme that is lower in tumors. Normal colon lining holds many immune cells, so this may reflect tissue composition. Interpret with care |
| **Down** (weak) | Apoptosis, p53 pathway | Fits tumors escaping cell-death controls (p53 is lost in many colorectal cancers), but these are among the weakest hits (p53 pathway adjusted p = 0.04) |

Muscle- and fat-related sets (myogenesis, adipogenesis) are also lower in tumors. This most likely reflects the colon wall tissue that is present in normal samples but not in tumors, which is a tissue-composition effect, not cancer biology. One unexpected result is that "KRAS signaling up" is *lower* in tumors. This reflects which genes that set contains, and says nothing about whether these tumors carry KRAS mutations, which RNA-seq cannot show.

The Hallmark **Wnt/β-catenin** gene set was **not** significant here. Wnt acts mostly through downstream targets such as MYC, which *are* strongly up, and that gene set is small, so with 6 patient pairs it may simply be underpowered.

---

## Conclusions

1. **The pipeline works.** It recovers well-known colorectal cancer biology without being told what to look for.
2. **Tumors lose normal colon identity.** Genes of mature colon-lining cells are lower in tumors.
3. **Tumors switch on growth.** Cell-division, MYC and mTORC1 programs are higher, consistent with the Wnt/APC-driven growth that underlies most colorectal cancers.
4. **Tumors change how they get energy**, with more glycolysis and less oxidative metabolism.
5. **Tumors vary.** Some tumor samples look much more cancer-like than others.

## Limitations (please read)

- **Subsampled data.** To keep the project small, only the first 20 million read pairs of each sample were used. These are the first reads in each file, not a random sample.
- **Small study.** 6 patients (12 samples), so statistical power is limited. Results here are exploratory.
- **Bulk tissue.** Each sample is a mixture of cell types (cancer cells, connective tissue, muscle, immune cells). Some signals may reflect which cells are present, not what cancer cells do. For example, muscle genes in a normal sample probably reflect colon wall tissue, and the "EMT" signal can come from connective-tissue cells.
- **No mutation information.** RNA-seq cannot show whether a tumor carries APC, KRAS or other mutations. The Wnt interpretation is based on known biology, not measured here.
- **Transcript-only reference.** Salmon was run against the GENCODE v50 transcript set without a decoy genome, and the gene annotation used for gene-level summaries includes haplotype and patch scaffolds.
- **Unnamed gene.** One highlighted gene, ENSG00000204876, is an lncRNA on chromosome 7 with no official name, and its function is unknown.
- This is a learning and portfolio project, not a clinical analysis.

---

## How the pipeline works

```
FASTQ reads
   ├─ FastQC            quality check of raw reads
   ├─ fastp             trim low-quality bases and adapters
   ├─ Salmon            estimate transcript abundance (GENCODE v50)
   ├─ MultiQC           combine all quality reports into one page
   ├─ tximport          transcripts -> gene-level counts
   ├─ DESeq2            tumor vs normal, paired by patient (~ patient + condition)
   │                    -> results table, PCA, volcano plot, heatmap
   └─ clusterProfiler   gene-set enrichment (GSEA) on the MSigDB Hallmark gene sets
```

**Design choices**

- **Nextflow (DSL2)** runs each step as a module and resumes cleanly with `-resume`.
- **Every step runs in a pinned BioContainers image**, so results are reproducible. Images are pulled by Apptainer on the HPC and work with Docker elsewhere.
- **Paired design.** Each patient provides both a tumor and a normal sample, so DESeq2 compares within patients (`~ patient + condition`), which removes patient-to-patient differences.
- **Gene filter.** Genes need at least 10 reads in at least 3 samples to be tested.

## Repository layout

```
main.nf                 workflow
nextflow.config         parameters, resources, profiles (docker, apptainer, slurm)
modules/                one file per step (fastqc, fastp, salmon_index, salmon_quant,
                        multiqc, tximport, deseq2, enrichment)
bin/                    R scripts (tximport.R, deseq2.R, enrichment.R), download and
                        SLURM helper scripts
data/                   run accessions for the dataset, MSigDB Hallmark gene sets
colorectal.csv          sample sheet (sample, patient, condition, fastq_1, fastq_2)
multiQC/                MultiQC report from the colorectal run
docs/                   figures and the pathway table shown above
```

## Running it

**Requirements:** Java 17-24, Nextflow >= 23.10, and Docker **or** Apptainer.

**1. Download the data** (subsampled reads from ENA):

```bash
bash bin/download_subsample.sh data/colorectal_runs.tsv 20000000 /path/to/raw
```

(Arguments: the run list, the number of read pairs to keep per sample, and the output folder. `bin/download_colorectal.sbatch` is the SLURM version.)

**2. Get reference files**: the GENCODE v50 transcript FASTA (`gencode.v50.transcripts.fa.gz`) and a transcript-to-gene table with columns *transcript ID, gene ID, gene symbol* (`tx2gene_full.tsv`) built from the matching GENCODE GTF.

**3. Run the pipeline** (this is what `bin/run_pipeline.sbatch` does on the cluster):

```bash
nextflow run main.nf \
    -profile apptainer,slurm \
    --samplesheet colorectal.csv \
    --transcripts /path/to/gencode.v50.transcripts.fa.gz \
    --tx2gene /path/to/tx2gene_full.tsv \
    --outdir results \
    -resume
```

Use `-profile docker` instead of `apptainer,slurm` on a machine with Docker.

> **Planned:** a one-command `-profile test` with a tiny dataset, and the same pipeline on lung adenocarcinoma to compare shared and cancer-specific pathways.

## Outputs

| Folder | Contents |
|---|---|
| `results/deseq2/` | `deseq2_results.csv` (all genes), `normalized_counts.csv`, `pca.png`, `volcano.png`, `heatmap.png` |
| `results/enrichment/` | `gsea_results.csv`, `gsea_dotplot.png` |
| `results/multiqc/` | combined quality report |

## Data and credits

- Expression data: GEO [GSE50760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50760), downloaded from the European Nucleotide Archive.
- Reference: [GENCODE](https://www.gencodegenes.org/) release 50 (human).
- Gene sets: MSigDB Hallmark collection (v2024.1.Hs), licensed CC BY 4.0. See [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb).
- Tools: Nextflow, FastQC, fastp, Salmon, MultiQC, tximport, DESeq2, clusterProfiler, run through BioContainers images.
