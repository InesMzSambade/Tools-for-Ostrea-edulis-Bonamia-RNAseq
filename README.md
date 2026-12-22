# Tools-for-Ostrea-edulis-Bonamia-RNAseq
Scripts and data for chromosome 8 inversion analysis and parasite transcript rarefaction in naturally infected European flat oysters (Ostrea edulis).

A collection of scripts and associated data for chromosome 8 inversion analysis and parasite transcript rarefaction in naturally infected European flat oysters (Ostrea edulis).

All scripts are annotated with details on input files, analytical procedures and output parameters.

**C8_barplot.R**

Comparison of DEG proportions within and outside the chromosome 8 inversion, including Fisher's exact tests, multiple-testing correction and data visualisation.

**C8_counts.tsv**

Input data containing DEG counts and the number of heart-expressed genes within each genomic region.

**Rarefaction_Bonamia.sh**

Paired-end RNA-seq subsampling using seqtk, followed by STAR alignment, RSEM quantification and parasite gene detection (TPM ≥ 5).

**rarefaction_plot.R**

Visualisation of parasite gene recovery as a function of sequencing depth, including summary statistics across subsampling replicates.

**rarefaction_all.tsv**

Results of the 150 rarefaction subsamples used to generate the rarefaction curves.

**Related scripts**

Scripts for differential expression analysis, Gene Ontology enrichment, PCA and associated visualisations are available at:

https://github.com/OscarAramburu/Tools-for-quick-DE-and-GO-enrichment
