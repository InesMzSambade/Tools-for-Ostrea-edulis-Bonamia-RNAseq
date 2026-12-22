library(ggplot2)
library(dplyr)
library(scales)


##################################################################
# Input and output parameters
##################################################################

input_file <- "rarefaction_all.tsv"

# The input file contains the results of the rarefaction analysis.
# Each row corresponds to an independent subsampling replicate.
#
# The expected columns are:
#
# sample: Unique sample identifier
# seed: Random seed used for subsampling
# fraction: Fraction of the original library subsampled
# input_reads: Number of input read pairs
# uniquely_mapped: Number of uniquely mapped read pairs
# unique_mapping_pct: Percentage of uniquely mapped reads
# genes_TPM5: Number of genes with TPM >= 5
#
# Three individuals were analysed using ten subsampling
# fractions and five independent replicates per fraction.

output_dir <- "output/"
output_name <- "Rarefaction"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


##################################################################
# Load rarefaction results
##################################################################

rare <- read.delim(input_file, header = TRUE)


##################################################################
# Summarise rarefaction results
##################################################################

# Calculate the mean and standard deviation of uniquely
# mapped read pairs and detected genes across the five
# independent replicates for each sample and fraction.

rare_summary <- rare %>%
  group_by(sample, fraction) %>%
  summarise(
    mean_reads = mean(uniquely_mapped),
    sd_reads = sd(uniquely_mapped),
    mean_genes = mean(genes_TPM5),
    sd_genes = sd(genes_TPM5),
    .groups = "drop"
  )


##################################################################
# Observed values for infection level 1 individuals
##################################################################

# Observed numbers of uniquely mapped read pairs and
# detected genes (TPM >= 5) in the two L1 libraries
# selected for parasite transcriptomic characterisation.
#
# These values were obtained from the original libraries
# without subsampling and are included for comparison
# with the rarefaction curves.

L1_observed <- data.frame(
  sample = c("L04_4", "L05_1"),
  reads = c(13143, 12306),
  genes = c(501, 360)
)


##################################################################
# Rarefaction plot
##################################################################

# Each curve represents an individual.
#
# Points represent the mean number of detected genes
# and uniquely mapped read pairs across replicates.
#
# Vertical error bars represent one standard deviation
# in the number of detected genes.
#
# Black triangles represent the observed values
# for the two L1 individuals.
#
# The x-axis is displayed on a log10 scale.

p <- ggplot(
  rare_summary,
  aes(x = mean_reads, y = mean_genes, colour = sample)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  geom_errorbar(
    aes(
      ymin = mean_genes - sd_genes,
      ymax = mean_genes + sd_genes
    ),
    width = 0.03
  ) +
  geom_point(
    data = L1_observed,
    aes(x = reads, y = genes),
    inherit.aes = FALSE,
    colour = "black",
    shape = 17,
    size = 3
  ) +
  geom_text(
    data = L1_observed,
    aes(x = reads, y = genes, label = sample),
    inherit.aes = FALSE,
    hjust = -0.2,
    size = 3.5
  ) +
  scale_x_log10(
    breaks = c(1e3, 1e4, 1e5, 1e6),
    labels = scales::label_number()
  ) +
  labs(
    x = "Uniquely mapped reads",
    y = "Number of detected genes (TPM \u2265 5)",
    colour = "Individual"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 12),
    legend.text = element_text(size = 12)
  )

print(p)


##################################################################
# Export rarefaction plot and summary statistics
##################################################################

# Export high-resolution TIFF

ggsave(
  file.path(output_dir, paste0(output_name, ".tiff")),
  plot = p,
  width = 18,
  height = 10,
  units = "cm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# Export summary statistics

write.table(
  rare_summary,
  file.path(output_dir, paste0(output_name, "_summary.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)