# Chromosome 8 inversion: DEG proportions and Fisher's exact tests
# European flat oyster (Ostrea edulis) – natural Bonamia ostreae infection.
# Run from the directory containing C8_counts.tsv:
#   Rscript C8_barplot.R
# Requires R and ggplot2.
# To analyse other data, supply a TSV with the same five column names
# and adjust the factor levels/labels below as needed.

library(ggplot2)

##################################################################
# Input and output parameters
##################################################################

input_file <- "C8_counts.tsv"
output_dir <- "output/"
output_name <- "C8_barplot"

level_order <- c("L1", "L2", "L3")
regulation_order <- c("Downregulated", "Upregulated")
region_order <- c("C8 inversion", "Remaining genome")
region_colours <- c("C8 inversion" = "#4878A8",
                    "Remaining genome" = "#A5A5A5")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

##################################################################
# Load differential expression statistics
##################################################################

# Level: infection level compared with uninfected individuals
# Regulation: direction of differential expression
# Region: genomic region (inversion or remainder of the genome)
# DEGs: number of differentially expressed genes in that region
# Total: number of heart-expressed genes in that region
#
# The supplied data describe 7,914 heart-expressed genes:
# 346 within the C8 inversion and 7,568 outside it.
# Both functionally annotated and unannotated genes are included.

df <- read.delim(input_file, header = TRUE, stringsAsFactors = FALSE,
                 check.names = FALSE)

required <- c("Level", "Regulation", "Region", "DEGs", "Total")
stopifnot(all(required %in% names(df)))
df <- df[, required]
stopifnot(!anyNA(df),
          is.numeric(df$DEGs), is.numeric(df$Total),
          all(is.finite(df$DEGs)), all(is.finite(df$Total)),
          all(df$DEGs == floor(df$DEGs)),
          all(df$Total == floor(df$Total)),
          all(df$Total > 0),
          all(df$DEGs >= 0 & df$DEGs <= df$Total),
          all(df$Level %in% level_order),
          all(df$Regulation %in% regulation_order),
          all(df$Region %in% region_order),
          !anyDuplicated(df[c("Level", "Regulation", "Region")]))

expected <- expand.grid(Level = level_order,
                        Regulation = regulation_order,
                        Region = region_order,
                        stringsAsFactors = FALSE)
stopifnot(nrow(df) == nrow(expected))

##################################################################
# Calculate DEG percentages and compare genomic regions
##################################################################

df$Percentage <- 100 * df$DEGs / df$Total

# Each two-sided Fisher's exact test compares DEGs versus all other
# heart-expressed genes in the inversion and the remaining genome.
# Upregulated and downregulated genes are tested separately.
# Benjamini–Hochberg correction is applied across the six comparisons.

tests <- expand.grid(Level = level_order,
                     Regulation = regulation_order,
                     stringsAsFactors = FALSE)

tests$p_value <- vapply(seq_len(nrow(tests)), function(i) {
  sub <- df[df$Level == tests$Level[i] &
              df$Regulation == tests$Regulation[i], ]
  sub <- sub[match(region_order, sub$Region), ]
  tab <- cbind(DEGs = sub$DEGs, Other = sub$Total - sub$DEGs)
  rownames(tab) <- region_order
  fisher.test(tab, alternative = "two.sided")$p.value
}, numeric(1))

tests$FDR <- p.adjust(tests$p_value, method = "BH")

write.table(tests,
            file.path(output_dir, "C8_Fisher_tests.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

print(tests)

##################################################################
# Set genomic region and regulation order
##################################################################

df$Region <- factor(df$Region, levels = region_order)
df$Regulation <- factor(df$Regulation, levels = regulation_order)
df$Level <- factor(df$Level, levels = level_order)

# Keep the original 0–20% axis for the supplied data; increase it
# automatically for other inputs to avoid hiding larger percentages.
y_max <- max(20, ceiling(max(df$Percentage) / 5) * 5)

##################################################################
# Bar plot of differentially expressed genes
##################################################################

# Compare the proportion of DEGs within and outside
# the C8 inversion for each infection level.
#
# Upregulated and downregulated genes are represented
# in separate panels.

p <- ggplot(
  df,
  aes(x = Level, y = Percentage, fill = Region)
) +
  geom_col(
    position = position_dodge(0.8),
    width = 0.7
  ) +
  facet_wrap(~ Regulation) +
  scale_fill_manual(
    values = region_colours
  ) +
  scale_y_continuous(
    breaks = seq(0, y_max, 5),
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_cartesian(ylim = c(0, y_max)) +
  labs(
    x = "Infection level",
    y = "Differentially expressed genes (%)",
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(p)


##################################################################
# Export bar plot and differential expression statistics
##################################################################

ggsave(
  file.path(output_dir, paste0(output_name, ".tiff")),
  plot = p,
  width = 180,
  height = 110,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

ggsave(
  file.path(output_dir, paste0(output_name, ".pdf")),
  plot = p,
  width = 180,
  height = 110,
  units = "mm"
)

write.table(
  df,
  file.path(output_dir, paste0(output_name, "_data.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
