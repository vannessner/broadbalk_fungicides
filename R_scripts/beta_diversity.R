###############################################################################
# Beta diversity analyses - Broadbalk 16S rRNA (bacteria) and ITS (fungi)
#
# Author:  Vanessa Nessner
# Version: May 2026
#
# What this script does:
#   1. Builds phyloseq objects for bacteria (16S) and fungi (ITS) and filters
#      unwanted taxa.
#   2. Subsets rhizosphere and bulk soil samples from sections 1 and 6 and
#      plots 9 and 10 (inorganic N).
#   3. Normalises counts (DESeq2 variance-stabilising transformation).
#   4. Runs Bray-Curtis PCoA, PERMANOVA and a test of group dispersion.
#   5. Draws PCoA plots, which are used by Figure1.R.
#
# Inputs (in `input_dir`):
#   Bacteria: asv_table_new_bac.txt, modified_taxonomy_bac.txt,
#             metadata_bac.txt, tree_bac.nwk
#   Fungi:    otu_table2_new_fun.txt, modified_taxonomy_fun.txt,
#             ITS_metadata.txt, tree_fun.nwk
#
# Outputs (in `output_dir`):
#   broadbalk5.rds, broadbalk_its2.rds       Filtered phyloseq objects
#                                            (used by alpha_diversity.R)
#   sub1_s1_s6_broadbalk(_its).rds           Subsetted phyloseq objects
#   deseq_sub1_s1_s6_bb(_its).rds            Normalised phyloseq objects
#   beta_diversity_bac.svg / _fun.svg        PCoA plots
#   beta_diversity_combined.svg              Both PCoA plots side by side
#
# Objects left in the R session for Figure1.R:
#   sub1_s1_s6_plot       (bacteria PCoA plot)
#   sub1_s1_s6_plot_its   (fungi PCoA plot)
###############################################################################


# ---- Settings ----------------------------------------------------------------
input_dir  <- "path/to/input"    # folder containing the input files
output_dir <- "path/to/output"   # folder for results (created if missing)

set.seed(123)                    # for reproducible permutation tests

# Optional: install ggpubr and svglite if not already installed
# install.packages(c("ggpubr", "svglite"))

library(phyloseq)
library(DESeq2)
library(vegan)
library(rncl)     # read_newick_phylo()
library(ggplot2)
library(ggpubr)   # ggarrange()

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
in_path  <- function(f) file.path(input_dir, f)
out_path <- function(f) file.path(output_dir, f)

# Colours for the niche x fungicide groups
niche_fungicide_colours <- c(
  "bulk_soil_F"     = "brown",
  "bulk_soil_noF"   = "sandybrown",
  "rhizosphere_F"   = "darkgreen",
  "rhizosphere_noF" = "lightgreen",
  "rhizosphere"     = "forestgreen",   # niche ellipse
  "bulk_soil"       = "saddlebrown"    # niche ellipse
)

# Metadata columns converted to factors
mehlich_elements <- c("Al", "As", "B", "Ca", "Cd", "Co", "Cr", "Cu", "Fe", "K",
                      "Mg", "Mn", "Mo", "Na", "Ni", "P", "Pb", "Se", "Ti", "Zn")
total_elements   <- c("Al", "As", "Ca", "Cd", "Co", "Cr", "Cu", "Fe", "K", "Mg",
                      "Mn", "Mo", "Na", "Ni", "P", "Pb", "S", "Se", "Ti", "Zn")

factor_cols <- c(
  "niche", "fungicide", "nitrogen", "fungicide_nitrogen", "niche_fungicide_N",
  "niche_fungicide", "niche_fungicide_plot", "section", "herbicides",
  "fungicides", "plot", "strip", "N_form", "treatment", "P_history",
  "K_history", "Mg_history", "N_level", "kg_N", "FYM", "percentage_N",
  "percentage_C", "percentage_IC", "pH", "no3", "NH4", "OlsenP",
  paste0(mehlich_elements, "Mehlich"),
  paste0(total_elements, "Total")
)


# ---- Helper functions --------------------------------------------------------

# Print a one-line summary of a phyloseq object
report <- function(ps, label) {
  message(sprintf("%s: %d taxa, %d samples, %s reads", label,
                  ntaxa(ps), nsamples(ps),
                  format(sum(sample_sums(ps)), big.mark = ",")))
}

# Read sample metadata and convert the listed columns to factors
read_metadata <- function(file) {
  meta <- read.table(file, header = TRUE, sep = "\t", fill = TRUE, row.names = 1)
  missing_cols <- setdiff(factor_cols, names(meta))
  if (length(missing_cols) > 0) {
    warning("Columns not found in ", basename(file), ": ",
            paste(missing_cols, collapse = ", "))
  }
  cols <- intersect(factor_cols, names(meta))
  meta[cols] <- lapply(meta[cols], as.factor)
  sample_data(meta, errorIfNULL = TRUE)
}

# Build a phyloseq object from the four input files
build_phyloseq <- function(otu_file, tax_file, meta_file, tree_file) {
  otu <- as.matrix(read.table(in_path(otu_file), header = TRUE, row.names = 1))
  
  tax <- read.table(in_path(tax_file), sep = "\t", header = TRUE, fill = TRUE)
  rownames(tax) <- tax$ASV
  
  tree <- read_newick_phylo(file = in_path(tree_file), simplify = FALSE)
  
  phyloseq(otu_table(otu, taxa_are_rows = TRUE, errorIfNULL = TRUE),
           tax_table(as.matrix(tax)),
           read_metadata(in_path(meta_file)),
           tree)
}

# Subset to sections 1 and 6, plots 9 and 10 (inorganic N),
# normalise with DESeq2 VST, then run PCoA, PERMANOVA and dispersion tests.
# `suffix` is used to name output files ("" for bacteria, "_its" for fungi).
run_beta_analysis <- function(ps, suffix = "") {
  
  # Subset samples
  ps_sub <- subset_samples(ps, section %in% c("1", "6"))
  ps_sub <- subset_samples(ps_sub, plot %in% c("9", "10"))
  report(ps_sub, paste0("Subset", suffix))
  saveRDS(ps_sub, out_path(paste0("sub1_s1_s6_broadbalk", suffix, ".rds")))
  
  # Set "F" as the reference level of fungicide
  meta <- sample_data(ps_sub)
  meta$fungicide <- relevel(meta$fungicide, ref = "F")
  sample_data(ps_sub) <- meta
  
  # Normalise ASV counts with DESeq2
  dds <- phyloseq_to_deseq2(ps_sub, ~ fungicide)
  dds <- dds[rowSums(DESeq2::counts(dds)) > 3, ]   # remove low-count rows
  
  cts <- DESeq2::counts(dds)
  geo_means <- apply(cts, 1, function(row) {
    if (all(row == 0)) 0 else exp(sum(log(row[row != 0])) / length(row))
  })
  dds <- DESeq2::estimateSizeFactors(dds, geoMeans = geo_means)
  
  vst <- t(SummarizedExperiment::assay(
    DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)))
  vst[vst < 0] <- 0   # set negative values to zero
  
  # Rebuild phyloseq object with normalised counts (taxa as rows)
  ps_norm <- phyloseq(otu_table(t(vst), taxa_are_rows = TRUE, errorIfNULL = TRUE),
                      tax_table(ps_sub),
                      sample_data(ps_sub))
  report(ps_norm, paste0("Normalised", suffix))
  saveRDS(ps_norm, out_path(paste0("deseq_sub1_s1_s6_bb", suffix, ".rds")))
  
  # PCoA (Bray-Curtis)
  pcoa <- ordinate(ps_norm, "PCoA", "bray")
  
  pcoa_plot <- plot_ordination(ps_norm, pcoa, type = "samples",
                               color = "niche_fungicide") +
    geom_point(size = 5) +
    scale_color_manual(values = niche_fungicide_colours,
                       name = "Niche x Fungicide") +
    stat_ellipse(aes(group = niche, colour = niche),
                 level = 0.95, linetype = "solid") +
    theme_classic(base_size = 14) +
    theme(
      axis.title      = element_text(face = "bold"),
      axis.text       = element_text(color = "black"),
      legend.title    = element_text(face = "bold"),
      legend.text     = element_text(size = 11),
      legend.position = "right",
      plot.margin     = margin(10, 10, 10, 10)
    )
  
  # PERMANOVA on Bray-Curtis distances (`*` tests interactions between terms)
  bray_dist <- phyloseq::distance(ps_norm, method = "bray")
  meta_df   <- data.frame(sample_data(ps_norm))
  
  permanova <- adonis2(bray_dist ~ niche * fungicide * plot,
                       data = meta_df, by = "terms")
  
  # Test homogeneity of group dispersions (fungicide groups).
  # A significant result means PERMANOVA differences may partly reflect
  # differences in dispersion rather than in community composition.
  dispersion      <- betadisper(bray_dist, meta_df$fungicide)
  dispersion_test <- permutest(dispersion)
  
  list(ps = ps_norm, plot = pcoa_plot, permanova = permanova,
       dispersion = dispersion, dispersion_test = dispersion_test)
}


# ==============================================================================
# BACTERIA (16S rRNA)
# ==============================================================================

broadbalk <- build_phyloseq(
  otu_file  = "asv_table_new_bac.txt",
  tax_file  = "modified_taxonomy_bac.txt",
  meta_file = "metadata_bac.txt",
  tree_file = "tree_bac.nwk"
)
report(broadbalk, "Bacteria, unfiltered")
rank_names(broadbalk)

# Filter taxa
broadbalk2 <- subset_taxa(broadbalk,
                          !is.na(Phylum) & !Phylum %in% c("", "uncharacterized"))  # unclassified
broadbalk3 <- subset_taxa(broadbalk2, Domain %in% "Bacteria")                      # archaea
broadbalk4 <- subset_taxa(broadbalk3, Order != "Chloroplast")                      # chloroplasts
broadbalk5 <- subset_taxa(broadbalk4, Family != "Mitochondria")                    # mitochondria

report(broadbalk2, "Bacteria, unclassified removed")
report(broadbalk3, "Bacteria, archaea removed")
report(broadbalk4, "Bacteria, chloroplasts removed")
report(broadbalk5, "Bacteria, mitochondria removed")

# Save filtered object for alpha diversity
saveRDS(broadbalk5, out_path("broadbalk5.rds"))

# Beta diversity: rhizosphere and bulk soil, sections 1 and 6, plots 9 and 10
# (beta diversity results change whenever the input samples change)
bac <- run_beta_analysis(broadbalk5, suffix = "")

print(bac$plot)
print(bac$permanova)
print(bac$dispersion_test)

ggsave(out_path("beta_diversity_bac.svg"), plot = bac$plot,
       width = 7, height = 10)

# Objects used by Figure1.R
sub1_s1_s6_plot     <- bac$plot
deseq_sub1_s1_s6_bb <- bac$ps


# ==============================================================================
# FUNGI (ITS)
# ==============================================================================

broadbalk_its <- build_phyloseq(
  otu_file  = "otu_table2_new_fun.txt",
  tax_file  = "modified_taxonomy_fun.txt",
  meta_file = "ITS_metadata.txt",
  tree_file = "tree_fun.nwk"
)
report(broadbalk_its, "Fungi, unfiltered")
rank_names(broadbalk_its)

# Filter taxa: remove those unclassified at phylum level
broadbalk_its2 <- subset_taxa(broadbalk_its,
                              !is.na(Phylum) & !Phylum %in% c("", "unassigned"))
report(broadbalk_its2, "Fungi, unclassified removed")

# Save filtered object for alpha diversity
saveRDS(broadbalk_its2, out_path("broadbalk_its2.rds"))

# Beta diversity: rhizosphere and bulk soil, sections 1 and 6, plots 9 and 10
fun <- run_beta_analysis(broadbalk_its2, suffix = "_its")

print(fun$plot)
print(fun$permanova)
print(fun$dispersion_test)

ggsave(out_path("beta_diversity_fun.svg"), plot = fun$plot,
       width = 7, height = 10)

# Objects used by Figure1.R
sub1_s1_s6_plot_its     <- fun$plot
deseq_sub1_s1_s6_bb_its <- fun$ps


# ==============================================================================
# COMBINED BETA DIVERSITY PLOT (bacteria and fungi, shared legend)
# ==============================================================================
# Note: the final Figure 1 is assembled in Figure1.R.

figure_beta <- ggarrange(
  sub1_s1_s6_plot, sub1_s1_s6_plot_its,
  ncol = 2, nrow = 1,
  common.legend = TRUE, legend = "right",
  labels = c("A", "B"),
  font.label = list(size = 12, face = "bold", hjust = -0.5, vjust = 1.5)
)
print(figure_beta)

ggsave(out_path("beta_diversity_combined.svg"), plot = figure_beta,
       width = 7, height = 10)

# Optional: save the whole workspace
# save.image(out_path("bb_beta.RData"))
