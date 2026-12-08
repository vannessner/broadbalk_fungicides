###############################################################################
# Differential abundance (DESeq2) and volcano plots - Broadbalk
#
# Compares fungicide (F) with no fungicide (noF) separately in the rhizosphere
# and in bulk soil, for bacteria (16S) and fungi (ITS).
# Samples: sections 1 and 6, plots 9 and 10 (inorganic N).
# The volcano plots are panels C-F of Figure 2.
#
# Inputs (in `input_dir`; created by beta_diversity.R):
#   broadbalk5.rds        Filtered bacteria (16S) phyloseq object, raw counts
#   broadbalk_its2.rds    Filtered fungi (ITS) phyloseq object, raw counts
#
# Outputs (in `output_dir`):
#   DESeq2_F_vs_noF_<group>.csv               Full results for each comparison
#   DESeq2_significant_F_vs_noF_<group>.csv   Results with adjusted p < 0.05
#   <Bacteria|Fungi>_<Rhizosphere|Bulk>_Differential_ASVs.csv
#                                             ASVs with adjusted p < 0.05 and
#                                             |log2 fold change| > 0.5
#   (<group> = bac_rz, bac_bs, fun_rz or fun_bs)
#
# Objects left in the R session for Figure2.R:
#   volcano_bac_rz, volcano_bac_bs, volcano_fun_rz, volcano_fun_bs
###############################################################################


# ---- Settings ----------------------------------------------------------------
input_dir  <- "data"      # folder containing the .rds files
output_dir <- "results"   # folder for results (created if missing)

padj_cutoff <- 0.05       # adjusted p-value threshold
lfc_cutoff  <- 0.5        # |log2 fold change| threshold (volcano plots, tables)

library(phyloseq)
library(DESeq2)
library(dplyr)            # load after DESeq2 so dplyr functions are not masked
library(ggplot2)
library(ggrepel)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
in_path  <- function(f) file.path(input_dir, f)
out_path <- function(f) file.path(output_dir, f)


# ---- Helper functions --------------------------------------------------------

# Keep the study samples: sections 1 and 6, plots 9 and 10
subset_study_samples <- function(ps) {
  ps <- subset_samples(ps, section %in% c("1", "6"))
  subset_samples(ps, plot %in% c("9", "10"))
}

# DESeq2 comparison F vs noF within one niche ("rhizosphere" or "bulk_soil").
# Writes the full and the significant results to CSV and returns the full table.
run_deseq_fungicide <- function(ps, niche_value, label) {
  
  # Keep one niche; set noF as the reference level
  ps_niche <- prune_samples(sample_data(ps)$niche %in% niche_value, ps)
  sample_data(ps_niche)$fungicide <- droplevels(
    factor(sample_data(ps_niche)$fungicide, levels = c("noF", "F"))
  )
  message(label, ": ", paste(names(table(sample_data(ps_niche)$fungicide)),
                             table(sample_data(ps_niche)$fungicide),
                             sep = " = ", collapse = ", "))
  
  # Remove rare ASVs
  ps_niche <- prune_taxa(taxa_sums(ps_niche) > 10, ps_niche)
  
  # DESeq2 (Wald test)
  dds <- phyloseq_to_deseq2(ps_niche, ~ fungicide)
  dds <- DESeq(dds, test = "Wald", fitType = "parametric")
  
  res <- results(dds,
                 contrast    = c("fungicide", "F", "noF"),
                 alpha       = padj_cutoff,
                 cooksCutoff = FALSE)
  
  # Add taxonomy
  tax    <- as.data.frame(tax_table(ps_niche))
  res_df <- cbind(as.data.frame(res), tax[rownames(res), , drop = FALSE])
  
  sig_df <- res_df %>% filter(padj < padj_cutoff)
  message(label, ": ", nrow(sig_df), " ASVs with adjusted p < ", padj_cutoff)
  
  write.csv(res_df, out_path(paste0("DESeq2_F_vs_noF_", label, ".csv")))
  write.csv(sig_df, out_path(paste0("DESeq2_significant_F_vs_noF_", label, ".csv")))
  
  res_df
}

# Treat uninformative taxonomy labels as missing
clean_rank <- function(x) {
  x <- as.character(x)
  x[x %in% c("unidentified", "Unclassified", "NA", "")] <- NA
  x
}

# Add an ASV column and the lowest available taxonomic rank (TaxonLabel)
label_taxa <- function(res) {
  tax_ranks <- c("Genus", "Family", "Order", "Class", "Phylum")
  res <- as.data.frame(res)
  res$ASV <- rownames(res)
  res %>%
    mutate(across(all_of(tax_ranks), clean_rank),
           TaxonLabel = coalesce(Genus, Family, Order, Class, Phylum))
}

# Volcano plot
# label_size: size of the taxon labels (ggplot2 text size in mm; smaller = smaller labels)
# max_overlaps: labels that would overlap too many others are dropped; lower this
#               to show fewer labels in crowded plots
plot_volcano <- function(res, max_overlaps = 50, label_size = 2) {
  
  res_df <- label_taxa(res) %>%
    filter(!is.na(padj)) %>%
    mutate(sig = case_when(
      padj < padj_cutoff & log2FoldChange >  lfc_cutoff ~ "Enriched in F",
      padj < padj_cutoff & log2FoldChange < -lfc_cutoff ~ "Depleted in F",
      TRUE ~ "NS"
    ))
  
  ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = sig)) +
    geom_point(alpha = 0.6, size = 2) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed") +
    geom_text_repel(data = subset(res_df, sig != "NS" & !is.na(TaxonLabel)),
                    aes(label = TaxonLabel),
                    size = label_size, max.overlaps = max_overlaps,
                    box.padding = 0.2, segment.size = 0.25) +
    # Fixed limits keep all three legend entries in every plot, so the shared
    # legend in Figure2.R is merged into one
    scale_color_manual(values = c("Depleted in F" = "red",
                                  "Enriched in F" = "darkgreen",
                                  "NS"            = "grey70"),
                       limits = c("Depleted in F", "Enriched in F", "NS"),
                       drop = FALSE) +
    labs(x = "log2 FoldChange", y = "-log10(adjusted p-value)", color = NULL) +
    theme_classic() +
    theme(legend.position = "right")
}

# Table of ASVs that differ significantly between F and noF
make_differential_table <- function(res) {
  label_taxa(res) %>%
    mutate(
      Taxon = coalesce(TaxonLabel, ASV),
      Enriched_in = case_when(
        padj < padj_cutoff & log2FoldChange >  lfc_cutoff ~ "F",
        padj < padj_cutoff & log2FoldChange < -lfc_cutoff ~ "noF",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(Enriched_in)) %>%
    arrange(padj) %>%
    select(ASV, Taxon, Domain, Phylum, Class, Order, Family, Genus,
           baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, Enriched_in)
}


# ---- Load data ---------------------------------------------------------------
bac <- subset_study_samples(readRDS(in_path("broadbalk5.rds")))
fun <- subset_study_samples(readRDS(in_path("broadbalk_its2.rds")))


# ---- DESeq2: F vs noF --------------------------------------------------------
res_bac_rz <- run_deseq_fungicide(bac, "rhizosphere", "bac_rz")
res_bac_bs <- run_deseq_fungicide(bac, "bulk_soil",   "bac_bs")
res_fun_rz <- run_deseq_fungicide(fun, "rhizosphere", "fun_rz")
res_fun_bs <- run_deseq_fungicide(fun, "bulk_soil",   "fun_bs")


# ---- Volcano plots (Figure 2, panels C-F) ------------------------------------
volcano_bac_rz <- plot_volcano(res_bac_rz)                      # C
volcano_bac_bs <- plot_volcano(res_bac_bs)                      # D
volcano_fun_rz <- plot_volcano(res_fun_rz)                      # E
volcano_fun_bs <- plot_volcano(res_fun_bs, max_overlaps = 80)   # F

print(volcano_bac_rz)
print(volcano_bac_bs)
print(volcano_fun_rz)
print(volcano_fun_bs)


# ---- Tables of differentially abundant ASVs ----------------------------------
write.csv(make_differential_table(res_bac_rz),
          out_path("Bacteria_Rhizosphere_Differential_ASVs.csv"), row.names = FALSE)
write.csv(make_differential_table(res_bac_bs),
          out_path("Bacteria_Bulk_Differential_ASVs.csv"),        row.names = FALSE)
write.csv(make_differential_table(res_fun_rz),
          out_path("Fungi_Rhizosphere_Differential_ASVs.csv"),    row.names = FALSE)
write.csv(make_differential_table(res_fun_bs),
          out_path("Fungi_Bulk_Differential_ASVs.csv"),           row.names = FALSE)
