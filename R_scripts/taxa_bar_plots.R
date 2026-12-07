###############################################################################
# Taxonomic composition bar plots - Broadbalk 16S rRNA (bacteria) and ITS (fungi)
#
# Relative abundance of the most abundant phyla in rhizosphere and bulk soil,
# with and without fungicide (sections 1 and 6, plots 9 and 10).
# These plots are panels A (bacteria) and B (fungi) of Figure 2.
#
# Inputs (in `input_dir`; created by beta_diversity.R):
#   broadbalk5.rds        Filtered bacteria (16S) phyloseq object, raw counts
#   broadbalk_its2.rds    Filtered fungi (ITS) phyloseq object, raw counts
#
# Outputs (in `output_dir`):
#   bacterial_taxa_plot.svg, fungal_taxa_plot.svg
#
# Objects left in the R session for Figure2.R:
#   bac_taxa_plot, fun_taxa_plot
###############################################################################


# ---- Settings ----------------------------------------------------------------
input_dir  <- "data"      # folder containing the .rds files
output_dir <- "results"   # folder for results (created if missing)

top_n_phyla <- 10         # number of phyla shown; all others become "Others"

# Order of the bars
group_levels <- c("rhizosphere_F", "rhizosphere_noF",
                  "bulk_soil_F",   "bulk_soil_noF")

library(phyloseq)
library(dplyr)
library(ggplot2)
library(scico)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
in_path  <- function(f) file.path(input_dir, f)
out_path <- function(f) file.path(output_dir, f)


# ---- Function to build one bar plot ------------------------------------------
# ps          phyloseq object (raw counts)
# palette     scico palette name
# n_colours   number of colours to draw from the palette (default: one per phylum)
make_taxa_plot <- function(ps, palette, n_colours = NULL, top_n = top_n_phyla) {
  
  # Collapse to phylum and convert to relative abundance within each sample
  ps_phylum <- tax_glom(ps, taxrank = "Phylum")
  ps_rel    <- transform_sample_counts(ps_phylum, function(x) x / sum(x))
  
  # Long format; keep study samples (sections 1 and 6, plots 9 and 10)
  df <- psmelt(ps_rel) %>%
    filter(section %in% c("1", "6"), plot %in% c("9", "10")) %>%
    mutate(niche_fungicide = factor(niche_fungicide, levels = group_levels))
  
  if (anyNA(df$niche_fungicide)) {
    warning("Some samples do not belong to the four niche x fungicide groups.")
  }
  
  # Most abundant phyla overall; the rest are grouped as "Others"
  top_phyla <- df %>%
    group_by(Phylum) %>%
    summarise(total_abundance = sum(Abundance), .groups = "drop") %>%
    arrange(desc(total_abundance)) %>%
    slice_head(n = top_n) %>%
    pull(Phylum)
  
  df <- df %>%
    mutate(Phylum2 = if_else(Phylum %in% top_phyla,
                             as.character(Phylum), "Others"))
  
  # Sum phyla within each sample (so "Others" adds up the grouped phyla),
  # then average across samples within each group
  df_group <- df %>%
    group_by(niche_fungicide, Sample, Phylum2) %>%
    summarise(Abundance = sum(Abundance), .groups = "drop") %>%
    group_by(niche_fungicide, Phylum2) %>%
    summarise(Abundance = mean(Abundance), .groups = "drop")
  
  # Colours (named by phylum); "Others" is grey
  phyla <- sort(unique(df_group$Phylum2))
  n     <- if (is.null(n_colours)) length(phyla) else n_colours
  cols  <- scico(n, palette = palette)[seq_along(phyla)]
  names(cols) <- phyla
  cols["Others"] <- "grey70"
  
  ggplot(df_group, aes(x = niche_fungicide, y = Abundance, fill = Phylum2)) +
    geom_bar(stat = "identity", position = "fill") +
    scale_fill_manual(values = cols) +
    scale_y_continuous(labels = scales::percent) +
    theme_bw(base_size = 14) +
    labs(x = "", y = "Relative abundance (%)", fill = "Phylum") +
    theme(
      axis.text.x  = element_text(angle = 90, hjust = 1, size = 6),
      axis.text.y  = element_text(size = 6),
      axis.title.x = element_text(size = 6),
      axis.title.y = element_text(size = 8),
      legend.text  = element_text(size = 6),
      legend.title = element_text(size = 6)
    )
}


# ---- Bacteria (16S) ----------------------------------------------------------
bac_taxa_plot <- make_taxa_plot(
  readRDS(in_path("broadbalk5.rds")),
  palette = "batlow"
)
print(bac_taxa_plot)
ggsave(out_path("bacterial_taxa_plot.svg"), plot = bac_taxa_plot,
       width = 7, height = 10)


# ---- Fungi (ITS) -------------------------------------------------------------
# n_colours = 12 keeps the colours used in the published figure
fun_taxa_plot <- make_taxa_plot(
  readRDS(in_path("broadbalk_its2.rds")),
  palette   = "lisbon",
  n_colours = 12
)
print(fun_taxa_plot)
ggsave(out_path("fungal_taxa_plot.svg"), plot = fun_taxa_plot,
       width = 7, height = 10)

