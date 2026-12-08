###############################################################################
# Figure 2 - Broadbalk: taxonomic composition and differential abundance
#
# Combines the taxa bar plots (panels A, B) and the DESeq2 volcano plots
# (panels C-F) into a single figure.
#
# Inputs (ggplot objects created by the upstream scripts, which must be run
# first in the same R session):
#
#   From taxa_barplots.R
#     bac_taxa_plot         A: relative abundance of phyla, bacteria (16S)
#     fun_taxa_plot         B: relative abundance of phyla, fungi (ITS)
#
#   From deseq2_differential_abundance.R
#     volcano_bac_rz        C: bacteria, rhizosphere, F vs noF
#     volcano_bac_bs        D: bacteria, bulk soil, F vs noF
#     volcano_fun_rz        E: fungi, rhizosphere, F vs noF
#     volcano_fun_bs        F: fungi, bulk soil, F vs noF
#
# Output (in `output_dir`):
#   Figure2.svg
#
# Usage:
#   source("R_scripts/taxa_barplots.R")
#   source("R_scripts/deseq2_differential_abundance.R")
#   source("R_scripts/Figure2.R")
###############################################################################


# ---- Settings ----------------------------------------------------------------
output_dir <- "results"   # folder for the figure (created if missing)
fig_width  <- 11
fig_height <- 13

library(ggplot2)
library(patchwork)
library(svglite)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Check that the plot objects from the upstream scripts exist
required_objects <- c("bac_taxa_plot", "fun_taxa_plot",
                      "volcano_bac_rz", "volcano_bac_bs",
                      "volcano_fun_rz", "volcano_fun_bs")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1))]
if (length(missing_objects) > 0) {
  stop("Missing input objects: ", paste(missing_objects, collapse = ", "),
       "\nRun taxa_barplots.R and deseq2_differential_abundance.R first.")
}


# ---- Combine panels ----------------------------------------------------------
# Left: bar plots (A, B). Right: 2 x 2 volcano plots (C-F) sharing one legend.
taxa_col <- bac_taxa_plot / fun_taxa_plot

# Only the first volcano plot keeps its legend (it has all three entries), so
# the shared legend cannot be duplicated. It is placed at the right of the grid.
no_legend <- theme(legend.position = "none")

volcano_grid <- ((volcano_bac_rz | (volcano_bac_bs + no_legend)) /
                 ((volcano_fun_rz + no_legend) | (volcano_fun_bs + no_legend))) +
  plot_layout(guides = "collect")

figure2 <- (taxa_col | volcano_grid) +
  plot_layout(widths = c(0.45, 1)) +
  plot_annotation(tag_levels = "A")

ggsave(file.path(output_dir, "Figure2.svg"), plot = figure2,
       width = fig_width, height = fig_height)

# Optional preview. The figure is large, so the RStudio Plots pane may be too
# small to show it. Open a bigger window first (e.g. windows() on Windows,
# quartz() on macOS, x11() on Linux) or open the saved SVG instead.
# print(figure2)
