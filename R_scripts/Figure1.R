###############################################################################
# Figure 1 - Broadbalk: beta and alpha diversity (bacteria and fungi)
#
# Combines the individual panels into a single multi-panel figure and exports
# the plot legends as separate SVG files.
#
# Inputs (ggplot objects created by the upstream scripts, which must be run
# first in the same R session):
#
#   From beta_diversity.R
#     sub1_s1_s6_plot       Beta diversity ordination, bacteria (16S)
#     sub1_s1_s6_plot_its   Beta diversity ordination, fungi (ITS)
#
#   From alpha_diversity.R
#     figure_alpha_bac      Alpha diversity, bacteria (16S)
#     figure_alpha_fun      Alpha diversity, fungi (ITS)
#
# Outputs (written to the working directory):
#   beta_alpha_div_combined.svg   Combined figure (panels A-D, no legends)
#   legendp1.svg                  Legend for the beta diversity panels
#   legendp2.svg                  Legend for the alpha diversity panels
#
# Usage:
#   source("beta_diversity.R")
#   source("alpha_diversity.R")
#   source("Figure1.R")
###############################################################################


# ---- Settings ----------------------------------------------------------------
# Set the working directory to the folder where outputs should be saved
# setwd("path/to/folder")

library(ggplot2)
library(patchwork)
library(cowplot)
library(svglite)
library(grid)

# Check that the plot objects from the upstream scripts exist
required_objects <- c("sub1_s1_s6_plot", "sub1_s1_s6_plot_its",
                      "figure_alpha_bac", "figure_alpha_fun")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1))]
if (length(missing_objects) > 0) {
  stop("Missing input objects: ", paste(missing_objects, collapse = ", "),
       "\nRun beta_diversity.R and alpha_diversity.R first.")
}

# Output settings
out_combined <- "beta_alpha_div_combined.svg"
fig_width    <- 20
fig_height   <- 10


# ---- Panels ------------------------------------------------------------------
# Beta diversity (left column) and alpha diversity (right column)
p_beta_bac  <- sub1_s1_s6_plot
p_beta_fun  <- sub1_s1_s6_plot_its
p_alpha_bac <- figure_alpha_bac
p_alpha_fun <- figure_alpha_fun

# Remove legends from the combined figure (exported separately below)
no_legend <- theme(legend.position = "none")

beta_col  <- (p_beta_bac  + no_legend) / (p_beta_fun  + no_legend)
alpha_col <- (p_alpha_bac + no_legend) / (p_alpha_fun + no_legend)


# ---- Combine panels ----------------------------------------------------------
# Extract the beta diversity legend (panels A and B) and place it in the gap
# between the beta and alpha columns
legend_beta <- cowplot::get_legend(p_beta_bac)

final_plot <- wrap_plots(
  beta_col,
  wrap_elements(full = legend_beta),   # legend for panels A and B
  alpha_col,
  plot_spacer(),                       # empty space on the right
  ncol   = 4,
  widths = c(0.6, 0.3, 0.75, 0.6)
) +
  plot_annotation(tag_levels = "A")

print(final_plot)

# Note: SVG is a vector format, so no dpi setting is needed
ggsave(out_combined, plot = final_plot,
       width = fig_width, height = fig_height)


# ---- Export legends ----------------------------------------------------------
save_legend <- function(plot, file, width, height) {
  legend <- cowplot::get_legend(plot)
  svglite::svglite(file, width = width, height = height)
  grid::grid.draw(legend)
  dev.off()
}

save_legend(p_beta_bac,  "legendp1.svg", width = 2, height = 1.8)
save_legend(p_alpha_bac, "legendp2.svg", width = 2, height = 0.8)
