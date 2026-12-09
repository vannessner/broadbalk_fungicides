###############################################################################
# CLAM test (classification of generalists and specialists) - Broadbalk
#
# Figure 4 of the paper (panel A: bacteria, panel B: fungi).
#
# Classifies ASVs as specialists for fungicide (F), specialists for no
# fungicide (noF), generalists or too rare, separately for the rhizosphere and
# for bulk soil, for bacteria (16S) and fungi (ITS).
# Samples: sections 1 and 6, plots 9 and 10 (inorganic N).
#
# Inputs (in `input_dir`; created by beta_diversity.R):
#   broadbalk5.rds        Filtered bacteria (16S) phyloseq object, raw counts
#   broadbalk_its2.rds    Filtered fungi (ITS) phyloseq object, raw counts
#
# Outputs (in `output_dir`):
#   CLAMtest_combined.svg   Figure 4. Panel A: bacteria. Panel B: fungi.
#
# Notes:
#   - Prevalence filtering is applied within each subset of samples (not before
#     subsetting), so taxa relevant to a given comparison are not removed.
#     ASVs found in fewer than `min_samples_*` samples are dropped.
#   - In the plots, the y axis is abundance in the F group and the x axis is
#     abundance in the noF group (both +1, log scale).
###############################################################################


# ---- Settings ----------------------------------------------------------------
input_dir  <- "data"      # folder containing the .rds files
output_dir <- "results"   # folder for results (created if missing)

clam_alpha <- 0.005       # significance level for clamtest()

# Prevalence filter: keep ASVs detected in at least this many samples of the
# subset being tested (0 = no filtering)
min_samples_bac <- 3
min_samples_fun <- 0      # no prevalence filter for fungi, as in the original analysis

library(vegan)
library(phyloseq)
library(ggplot2)
library(dplyr)
library(purrr)
library(patchwork)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
in_path  <- function(f) file.path(input_dir, f)
out_path <- function(f) file.path(output_dir, f)

# Plot settings
class_levels  <- c("Specialist_F", "Specialist_noF", "Generalist", "Too_rare")
source_levels <- c("Bulk Soil", "Rhizosphere")

group_colors <- c("Specialist_F"   = "black",
                  "Specialist_noF" = "blue",
                  "Generalist"     = "lightgrey",
                  "Too_rare"       = "darkgrey")

# Where the class labels are drawn in each panel (data coordinates)
label_positions <- data.frame(
  Class   = class_levels,
  label_x = c(20, 20000, 500, 3),
  label_y = c(50000, 3, 500, 5)
)


# ---- Functions ---------------------------------------------------------------

# Keep the study samples: sections 1 and 6, plots 9 and 10
subset_study_samples <- function(ps) {
  ps <- subset_samples(ps, section %in% c("1", "6"))
  subset_samples(ps, plot %in% c("9", "10"))
}

# Run clamtest (F vs noF) within one niche ("rhizosphere" or "bulk_soil")
run_clamtest <- function(ps, niche_value, min_samples) {
  
  # Subset samples, then apply the prevalence filter within this subset
  ps_sub <- subset_study_samples(ps)
  ps_sub <- prune_samples(sample_data(ps_sub)$niche %in% niche_value, ps_sub)
  ps_sub <- filter_taxa(ps_sub, function(x) sum(x > 0) >= min_samples, TRUE)
  
  # Abundance matrix with samples as rows; remove ASVs with zero counts
  mat <- as(otu_table(ps_sub), "matrix")
  if (taxa_are_rows(ps_sub)) mat <- t(mat)
  mat <- mat[, colSums(mat) > 0, drop = FALSE]
  
  # Group of each sample, in the same order as the matrix rows
  meta   <- data.frame(sample_data(ps_sub))[rownames(mat), , drop = FALSE]
  groups <- factor(as.character(meta$fungicide), levels = c("F", "noF"))
  stopifnot(!anyNA(groups), length(groups) == nrow(mat))
  
  message(niche_value, ": ", nrow(mat), " samples (",
          paste(levels(groups), table(groups), sep = " = ", collapse = ", "),
          "), ", ncol(mat), " ASVs")
  
  clamtest(mat, groups = groups, alpha = clam_alpha)
}

# Abundances (+1) and class of each ASV
clam_to_df <- function(clam_result, source) {
  data.frame(
    Group1 = clam_result[, 2] + 1,   # abundance in F
    Group2 = clam_result[, 3] + 1,   # abundance in noF
    Class  = clam_result$Classes,
    Source = source
  )
}

# Threshold lines drawn on the plot
threshold_data <- function(clam_result, source) {
  minv <- summary(clam_result)$minv
  xmin <- minv[[2]][1, 1]
  ymin <- minv[[1]][1, 2]
  curve <- approx(c(xmin, 1), c(1, ymin))
  
  list(
    vertical   = data.frame(x = rep(xmin + 1, 2), y = c(1, 1e6), Source = source),
    horizontal = data.frame(x = c(1, 1e6), y = rep(ymin + 1, 2), Source = source),
    curve      = data.frame(x = curve$x + 1, y = curve$y + 1, Source = source),
    group1     = data.frame(x = minv[[1]][, 1] + 1, y = minv[[1]][, 2] + 1, Source = source),
    group2     = data.frame(x = minv[[2]][, 1] + 1, y = minv[[2]][, 2] + 1, Source = source)
  )
}

# CLAM plot with one panel for the rhizosphere and one for bulk soil
make_clam_plot <- function(clam_rz, clam_bs) {
  
  results <- list("Rhizosphere" = clam_rz, "Bulk Soil" = clam_bs)
  
  # Points
  points <- imap_dfr(results, ~ clam_to_df(.x, .y)) %>%
    mutate(Class  = factor(Class,  levels = class_levels),
           Source = factor(Source, levels = source_levels))
  
  # Threshold lines
  thresholds <- imap(results, ~ threshold_data(.x, .y))
  get_lines <- function(name) {
    map_dfr(thresholds, ~ .x[[name]]) %>%
      mutate(Source = factor(Source, levels = source_levels))
  }
  
  # Percentage of ASVs in each class, with label positions
  percentages <- points %>%
    dplyr::group_by(Source, Class) %>%
    dplyr::summarise(Count = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(Source) %>%
    dplyr::mutate(Percentage = round(Count / sum(Count) * 100, 1)) %>%
    dplyr::ungroup() %>%
    dplyr::left_join(label_positions, by = "Class") %>%
    dplyr::mutate(angle = dplyr::if_else(Class == "Generalist", 30, 0))
  
  axis_breaks <- c(1, 10, 100, 1000, 10000)
  axis_labels <- c("1", "10", "100", "1K", "10K")
  
  ggplot(points, aes(x = Group2, y = Group1)) +
    geom_point(aes(color = Class), shape = 16, alpha = 0.8, size = 2) +
    scale_color_manual(values = group_colors, drop = FALSE) +
    scale_x_log10(breaks = axis_breaks, labels = axis_labels) +
    scale_y_log10(breaks = axis_breaks, labels = axis_labels) +
    
    # Threshold and classification lines
    geom_line(data = get_lines("vertical"),   aes(x = x, y = y),
              linetype = "dashed", color = "lightgray", inherit.aes = FALSE) +
    geom_line(data = get_lines("horizontal"), aes(x = x, y = y),
              linetype = "dashed", color = "lightgray", inherit.aes = FALSE) +
    geom_line(data = get_lines("curve"),      aes(x = x, y = y),
              linetype = "dotted", color = "lightgray", inherit.aes = FALSE) +
    geom_line(data = get_lines("group1"),     aes(x = x, y = y),
              linetype = "dashed", color = "black", inherit.aes = FALSE) +
    geom_line(data = get_lines("group2"),     aes(x = x, y = y),
              linetype = "dotted", color = "blue", inherit.aes = FALSE) +
    
    facet_wrap(~ Source, ncol = 2, drop = FALSE) +
    labs(x = "noF abundance (+1)", y = "F abundance (+1)") +
    
    # Class names and percentages
    geom_text(data = percentages,
              aes(x = label_x, y = label_y, angle = angle,
                  label = paste0(Class, " (", Percentage, "%)")),
              inherit.aes = FALSE, color = "black",
              fontface = "bold", size = 3.5) +
    
    theme_minimal(base_size = 12) +
    theme(legend.position  = "none",
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
}


# ---- Bacteria (16S) ----------------------------------------------------------
broadbalk5 <- readRDS(in_path("broadbalk5.rds"))

clam_bac_rz <- run_clamtest(broadbalk5, "rhizosphere", min_samples_bac)
clam_bac_bs <- run_clamtest(broadbalk5, "bulk_soil",   min_samples_bac)

clam_plot_bac <- make_clam_plot(clam_bac_rz, clam_bac_bs)
print(clam_plot_bac)


# ---- Fungi (ITS) -------------------------------------------------------------
broadbalk_its2 <- readRDS(in_path("broadbalk_its2.rds"))

clam_fun_rz <- run_clamtest(broadbalk_its2, "rhizosphere", min_samples_fun)
clam_fun_bs <- run_clamtest(broadbalk_its2, "bulk_soil",   min_samples_fun)

clam_plot_fun <- make_clam_plot(clam_fun_rz, clam_fun_bs)
print(clam_plot_fun)


# ---- Combined figure (Figure 4) ----------------------------------------------
figure_clamtest <- (clam_plot_bac / clam_plot_fun) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A")

ggsave(out_path("CLAMtest_combined.svg"), plot = figure_clamtest,
       width = 10, height = 10)
