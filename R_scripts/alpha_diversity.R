###############################################################################
# Alpha diversity analysis - Broadbalk bacterial (16S) data
# Rhizosphere and bulk soil, with and without fungicide
#
# Input:  broadbalk5.rds (phyloseq object created in Phyloseq.R)
# Output: alpha_diversity_table_bac_all.txt, bacterial_alpha_diversity.svg
#
# Steps:
#   1. Subset samples (rhizosphere and bulk soil, sections 1 and 6, plots 9 and 10)
#   2. Rarefy both compartments together to the same depth
#   3. Compute alpha diversity (Shannon, Chao1)
#   4. Wilcoxon tests (BH-adjusted) and final figure
###############################################################################

# ---- Libraries ---------------------------------------------------------------
library(phyloseq)
library(microbiome)
library(dplyr)
library(ggplot2)
library(ggpubr)      # geom_bracket()
library(rstatix)     # wilcox_test(), adjust_pvalue(), add_significance()
library(patchwork)

# ---- Settings ----------------------------------------------------------------
# Set your working directory to the folder containing the input file
# setwd("path/to/folder")

input_file <- "broadbalk5.rds"   # e.g. "data/broadbalk5.rds" if stored in a data folder
seed       <- 72327              # seed used for rarefaction (reproducibility)

# Colours for the figure (match the niche_fungicide levels)
fill_colours <- c(
  "rhizosphere_F"   = "darkgreen",
  "rhizosphere_noF" = "lightgreen",
  "bulk_soil_F"     = "brown",
  "bulk_soil_noF"   = "sandybrown"
)

# ---- Helper functions --------------------------------------------------------

# Compute alpha diversity indices and merge with sample metadata
compute_alpha <- function(ps) {
  alpha_df <- microbiome::alpha(ps, index = "all")
  alpha_df$sam_name <- rownames(alpha_df)
  alpha_df <- alpha_df[, !duplicated(colnames(alpha_df))]

  meta_df <- data.frame(sample_data(ps))
  meta_df$sam_name <- rownames(meta_df)

  merge(alpha_df, meta_df, by = "sam_name") %>%
    mutate(
      ranked_shannon = rank(diversity_shannon),
      ranked_chao1   = rank(chao1)
    )
}

# Build p-value bracket table for the figure
make_brackets <- function(by_niche, by_fungicide, max_y) {
  bind_rows(
    # F vs noF within rhizosphere
    by_niche %>% filter(niche == "Rhizosphere") %>%
      mutate(group1 = "F", group2 = "noF",
             xmin = 0.8, xmax = 1.2, y.position = max_y * 1.02),
    # F vs noF within bulk soil
    by_niche %>% filter(niche == "Bulk soil") %>%
      mutate(group1 = "F", group2 = "noF",
             xmin = 1.8, xmax = 2.2, y.position = max_y * 1.02),
    # Rhizosphere vs bulk soil, F
    by_fungicide %>% filter(fungicide == "F") %>%
      mutate(group1 = "Rhizosphere", group2 = "Bulk soil",
             xmin = 0.8, xmax = 1.8, y.position = max_y * 1.06),
    # Rhizosphere vs bulk soil, noF
    by_fungicide %>% filter(fungicide == "noF") %>%
      mutate(group1 = "Rhizosphere", group2 = "Bulk soil",
             xmin = 1.2, xmax = 2.2, y.position = max_y * 1.10)
  )
}

# Boxplot: niche on x-axis, fill by niche_fungicide, significance brackets
plot_alpha_combined <- function(data, y_var, y_lab, brackets) {
  ggplot(data, aes(x = niche, y = .data[[y_var]], fill = niche_fungicide)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.6,
                 position = position_dodge(0.8)) +
    geom_jitter(aes(group = niche_fungicide),
                position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8),
                alpha = 0.8, color = "black") +
    geom_bracket(data = brackets,
                 aes(xmin = xmin, xmax = xmax,
                     y.position = y.position,
                     label = p.adj.signif),
                 inherit.aes = FALSE,
                 step.increase = 0) +
    scale_fill_manual(values = fill_colours) +
    labs(x = NULL, y = y_lab, fill = NULL) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "right",
      plot.margin  = margin(t = 30, r = 10, b = 10, l = 10),
      panel.grid   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
    ) +
    coord_cartesian(clip = "off")
}

# ---- 1. Load data and subset samples -----------------------------------------
broadbalk5 <- readRDS(input_file)
broadbalk5   # check

sub_bac_rz <- subset_samples(
  broadbalk5,
  niche == "rhizosphere" & section %in% c("1", "6") & plot %in% c("9", "10")
)

sub_bac_bs <- subset_samples(
  broadbalk5,
  niche == "bulk_soil" & section %in% c("1", "6") & plot %in% c("9", "10")
)

sub_bac_rz  # check
sub_bac_bs  # check

# ---- 2. Merge and rarefy together --------------------------------------------
sub_bac_all <- merge_phyloseq(sub_bac_rz, sub_bac_bs)

min_lib_bac_all <- min(sample_sums(sub_bac_all))
min_lib_bac_all                      # 18,319

rar_bac_all <- rarefy_even_depth(sub_bac_all, sample.size = min_lib_bac_all,
                                 rngseed = seed, replace = TRUE)

sum(otu_table(sub_bac_all))          # 2,693,174 reads before rarefaction
sum(otu_table(rar_bac_all))          # 586,208 reads after rarefaction

# ---- 3. Alpha diversity ------------------------------------------------------
alpha_merged_bac_all <- compute_alpha(rar_bac_all)

# Make compartment a factor to control plot order
alpha_merged_bac_all$niche <- factor(
  alpha_merged_bac_all$niche,
  levels = c("rhizosphere", "bulk_soil"),
  labels = c("Rhizosphere", "Bulk soil")
)

# Export table
write.table(alpha_merged_bac_all, file = "alpha_diversity_table_bac_all.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 4. Statistics (Wilcoxon, Benjamini-Hochberg adjusted) -------------------

# F vs noF within each compartment
wilcox_shannon_by_niche_bac <- alpha_merged_bac_all %>%
  group_by(niche) %>%
  wilcox_test(diversity_shannon ~ fungicide) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

wilcox_chao1_by_niche_bac <- alpha_merged_bac_all %>%
  group_by(niche) %>%
  wilcox_test(chao1 ~ fungicide) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

# Rhizosphere vs bulk soil within each fungicide treatment
wilcox_shannon_by_fungicide_bac <- alpha_merged_bac_all %>%
  group_by(fungicide) %>%
  wilcox_test(diversity_shannon ~ niche) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

wilcox_chao1_by_fungicide_bac <- alpha_merged_bac_all %>%
  group_by(fungicide) %>%
  wilcox_test(chao1 ~ niche) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

# Check results
wilcox_shannon_by_niche_bac
wilcox_chao1_by_niche_bac
wilcox_shannon_by_fungicide_bac
wilcox_chao1_by_fungicide_bac

# ---- 5. Figure ---------------------------------------------------------------

# Significance brackets
stat_shannon_bac <- make_brackets(
  wilcox_shannon_by_niche_bac, wilcox_shannon_by_fungicide_bac,
  max_y = max(alpha_merged_bac_all$diversity_shannon, na.rm = TRUE)
)
stat_chao1_bac <- make_brackets(
  wilcox_chao1_by_niche_bac, wilcox_chao1_by_fungicide_bac,
  max_y = max(alpha_merged_bac_all$chao1, na.rm = TRUE)
)

# Panels
fig_shannon_bac <- plot_alpha_combined(alpha_merged_bac_all, "diversity_shannon",
                                       "Shannon diversity", stat_shannon_bac)
fig_chao1_bac   <- plot_alpha_combined(alpha_merged_bac_all, "chao1",
                                       "Chao1", stat_chao1_bac)

# Combine and save
figure_alpha_bac <- wrap_plots(fig_shannon_bac, fig_chao1_bac, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = list(c("C", "D")))

print(figure_alpha_bac)
ggsave("bacterial_alpha_diversity.svg", plot = figure_alpha_bac,
       width = 7, height = 10, dpi = 300)

# this figure will be used later for Figure 1.

###############################################################################
# Alpha diversity analysis - Broadbalk fungal (ITS) data
# Rhizosphere and bulk soil, with and without fungicide
#
# Input:  broadbalk_its2.rds (phyloseq object created in Phyloseq.R)
# Output: alpha_diversity_table_fun_all.txt, fungal_alpha_diversity.svg
#
# Steps:
#   1. Subset samples (rhizosphere and bulk soil, sections 1 and 6, plots 9 and 10)
#   2. Rarefy both compartments together to the same depth
#   3. Compute alpha diversity (Shannon, Chao1)
#   4. Wilcoxon tests (BH-adjusted) and final figure
###############################################################################

# ---- Libraries ---------------------------------------------------------------
library(phyloseq)
library(microbiome)
library(dplyr)
library(ggplot2)
library(ggpubr)      # geom_bracket()
library(rstatix)     # wilcox_test(), adjust_pvalue(), add_significance()
library(patchwork)

# ---- Settings ----------------------------------------------------------------
# Set your working directory to the folder containing the input file
# setwd("path/to/folder")

input_file <- "broadbalk_its2.rds"   # e.g. "data/broadbalk_its2.rds" if stored in a data folder
seed       <- 22285                  # seed used for rarefaction (reproducibility)

# Colours for the figure (match the niche_fungicide levels)
fill_colours <- c(
  "rhizosphere_F"   = "darkgreen",
  "rhizosphere_noF" = "lightgreen",
  "bulk_soil_F"     = "brown",
  "bulk_soil_noF"   = "sandybrown"
)

# ---- Helper functions --------------------------------------------------------

# Compute alpha diversity indices and merge with sample metadata
compute_alpha <- function(ps) {
  alpha_df <- microbiome::alpha(ps, index = "all")
  alpha_df$sam_name <- rownames(alpha_df)
  alpha_df <- alpha_df[, !duplicated(colnames(alpha_df))]

  meta_df <- data.frame(sample_data(ps))
  meta_df$sam_name <- rownames(meta_df)

  merge(alpha_df, meta_df, by = "sam_name") %>%
    mutate(
      ranked_shannon = rank(diversity_shannon),
      ranked_chao1   = rank(chao1)
    )
}

# Build p-value bracket table for the figure
make_brackets <- function(by_niche, by_fungicide, max_y) {
  bind_rows(
    # F vs noF within rhizosphere
    by_niche %>% filter(niche == "Rhizosphere") %>%
      mutate(group1 = "F", group2 = "noF",
             xmin = 0.8, xmax = 1.2, y.position = max_y * 1.02),
    # F vs noF within bulk soil
    by_niche %>% filter(niche == "Bulk soil") %>%
      mutate(group1 = "F", group2 = "noF",
             xmin = 1.8, xmax = 2.2, y.position = max_y * 1.02),
    # Rhizosphere vs bulk soil, F
    by_fungicide %>% filter(fungicide == "F") %>%
      mutate(group1 = "Rhizosphere", group2 = "Bulk soil",
             xmin = 0.8, xmax = 1.8, y.position = max_y * 1.06),
    # Rhizosphere vs bulk soil, noF
    by_fungicide %>% filter(fungicide == "noF") %>%
      mutate(group1 = "Rhizosphere", group2 = "Bulk soil",
             xmin = 1.2, xmax = 2.2, y.position = max_y * 1.10)
  )
}

# Boxplot: niche on x-axis, fill by niche_fungicide, significance brackets
plot_alpha_combined <- function(data, y_var, y_lab, brackets) {
  ggplot(data, aes(x = niche, y = .data[[y_var]], fill = niche_fungicide)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.6,
                 position = position_dodge(0.8)) +
    geom_jitter(aes(group = niche_fungicide),
                position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8),
                alpha = 0.8, color = "black") +
    geom_bracket(data = brackets,
                 aes(xmin = xmin, xmax = xmax,
                     y.position = y.position,
                     label = p.adj.signif),
                 inherit.aes = FALSE,
                 step.increase = 0) +
    scale_fill_manual(values = fill_colours) +
    labs(x = NULL, y = y_lab, fill = NULL) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "right",
      plot.margin  = margin(t = 30, r = 10, b = 10, l = 10),
      panel.grid   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
    ) +
    coord_cartesian(clip = "off")
}

# ---- 1. Load data and subset samples -----------------------------------------
broadbalk_its2 <- readRDS(input_file)
broadbalk_its2   # check

sub_fun_rz <- subset_samples(
  broadbalk_its2,
  niche == "rhizosphere" & section %in% c("1", "6") & plot %in% c("9", "10")
)

sub_fun_bs <- subset_samples(
  broadbalk_its2,
  niche == "bulk_soil" & section %in% c("1", "6") & plot %in% c("9", "10")
)

sub_fun_rz  # check
sub_fun_bs  # check

# ---- 2. Merge and rarefy together --------------------------------------------
sub_fun_all <- merge_phyloseq(sub_fun_rz, sub_fun_bs)

min_lib_fun_all <- min(sample_sums(sub_fun_all))
min_lib_fun_all                      # 53,887

rar_fun_all <- rarefy_even_depth(sub_fun_all, sample.size = min_lib_fun_all,
                                 rngseed = seed, replace = TRUE)

sum(otu_table(sub_fun_all))          # 2,366,158 reads before rarefaction
sum(otu_table(rar_fun_all))          # 1,724,384 reads after rarefaction

# ---- 3. Alpha diversity ------------------------------------------------------
alpha_merged_fun_all <- compute_alpha(rar_fun_all)

# Make compartment a factor to control plot order
alpha_merged_fun_all$niche <- factor(
  alpha_merged_fun_all$niche,
  levels = c("rhizosphere", "bulk_soil"),
  labels = c("Rhizosphere", "Bulk soil")
)

# Export table
write.table(alpha_merged_fun_all, file = "alpha_diversity_table_fun_all.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 4. Statistics (Wilcoxon, Benjamini-Hochberg adjusted) -------------------

# F vs noF within each compartment
wilcox_shannon_by_niche_fun <- alpha_merged_fun_all %>%
  group_by(niche) %>%
  wilcox_test(diversity_shannon ~ fungicide) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

wilcox_chao1_by_niche_fun <- alpha_merged_fun_all %>%
  group_by(niche) %>%
  wilcox_test(chao1 ~ fungicide) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

# Rhizosphere vs bulk soil within each fungicide treatment
wilcox_shannon_by_fungicide_fun <- alpha_merged_fun_all %>%
  group_by(fungicide) %>%
  wilcox_test(diversity_shannon ~ niche) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

wilcox_chao1_by_fungicide_fun <- alpha_merged_fun_all %>%
  group_by(fungicide) %>%
  wilcox_test(chao1 ~ niche) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

# Check results
wilcox_shannon_by_niche_fun
wilcox_chao1_by_niche_fun
wilcox_shannon_by_fungicide_fun
wilcox_chao1_by_fungicide_fun

# ---- 5. Figure ---------------------------------------------------------------

# Significance brackets
stat_shannon_fun <- make_brackets(
  wilcox_shannon_by_niche_fun, wilcox_shannon_by_fungicide_fun,
  max_y = max(alpha_merged_fun_all$diversity_shannon, na.rm = TRUE)
)
stat_chao1_fun <- make_brackets(
  wilcox_chao1_by_niche_fun, wilcox_chao1_by_fungicide_fun,
  max_y = max(alpha_merged_fun_all$chao1, na.rm = TRUE)
)

# Panels
fig_shannon_fun <- plot_alpha_combined(alpha_merged_fun_all, "diversity_shannon",
                                       "Shannon diversity", stat_shannon_fun)
fig_chao1_fun   <- plot_alpha_combined(alpha_merged_fun_all, "chao1",
                                       "Chao1", stat_chao1_fun)

# Combine and save
figure_alpha_fun <- wrap_plots(fig_shannon_fun, fig_chao1_fun, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = list(c("E", "F")))

print(figure_alpha_fun)
ggsave("fungal_alpha_diversity.svg", plot = figure_alpha_fun,
       width = 7, height = 10, dpi = 300)

# this figure will be used later for Figure 1.
