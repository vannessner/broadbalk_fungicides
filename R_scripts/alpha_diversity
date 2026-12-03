</> Markdown

# Alpha Diversity

###############################################################################
# Alpha diversity analysis - Broadbalk bacterial (16S) data
# Rhizosphere and bulk soil, with and without fungicide
#
# Input:  broadbalk5.rds (phyloseq object created in Phyloseq.R)
# Output: alpha diversity tables (.txt) and figures (.png / .svg)
#
# Structure:
#   Part 1  Separate analyses per compartment (rhizosphere, bulk soil)
#   Part 2  Combined analysis (used for the paper figure, allows direct
#           comparison between compartments in the same plot)
#   Part 3  Figures
###############################################################################

# ---- Libraries ---------------------------------------------------------------
library(phyloseq)
library(microbiome)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(rstatix)     # wilcox_test(), adjust_pvalue(), add_significance()
library(patchwork)

# ---- Settings ----------------------------------------------------------------
# Set your working directory (or open the project from the repo root)
# setwd("path/to/alpha_diversity")

input_file <- "broadbalk5.rds"
seed       <- 72327   # seed recorded for the combined rarefaction (reproducibility)

# Colours for the combined figure (match the niche_fungicide levels)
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

# Boxplot of F vs noF (optionally faceted by compartment) with Wilcoxon p-value
plot_alpha_fungicide <- function(data, y_var, y_lab, label_mult, facet = FALSE) {
  p <- ggplot(data, aes(x = fungicide, y = .data[[y_var]], fill = fungicide)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4) +
    geom_jitter(width = 0.15, alpha = 0.8, color = "black") +
    stat_compare_means(method = "wilcox.test",
                       label = "p.format",
                       label.x = 1.3,
                       label.y = max(data[[y_var]], na.rm = TRUE) * label_mult) +
    scale_fill_manual(values = c("F" = "darkgreen", "noF" = "lightgreen")) +
    labs(x = NULL, y = y_lab) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "none",
      plot.margin  = margin(t = 30, r = 10, b = 10, l = 10),
      panel.grid   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
      strip.text   = element_text(face = "bold", size = 13)
    ) +
    coord_cartesian(clip = "off")

  if (facet) p <- p + facet_wrap(~ niche)
  p
}

# Build p-value bracket table for the combined figure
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

# Combined figure: niche on x-axis, fill by niche_fungicide, significance brackets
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

# ---- Load data ---------------------------------------------------------------
broadbalk5 <- readRDS(input_file)

###############################################################################
# PART 1: SEPARATE ANALYSES PER COMPARTMENT
###############################################################################

# 1a. Subset samples (sections 1 and 6, plots 9 and 10) ------------------------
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

# 1b. Rarefy each compartment separately ---------------------------------------
min_lib_bac_rz <- min(sample_sums(sub_bac_rz))
rar_bac_rz <- rarefy_even_depth(sub_bac_rz, sample.size = min_lib_bac_rz,
                                rngseed = seed, replace = TRUE)

min_lib_bac_bs <- min(sample_sums(sub_bac_bs))
rar_bac_bs <- rarefy_even_depth(sub_bac_bs, sample.size = min_lib_bac_bs,
                                rngseed = seed, replace = TRUE)

# Check read counts before and after rarefaction
min_lib_bac_rz; sum(otu_table(sub_bac_rz)); sum(otu_table(rar_bac_rz))
min_lib_bac_bs; sum(otu_table(sub_bac_bs)); sum(otu_table(rar_bac_bs))

# 1c. Alpha diversity ----------------------------------------------------------
alpha_merged_bac_rz <- compute_alpha(rar_bac_rz)
alpha_merged_bac_bs <- compute_alpha(rar_bac_bs)

# 1d. Export tables ------------------------------------------------------------
write.table(alpha_merged_bac_rz, file = "alpha_diversity_table_bac_rz.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(alpha_merged_bac_bs, file = "alpha_diversity_table_bac_bs.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

# 1e. Wilcoxon tests (F vs noF) ------------------------------------------------
wilcox.test(diversity_shannon ~ fungicide, data = alpha_merged_bac_rz)  # rhizosphere
wilcox.test(chao1             ~ fungicide, data = alpha_merged_bac_rz)
wilcox.test(diversity_shannon ~ fungicide, data = alpha_merged_bac_bs)  # bulk soil
wilcox.test(chao1             ~ fungicide, data = alpha_merged_bac_bs)

###############################################################################
# PART 2: COMBINED ANALYSIS (USED FOR THE FIGURE)
###############################################################################

# 2a. Merge and rarefy together ------------------------------------------------
sub_bac_all <- merge_phyloseq(sub_bac_rz, sub_bac_bs)

min_lib_bac_all <- min(sample_sums(sub_bac_all))
min_lib_bac_all                      # 18,319

rar_bac_all <- rarefy_even_depth(sub_bac_all, sample.size = min_lib_bac_all,
                                 rngseed = seed, replace = TRUE)

sum(otu_table(sub_bac_all))          # 2,693,174 reads before rarefaction
sum(otu_table(rar_bac_all))          # 586,208 reads after rarefaction

# 2b. Alpha diversity ----------------------------------------------------------
alpha_merged_bac_all <- compute_alpha(rar_bac_all)

# Make compartment a factor to control plot order
alpha_merged_bac_all$niche <- factor(
  alpha_merged_bac_all$niche,
  levels = c("rhizosphere", "bulk_soil"),
  labels = c("Rhizosphere", "Bulk soil")
)

# 2c. Export table -------------------------------------------------------------
write.table(alpha_merged_bac_all, file = "alpha_diversity_table_bac_all.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

# 2d. Wilcoxon tests (F vs noF within each compartment) ------------------------
for (n in c("Rhizosphere", "Bulk soil")) {
  dat <- alpha_merged_bac_all[alpha_merged_bac_all$niche == n, ]
  cat("\n---", n, "---\n")
  print(wilcox.test(diversity_shannon ~ fungicide, data = dat))
  print(wilcox.test(chao1 ~ fungicide, data = dat))
}

###############################################################################
# PART 3: FIGURES
###############################################################################

# 3a. Rhizosphere only ---------------------------------------------------------
bac_rz_shannon <- plot_alpha_fungicide(alpha_merged_bac_rz, "diversity_shannon",
                                       "Shannon diversity", label_mult = 1.005)
bac_rz_chao1   <- plot_alpha_fungicide(alpha_merged_bac_rz, "chao1",
                                       "Chao1", label_mult = 1.12)

print(bac_rz_shannon)
print(bac_rz_chao1)

ggsave("bac_rz_shannon.png", plot = bac_rz_shannon, width = 6, height = 4, dpi = 300)
ggsave("bac_rz_chao1.png",   plot = bac_rz_chao1,   width = 6, height = 4, dpi = 300)
ggsave("bac_rz_chao1.svg",   plot = bac_rz_chao1,   width = 3.5, height = 5, bg = "white")

# 3b. Both compartments, faceted -----------------------------------------------
fig1_shannon_bac <- plot_alpha_fungicide(alpha_merged_bac_all, "diversity_shannon",
                                         "Shannon diversity", label_mult = 1.005,
                                         facet = TRUE)
fig1_chao1_bac   <- plot_alpha_fungicide(alpha_merged_bac_all, "chao1",
                                         "Chao1", label_mult = 1.12, facet = TRUE)

figure1_bac <- fig1_shannon_bac / fig1_chao1_bac +
  plot_annotation(tag_levels = "A")

print(figure1_bac)
ggsave("figure1_alpha_diversity_bac.png", plot = figure1_bac, width = 8, height = 10, dpi = 300)
ggsave("figure1_alpha_diversity_bac.svg", plot = figure1_bac, width = 8, height = 10)

# 3c. Combined figure with significance brackets (paper figure) ----------------

# Statistics (Benjamini-Hochberg adjusted)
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

# Brackets
stat_shannon_bac <- make_brackets(
  wilcox_shannon_by_niche_bac, wilcox_shannon_by_fungicide_bac,
  max_y = max(alpha_merged_bac_all$diversity_shannon, na.rm = TRUE)
)
stat_chao1_bac <- make_brackets(
  wilcox_chao1_by_niche_bac, wilcox_chao1_by_fungicide_bac,
  max_y = max(alpha_merged_bac_all$chao1, na.rm = TRUE)
)

# Plots
fig_shannon_bac <- plot_alpha_combined(alpha_merged_bac_all, "diversity_shannon",
                                       "Shannon diversity", stat_shannon_bac)
fig_chao1_bac   <- plot_alpha_combined(alpha_merged_bac_all, "chao1",
                                       "Chao1", stat_chao1_bac)

# Combine and save
figure_alpha_bac <- wrap_plots(fig_shannon_bac, fig_chao1_bac, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = list(c("B", "C"))) &
  theme(legend.position = "right")

print(figure_alpha_bac)
ggsave("bacterial_alpha_diversity.svg", plot = figure_alpha_bac,
       width = 7, height = 10, dpi = 300)
