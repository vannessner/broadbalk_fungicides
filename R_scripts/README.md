# Broadbalk soil microbiome: diversity analyses

R code used in the study *Fungicide use has non-target effects on soil microbial communities and networks in the Broadbalk long-term winter wheat experiment* (Kavamura et al., 2026, *Applied Soil Ecology*). It analyses 16S rRNA (bacteria) and ITS (fungi) amplicon data from the Broadbalk experiment, comparing rhizosphere and bulk soil with and without fungicide.

## Contents

### Repository structure

```
R_scripts/                  R code (run in the order below)
bioinformatics_processing/  [describe: e.g. sequence processing steps up to the ASV/OTU tables]
data/                       Input files and phyloseq objects (.rds)
```

### Scripts

Run the scripts in this order. Each depends on objects or files created by the one before.

| Script | What it does | Main outputs |
|---|---|---|
| `beta_diversity.R` | Builds the phyloseq objects, filters taxa, normalises counts, then runs Bray-Curtis PCoA, PERMANOVA and dispersion tests | `.rds` files (below), PCoA plots |
| `alpha_diversity.R` | Calculates alpha diversity from the filtered, un-normalised objects and plots the results | `figure_alpha_bac`, `figure_alpha_fun` |
| `taxa_barplots.R` | Relative abundance bar plots of the most abundant phyla | `bac_taxa_plot`, `fun_taxa_plot` (Figure 2A, B) |
| `deseq2_differential_abundance.R` | DESeq2 comparison of fungicide vs no fungicide in rhizosphere and bulk soil, with volcano plots | Result tables (`.csv`), volcano plots (Figure 2C-F) |
| `clamtest.R` | CLAM test: classifies ASVs as specialists for fungicide or no fungicide, generalists or too rare, in rhizosphere and bulk soil | `CLAMtest_combined.svg` (Figure 4) |
| `Figure1.R` | Combines the beta and alpha diversity plots into Figure 1 | `beta_alpha_div_combined.svg`, `legendp1.svg`, `legendp2.svg` |
| `Figure2.R` | Combines the bar plots and volcano plots into Figure 2 | `Figure2.svg` |

`Figure1.R` and `Figure2.R` use plot objects held in the R session, so run the scripts they depend on in the same session (or `source()` them) first: `beta_diversity.R` and `alpha_diversity.R` for Figure 1, `taxa_barplots.R` and `deseq2_differential_abundance.R` for Figure 2.

### R data objects (`.rds`)

These are [phyloseq](https://joey711.github.io/phyloseq/) objects saved with `saveRDS()`. Load them with `readRDS()` to skip the processing steps in `beta_diversity.R`.

| File | Contents | When to use it |
|---|---|---|
| `broadbalk5.rds` | Bacteria (16S), all samples. Unclassified taxa (no phylum), archaea, chloroplasts and mitochondria removed. Raw counts. | Starting point for any new bacterial analysis, and for alpha diversity |
| `broadbalk_its2.rds` | Fungi (ITS), all samples. Taxa unclassified at phylum level removed. Raw counts. | Starting point for any new fungal analysis, and for alpha diversity |
| `sub1_s1_s6_broadbalk.rds` | Bacteria subset: sections 1 and 6, plots 9 and 10 (inorganic N). Raw counts. | Analyses restricted to the study samples |
| `sub1_s1_s6_broadbalk_its.rds` | Fungi subset: sections 1 and 6, plots 9 and 10. Raw counts. | As above, for fungi |
| `deseq_sub1_s1_s6_bb.rds` | Bacteria subset after DESeq2 variance-stabilising transformation (VST). | Beta diversity (ordination, PERMANOVA) |
| `deseq_sub1_s1_s6_bb_its.rds` | Fungi subset after VST. | Beta diversity for fungi |

Only `broadbalk5.rds` and `broadbalk_its2.rds` are provided in `data/`. The `sub1_*` and `deseq_*` files are created when you run `beta_diversity.R`.

Use the raw-count objects (`broadbalk5`, `broadbalk_its2`, `sub1_*`) for alpha diversity and abundance-based analyses. Use the VST objects (`deseq_*`) only for beta diversity, as the transformation changes the count scale.

Example:

```r
library(phyloseq)
bac <- readRDS("broadbalk5.rds")
fun <- readRDS("broadbalk_its2.rds")
```

## Requirements

- R version [x.x.x]
- R packages: `phyloseq`, `DESeq2`, `vegan`, `rncl`, `ggplot2`, `purrr`, `ggpubr`, `ggrepel`, `dplyr`, `scico`, `patchwork`, `cowplot`, `svglite`

## Input data

The input files are stored in the `data/` folder of this repository:

- Bacteria: `asv_table_new_bac.txt`, `modified_taxonomy_bac.txt`, `metadata_bac.txt`, `tree_bac.nwk`
- Fungi: `otu_table2_new_fun.txt`, `modified_taxonomy_fun.txt`, `ITS_metadata.txt`, `tree_fun.nwk`
- Phyloseq objects (`.rds`): see the table above

**To reproduce the study results**, set the repository's root folder as your R working directory (for example, open the repository as an RStudio project, or use `setwd()`), then run the scripts from there:

```r
source("R_scripts/beta_diversity.R")
source("R_scripts/alpha_diversity.R")
source("R_scripts/Figure1.R")
source("R_scripts/clamtest.R")
source("R_scripts/taxa_barplots.R")
source("R_scripts/deseq2_differential_abundance.R")
source("R_scripts/Figure2.R")
```

The scripts point to `data/` by default, so no path changes are needed. If your working directory is `R_scripts/` instead, use `../data`.

**To analyse your own data**, edit the path settings at the top of each script to point to your own folder:

- `beta_diversity.R`: set `input_dir` (your input files) and `output_dir` (where results are written)
- `alpha_diversity.R`: set `input_file` (path to your `.rds` file)

Your files need the same format and column names as those in `data/` (for example `niche`, `fungicide`, `section` and `plot` in the metadata).

Raw sequence data are available at [repository / accession number].

## Citation

Kavamura et al. (2026). Fungicide use has non-target effects on soil microbial communities and networks in the Broadbalk long-term winter wheat experiment. *Applied Soil Ecology*.

## Contact

Vanessa Nessner Kavamura, [vanessa.nessner-kavamura-noguchi@rothamsted.ac.uk](mailto:vanessa.nessner-kavamura-noguchi@rothamsted.ac.uk)
