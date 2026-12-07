# Broadbalk soil microbiome: diversity analyses

R code used in the study *[paper title]* ([citation / DOI]). It analyses 16S rRNA (bacteria) and ITS (fungi) amplicon data from the Broadbalk experiment, comparing rhizosphere and bulk soil with and without fungicide.

## Contents

### Scripts

Run the scripts in this order. Each depends on objects or files created by the one before.

| Script | What it does | Main outputs |
|---|---|---|
| `beta_diversity.R` | Builds the phyloseq objects, filters taxa, normalises counts, then runs Bray-Curtis PCoA, PERMANOVA and dispersion tests | `.rds` files (below), PCoA plots |
| `alpha_diversity.R` | Calculates alpha diversity from the filtered, un-normalised objects and plots the results | `figure_alpha_bac`, `figure_alpha_fun` |
| `figure1_broadbalk.R` | Combines the beta and alpha diversity plots into Figure 1 | `beta_alpha_div_combined.svg`, `legendp1.svg`, `legendp2.svg` |

`figure1_broadbalk.R` uses plot objects held in the R session, so run the first two scripts in the same session (or `source()` them) before running it.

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

Use the raw-count objects (`broadbalk5`, `broadbalk_its2`, `sub1_*`) for alpha diversity and abundance-based analyses. Use the VST objects (`deseq_*`) only for beta diversity, as the transformation changes the count scale.

Example:

```r
library(phyloseq)
bac <- readRDS("broadbalk5.rds")
fun <- readRDS("broadbalk_its2.rds")
```

## Requirements

- R version [x.x.x]
- R packages: `phyloseq`, `DESeq2`, `vegan`, `rncl`, `ggplot2`, `ggpubr`, `patchwork`, `cowplot`, `svglite`

## Input data

The scripts expect the following files in the input folder (set `input_dir` in `beta_diversity.R`):

- Bacteria: `asv_table_new_bac.txt`, `modified_taxonomy_bac.txt`, `metadata_bac.txt`, `tree_bac.nwk`
- Fungi: `otu_table2_new_fun.txt`, `modified_taxonomy_fun.txt`, `ITS_metadata.txt`, `tree_fun.nwk`

Raw sequence data are available at [repository / accession number].

## Citation

[Authors (year). Title. Journal. DOI]

## Contact

Vanessa Nessner, [email]
