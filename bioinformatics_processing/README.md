# broadbalk_fungicides
Using the Broadbalk Long-Term Experiment at Rothamsted Research (UK), microbial communities from fungicide-treated and fungicide-free plots were characterised in the wheat rhizosphere and bulk soil using amplicon sequencing.

# Code for Bioinformatic Processing of Amplicon Sequence Data

## 1. Processing of 16S rRNA gene dataset from raw data

### Import fastq files in Qiime2 as single-end using the "clean"data" provided by NOVOGENE

```bash
qiime tools import \
  --type   SampleData[SequencesWithQuality] \
  --input-path renamed \
  --input-format CasavaOneEightSingleLanePerSampleDirFmt \
  --output-path demux-single-end.qza
```

### Visualize and verify sequence quality, Open qzv file on Qiime2View online

```bash
qiime demux summarize \
  --i-data demux-single-end.qza \
  --o-visualization demux-single-end.qzv
```

### Denoise with DADA2

Trim and truncation values were chosen after inspecting the quality plots in `demux-single-end.qzv`.

```bash
qiime dada2 denoise-single \
  --i-demultiplexed-seqs demux-single-end.qza \
  --p-trunc-len 0 \
  --p-trim-left 2 \
  --o-representative-sequences rep-seqs.qza \
  --o-table table.qza \
  --o-denoising-stats stats.qza \
  --p-n-threads 30 \
  --verbose
```

### Visualize the DADA2 outputs (sequences, feature table and denoising stats)

```bash
qiime feature-table tabulate-seqs \
  --i-data rep-seqs.qza \
  --o-visualization rep-seqs.qzv

qiime feature-table summarize \
  --i-table table.qza \
  --o-visualization table.qzv \
  --m-sample-metadata-file metadata.txt

qiime metadata tabulate \
  --m-input-file stats.qza \
  --o-visualization stats.qzv
```

### Assign taxonomy (SILVA 138, vsearch consensus classifier)

```bash
qiime feature-classifier classify-consensus-vsearch \
  --i-query rep-seqs.qza \
  --i-reference-reads Silva_138_Prokaryota_modified_ASVs.qza \
  --i-reference-taxonomy Silva_138_Prokaryota_modified_taxonomy.qza \
  --o-classification taxonomy.qza \
  --o-search-results search.qza \
  --p-threads 30 \
  --verbose
```

### Visualize taxonomy as bar plots

```bash
qiime taxa barplot \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file metadata.txt \
  --o-visualization taxa-bar-plots.qzv
```

### Generate a phylogenetic tree

```bash
qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences rep-seqs.qza \
  --o-alignment aligned-rep-seqs.qza \
  --o-masked-alignment masked-aligned-rep-seqs.qza \
  --o-tree unrooted-tree.qza \
  --o-rooted-tree rooted-tree.qza \
  --p-n-threads 30 \
  --verbose
```

### Export files for analysis in phyloseq (R)

```bash
# Taxonomy table
qiime tools export \
  --input-path taxonomy.qza \
  --output-path phyloseq

# Rooted phylogenetic tree
qiime tools export \
  --input-path rooted-tree.qza \
  --output-path phyloseq

# ASV abundance table (filtered table)
qiime tools export \
  --input-path table.qza \
  --output-path phyloseq

# Convert biom to tsv
biom convert \
  -i phyloseq/feature-table.biom \
  -o phyloseq/otu_table.txt \
  --to-tsv
```

> **Note:** before importing into R, edit `otu_table.txt` to remove the top line and rename `#OTU ID` to `ASV`. Make the same change in the taxonomy table so the IDs match.
>
> ## 2. Processing of ITS dataset from raw data

### Import fastq files in Qiime2 as single-end using the "clean"data" provided by NOVOGENE

```bash
qiime tools import \
  --type   SampleData[SequencesWithQuality] \
  --input-path renamed \
  --input-format CasavaOneEightSingleLanePerSampleDirFmt \
  --output-path demux-single-end.qza
```

### Visualize and verify sequence quality. Open qzv file on Qiime2View online

```bash
qiime demux summarize \
  --i-data ITS-demux-single-end.qza \
  --o-visualization ITS-demux-single-end.qzv
```

### Denoise with DADA2 (paired-end)

Trim and truncation values should be chosen after inspecting the quality plots in `ITS-demux-single-end.qzv`. 

```bash
qiime dada2 denoise-single \
  --i-demultiplexed-seqs demux-single-end.qza \
  --p-trunc-len 0 \
  --p-trim-left 2 \
  --o-representative-sequences rep-seqs.qza \
  --o-table table.qza \
  --o-denoising-stats stats.qza \
  --p-n-threads 30 \
  --verbose
```

### Visualize the DADA2 outputs (sequences, feature table and denoising stats)

```bash
qiime feature-table tabulate-seqs \
  --i-data ITS-rep-seqs.qza \
  --o-visualization ITS-rep-seqs.qzv

qiime feature-table summarize \
  --i-table ITS-table.qza \
  --o-visualization ITS-table.qzv \
  --m-sample-metadata-file metadata.txt

qiime metadata tabulate \
  --m-input-file ITS-stats.qza \
  --o-visualization ITS-stats.qzv
```

### Assign taxonomy (UNITE, vsearch consensus classifier)

```bash
qiime feature-classifier classify-consensus-vsearch \
  --i-query ITS-rep-seqs.qza \
  --i-reference-reads dynamic_all_fasta_02.02.2019.qza \
  --i-reference-taxonomy dynamic_all_tax_02.02.2019.qza \
  --o-classification ITS-taxonomy.qza \
  --o-search-results ITS-search.qza \
  --p-threads 30 \
  --verbose
```

### Visualize taxonomy as bar plots

```bash
qiime taxa barplot \
  --i-table ITS-table.qza \
  --i-taxonomy ITS-taxonomy.qza \
  --m-metadata-file metadata.txt \
  --o-visualization ITS-taxa-bar-plots.qzv
```

### Generate a phylogenetic tree

```bash
qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences ITS-rep-seqs.qza \
  --o-alignment ITS-aligned-rep-seqs.qza \
  --o-masked-alignment ITS-masked-aligned-rep-seqs.qza \
  --o-tree ITS-unrooted-tree.qza \
  --o-rooted-tree ITS-rooted-tree.qza \
  --p-n-threads 30 \
  --verbose
```

### Export files for analysis in phyloseq (R)

```bash
# Taxonomy table
qiime tools export \
  --input-path ITS-taxonomy.qza \
  --output-path phyloseq_ITS

# Rooted phylogenetic tree
qiime tools export \
  --input-path ITS-rooted-tree.qza \
  --output-path phyloseq_ITS

# ASV abundance table (filtered table)
qiime tools export \
  --input-path ITS-table.qza \
  --output-path phyloseq_ITS

# Convert biom to tsv
biom convert \
  -i phyloseq_ITS/feature-table.biom \
  -o phyloseq_ITS/otu_table.txt \
  --to-tsv
```

> **Note:** before importing into R, edit `otu_table.txt` to remove the top line and rename `#OTU ID` to `ASV`. Make the same change in the taxonomy table so the IDs match.
