# Temporal Dynamics of Bacterial Communities in Two Co-located Residential Sink P-traps

This repository contains the code and analytical workflows for the manuscript:

**"Temporal dynamics of bacterial communities in two co-located residential sink P-traps: a longitudinal case study"** (in revision, *Microbiology Spectrum*)

## Overview

This study investigates the microbial communities in paired residential sink P-traps over a 60-day period, examining temporal stability, diversity patterns, and differential abundance of bacterial taxa.

## Repository Structure

```
.
├── 01_preprocessing/          # Data preprocessing and quality control
├── 02_diversity_analysis/     # Alpha and beta diversity analyses
├── 03_differential_abundance/ # ALDEx2 differential abundance analysis
├── 04_temporal_stability/     # Original temporal stability analysis (superseded by 05_revision)
├── 05_revision/               # Revised analyses for the Microbiology Spectrum revision (Dec 2026)
└── figures/                   # Code for generating publication figures
```

## Data Processing Pipeline

### 1. Preprocessing (Credit: Jorden Rabasco)
- DADA2 amplicon sequence variant (ASV) calling
- Quality filtering and denoising
- Chimera removal
- Taxonomic assignment
- Contamination removal (decontam)
- Rarefaction to 14,700 reads per sample

### 2. Diversity Analysis
- Alpha diversity (Chao1, Shannon indices)
- Beta diversity (Aitchison distance, Bray-Curtis dissimilarity)
- PERMANOVA tests for community composition differences
- Temporal dynamics visualization

### 3. Differential Abundance Analysis
- ALDEx2 analysis with IQLR normalization
- Effect size calculations
- Phenotypic annotation of differentially abundant taxa

### 4. Temporal Stability Analysis
- Coefficient of variation (CV) calculations
- Mean squared successive difference (MSSD)
- Autocorrelation function (ACF) analysis
- Generalized Additive Models (GAMs)
- ARIMA predictive modeling
- Cross-validation for predictive accuracy

## Revision Analyses (`05_revision/`, December 2026)

These scripts produce the results reported in the revised manuscript. They replace the stability metrics in `04_temporal_stability/`, which measured change as dissimilarity from a single day-1 sample. Sink A's day-1 sample was atypical of its later community, so that baseline compressed Sink A's variability metrics. The revised analysis uses the mean of all week-1 samples as the reference, adds baseline-free measures (consecutive-day turnover, distance to centroid, time-decay Mantel test), and checks sensitivity to missing days. It also corrects the GAM in the original analysis, which included the baseline sample compared with itself.

| Script | Output (in `output/revision/`) |
|---|---|
| `01_revision_analyses.R` | Weekly alpha diversity with Dunn's tests; stability components; stationarity and missing-day checks; Fig. S3 (genera over time) |
| `02_baseline_sensitivity.R` | Sensitivity of CV and MSSD to the choice of baseline sample |
| `03_baseline_free_checks.R` | Week-1-reference series and time-decay Mantel tests |
| `04_table1_revised.R` | Table 1 |
| `05_tableS2_and_taxonomy.R` | Table S2 (reference and missing-day sensitivity); genus/species classification rates |
| `06_figure2_revised.R` | Figure 2 |
| `07_sampling_frequency_revised.R` | Sampling-frequency subsampling analysis |
| `08_figureS4_plot.R` | Fig. S4 (run after script 07) |

Run from the repository root. The scripts expect three input files in `data/` (not included in this repository):

- `mctoolsr_asv_table_MSH.txt`: ASV count table with taxonomy (mctoolsr format), from the preprocessing workflow
- `sink_metadata_MSH_60days.txt`: sample metadata (SampleID, Sink, Day, Week, ...)
- `beta_div_graph_dfs.RData`: day-1-baseline dissimilarity series (`rare_beta_div_dfs`), from `02_diversity_analysis/beta_diversity.R`; used only to reproduce the original-analysis values

Additional R packages: `patchwork`, `tseries`, `zoo`.

## Software Requirements

### R Version
- R 4.3 or higher

### Required R Packages

#### Core packages
```r
dada2 (v1.37.0)
phyloseq (v1.44.0)
vegan (v2.6-4)
ggplot2 (v3.4.4)
dplyr (v1.1.4)
```

#### Diversity and statistics
```r
breakaway
DivNet
mctoolsr
decontam
dunn.test
```

#### Differential abundance
```r
ALDEx2
forcats
```

#### Temporal analysis
```r
mgcv (v1.9)
forecast (v8.21)
```

#### Visualization
```r
ggpubr
tidyr
viridis
cowplot
ggrepel
```

## Installation

Install required packages:

```r
# Install from CRAN
install.packages(c("vegan", "ggplot2", "dplyr", "tidyr", "mgcv", "forecast", 
                   "ggpubr", "viridis", "cowplot", "ggrepel", "forcats", "dunn.test"))

# Install from Bioconductor
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("dada2", "phyloseq", "decontam", "ALDEx2"))

# Install from GitHub
devtools::install_github("adw96/breakaway")
devtools::install_github("adw96/DivNet")
devtools::install_github("leffj/mctoolsr")
```

## Usage

### Running the Complete Analysis

The analyses should be run in sequential order:

```r
# 1. Preprocessing (by Jorden Rabasco)
source("01_preprocessing/dada2_workflow.R")
source("01_preprocessing/contamination_removal.R")

# 2. Diversity analyses
source("02_diversity_analysis/alpha_diversity.R")
source("02_diversity_analysis/beta_diversity.R")

# 3. Differential abundance
source("03_differential_abundance/aldex2_analysis.R")

# 4. Temporal stability (original analysis; superseded by 05_revision)
source("04_temporal_stability/temporal_stability_analysis.R")

# 5. Figures
source("figures/figure_differential_abundance.R")

# 6. Revision analyses (run from the repository root; see below)
for (f in sort(list.files("05_revision", pattern = "\\.R$", full.names = TRUE))) source(f)
```

## Data Availability

Raw sequence files and metadata are deposited in the NCBI Sequence Read Archive (SRA) under BioProject ID PRJNA1363208.

## Citation

If you use this code, please cite:

Hill MS, Stiffler W, Rabasco JT, Blakley IC, Sun S, Fodor AA, Gunsch CK. Temporal dynamics of bacterial communities in two co-located residential sink P-traps: a longitudinal case study. *Microbiology Spectrum* (in revision).

## Contact

For questions about this code repository, please open an issue on GitHub, or contact Megan Hill at msthoemmes@gmail.com

## Acknowledgments

- Preprocessing and DADA2 workflow: Jorden Rabasco
- Temporal stability analysis: Claude Code
