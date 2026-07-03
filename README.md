# Disease vs Control 16S Analysis Pipeline

Reusable R workflow for a two-group 16S rRNA microbiome study comparing a disease group against a control group.

The pipeline starts from QIIME2-exported files and produces diversity summaries, ordination, taxonomic composition figures, genus-level differential abundance outputs, consensus tables, and publication-ready figures in both PNG and PDF formats.

## Repository Layout

```text
.
├── R/
│   └── disease_control_16s_analysis.R
├── scripts/
│   └── run_analysis.R
├── data/
│   └── qiime2_export/
│       ├── feature_table/feature_table.tsv
│       ├── taxonomy/taxonomy.tsv
│       ├── tree/rooted_tree.nwk
│       └── metadata/metadata.tsv
├── results/
├── docs/
├── .gitignore
├── LICENSE
└── README.md
```

## Inputs

Place QIIME2-exported files in `data/qiime2_export/`:

- `feature_table/feature_table.tsv`: feature table exported from QIIME2.
- `taxonomy/taxonomy.tsv`: taxonomy assignments.
- `tree/rooted_tree.nwk`: rooted phylogenetic tree.
- `metadata/metadata.tsv`: sample metadata.

The metadata file should contain one sample ID column, such as `sample-id`, `SampleID`, or `sample_name`, and one group column. By default the group column is `group` with levels `Control` and `Disease`.

## Run

From the repository root:

```r
source("scripts/run_analysis.R")
```

Optional environment variables can override defaults:

```powershell
$env:STUDY_ID = "My_16S_Study"
$env:GROUP_COL = "group"
$env:CASE_LEVEL = "Disease"
$env:CONTROL_LEVEL = "Control"
Rscript scripts/run_analysis.R
```

## Main Outputs

Outputs are written to `results/`:

- `figures/`: PNG and PDF versions of plots.
- `tables/`: diversity, PERMANOVA, differential abundance, and consensus tables.
- `rds/`: intermediate R objects for reproducibility.
- `exploratory_small_n/`: relaxed small-sample exploratory outputs.
- `sex_adjusted/`: optional sensitivity outputs when a `sex` metadata column is available.

## R Packages

Required packages include:

```r
c(
  "tidyverse", "phyloseq", "ape", "vegan", "DESeq2", "ANCOMBC",
  "Maaslin2", "ALDEx2", "ggplot2", "ggrepel", "pheatmap", "conflicted"
)
```

Install Bioconductor packages with `BiocManager` where needed.

You can also run:

```r
source("scripts/install_packages.R")
```

## Notes

This repository is intentionally generic. It does not include raw study data, participant metadata, or disease-specific descriptions.
