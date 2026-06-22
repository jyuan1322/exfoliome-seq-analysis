# foliome-seq Analysis Pipeline

R pipeline for differential expression and functional enrichment analysis of foliome-seq count data from a mouse infection time course. The pipeline runs DESeq2-based differential expression across three phases of infection (colonization, acute infection, recovery), performs GO term over-representation analysis (ORA) on genes differentially expressed during acute infection, and produces grouped heatmap and dot-plot visualizations of expression patterns across the time course.

## Pipeline overview

1. **`process_foliome-seq.R`** (run first) — loads raw counts and metadata, filters genes, runs DESeq2 across three pairwise time comparisons, applies a global multiple-testing correction across all comparisons, writes per-comparison result tables, and (optionally) plots per-gene relative-abundance trajectories.
2. **`run_ORA.R`** (depends on step 1) — reads the `acute_infection` comparison results and runs a manual hypergeometric (over-representation) test against GO Biological Process terms, restricted to a specific ontology depth and to the "response to stimulus" subtree.
3. **`plot_heatmap.R`** (depends on step 1, independent of step 2) — reads the filtered count matrix and all three comparison result tables, and produces a grouped heatmap of expression over time plus a log2-fold-change dot plot, both organized by curated functional gene groups.

`utils.R` contains shared helper functions and is sourced by `process_foliome-seq.R` and `run_ORA.R`.

## Repository structure

```
.
├── process_foliome-seq.R   # Step 1: DESeq2 differential expression
├── run_ORA.R                # Step 2: GO over-representation analysis
├── plot_heatmap.R            # Step 3: heatmap + dot plot visualization
├── utils.R                   # Shared helper functions
├── data/
│   ├── foli_counts.tsv       # Raw count matrix (samples x genes)
│   └── foli.tsv               # Sample metadata (mouse, time, ...)
├── heatmap_visual/
│   └── gene_groups.yml        # Curated gene -> functional group mapping
└── results/                   # Generated output (created by the scripts)
    └── deseq2_res_tables_filter<X>_minsubj<Y>_disp<Z>/
        ├── elbow_plot_filtering.pdf
        ├── filtered_foli_data.tsv
        ├── dispersion_plot_<fittype>.pdf
        ├── colonization_res.csv
        ├── acute_infection_res.csv
        ├── recovery_res.csv
        ├── dds_dispersions.csv
        └── gene_trajectory_plots/
```

## Requirements

R packages used across the pipeline:

- **Bioconductor**: `DESeq2`, `apeglm`, `clusterProfiler`, `org.Mm.eg.db`, `enrichplot`, `GO.db`, `AnnotationDbi`
- **CRAN**: `ggplot2`, `dplyr`, `tidyr`, `tidyverse`, `pbapply`, `igraph`, `pheatmap`, `viridisLite`, `yaml`, `ggnewscale`, `tibble`

Install Bioconductor packages via `BiocManager::install(...)` and CRAN packages via `install.packages(...)`.

## Installation
```bash
micromamba create -n r-microbiome -f environment.yml
micromamba activate r-microbiome
```

## Usage

```bash
Rscript process_foliome-seq.R
Rscript run_ORA.R
Rscript plot_heatmap.R
```

### Input data format

- **`data/foli_counts.tsv`**: tab-separated count matrix, rows = sample IDs, columns = gene symbols.
- **`data/foli.tsv`**: tab-separated sample metadata, rows = sample IDs (matching `foli_counts.tsv`), must include a `mouse` column (subject ID) and a `time` column using the raw time codes mapped in the scripts (`121`, `124`, `129`, `205`, `207`, `210`, `214` → study days 1, 3, 8, 14, 16, 19, 23).

### Key configuration

In `process_foliome-seq.R`:

| Variable | Description | Default |
|---|---|---|
| `filter_count_thresh` | Minimum count (in any one sample) for a gene to count as expressed in a subject | `10` |
| `filter_min_subjects` | Minimum number of distinct mice that must express a gene for it to be retained | `2` |
| `deseq2_disp_fit_type` | DESeq2 dispersion fit method: `"parametric"`, `"local"`, `"mean"`, or `"gene_est_only"` | `"local"` |
| `plot_trajectories` | Whether to generate per-gene trajectory plots | `TRUE` |
| `gene_list` | Fixed set of genes to plot trajectories for; if empty, all significant genes per comparison are plotted instead | chemokine/cytokine gene set |

Output directories are named to reflect these settings (e.g. `results/deseq2_res_tables_filter10_minsubj2_displocal/`), so changing parameters won't overwrite prior runs.
