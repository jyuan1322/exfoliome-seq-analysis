# =============================================================================
# process_foliome-seq.R
# -----------------------------------------------------------------------------
# Purpose:
#   Run differential expression (DE) analysis on foliome-seq count data across
#   a mouse infection time course, using DESeq2 with a time-factor design.
#   Performs three pairwise comparisons corresponding to phases of infection:
#     - colonization     (day 1  vs day 14)
#     - acute_infection   (day 14 vs day 19)
#     - recovery          (day 19 vs day 23)
#   Applies a global (across all three comparisons) Benjamini-Hochberg
#   p-value correction, annotates results with gene descriptions, writes
#   per-comparison result tables, and optionally plots per-gene relative
#   abundance trajectories over time.
#
# Inputs (expected in "data/"):
#   - data/foli_counts.tsv : raw count matrix, samples (rows) x genes (cols)
#   - data/foli.tsv        : sample metadata, rownames = sample IDs,
#                            must contain "mouse" (subject ID) and "time"
#                            (raw time code, e.g. "121", "124", ... matching
#                            the recode mapping below)
#
# Outputs (written to results/deseq2_res_tables_filter<X>_minsubj<Y>_disp<Z>/):
#   - elbow_plot_filtering.pdf      : QC plot of gene retention vs filter thresholds
#   - filtered_foli_data.tsv        : count matrix after subject/count filtering
#   - dispersion_plot_<fittype>.pdf : DESeq2 dispersion fit diagnostic plot
#   - <comparison>_res.csv          : DE results per comparison (with global padj)
#   - dds_dispersions.csv           : per-gene dispersion estimates from DESeq2
#   - gene_trajectory_plots/        : per-gene relative-abundance trajectory PDFs
#                                      (only for genes in `gene_list`, or for all
#                                      significant genes per comparison if
#                                      `gene_list` is left empty)
#
# Dependencies: utils.R (helper functions for filtering/plotting), DESeq2,
#   apeglm, clusterProfiler, org.Mm.eg.db, enrichplot, GO.db, AnnotationDbi,
#   pbapply, dplyr, ggplot2
#
# Run order: this script must be run FIRST. Its output directory
#   (results/deseq2_res_tables_filter*_disp*) is consumed by run_ORA.R and
#   plot_heatmap.R downstream.
# =============================================================================

library(ggplot2)
library(DESeq2)
library(apeglm)
library(dplyr)
source("utils.R")

library(clusterProfiler)
library(org.Mm.eg.db)  # Mouse gene annotation database (used for GENENAME lookups)
library(enrichplot)
library(GO.db)
library(AnnotationDbi)
library(pbapply)

# -----------------------------------------------------------------------------
# Filtering / model configuration
# -----------------------------------------------------------------------------
# A gene is retained only if it has >= filter_count_thresh counts in at least
# one sample, in at least filter_min_subjects distinct mice (see
# filter_genes_by_subjects() in utils.R for the exact logic).
filter_count_thresh <- 10
filter_min_subjects <- 2

# DESeq2 dispersion fit type. Controls how gene-wise dispersion estimates are
# shrunk/fit across the dataset:
#   "parametric"    - DESeq2 default; fits a parametric curve to dispersions
#   "local"         - local regression (locfit) fit; more flexible, used here
#   "mean"          - shrinks all dispersions toward a single mean estimate
#   "gene_est_only" - bypasses shrinkage entirely, using raw per-gene MLE
#                      dispersion estimates (see Michael Love's note:
#                      https://www.biostars.org/p/149165/#149204)
# deseq2_disp_fit_type <- "parametric"
deseq2_disp_fit_type <- "local"
# deseq2_disp_fit_type <- "mean"
# deseq2_disp_fit_type <- "gene_est_only"

# Output directory name encodes the filtering + dispersion settings used, so
# different parameter choices don't overwrite each other's results.
output_dir_name <- paste0("results/deseq2_res_tables_filter", filter_count_thresh,
                             "_minsubj", filter_min_subjects,
                             "_disp", deseq2_disp_fit_type)
dir.create(output_dir_name, showWarnings = FALSE)

# If TRUE, generate per-gene relative-abundance trajectory plots (see
# `gene_list` below for which genes, or all significant genes per comparison
# if `gene_list` is empty).
plot_trajectories <- TRUE

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
foli_data <- read.table("data/foli_counts.tsv", sep = "\t", header = TRUE, row.names = 1)
meta_data <- read.table("data/foli.tsv", sep = "\t", header = TRUE, row.names = 1)

# Sample exclusion: mouse "2F" is dropped specifically at the day-19 timepoint
# (raw time code "210") rather than removed entirely from the dataset. This
# was a per-sample QC decision (e.g. outlier or technical issue at that
# timepoint only) rather than a systemic problem with that animal.
# remove 2F mouse entirely
# meta_data <- meta_data[meta_data$mouse != "2F", ]
# remove 2F from day 19 only
meta_data <- meta_data[
  !(meta_data$mouse == "2F" &
    meta_data$time == "210"),
]

# -----------------------------------------------------------------------------
# QC: visualize how many genes survive filtering across a range of thresholds
# -----------------------------------------------------------------------------
# Sweeps count_thresh from 0-200 (step 5) and min_subjects in {1,2,3} to show
# the tradeoff between filter stringency and number of retained features.
# Useful for sanity-checking that filter_count_thresh/filter_min_subjects
# above are reasonable choices (i.e. not in a steep part of the curve).
p <- plot_qc_filtering_subjects_counts(foli_data, meta_data,
                                       count_thresh_range = seq(0, 200, by = 5),
                                       min_subjects = c(1, 2, 3))
ggsave(file.path(output_dir_name, "elbow_plot_filtering.pdf"), plot = p, width = 6, height = 4)

# -----------------------------------------------------------------------------
# Filter genes: keep genes with >= filter_count_thresh counts in >=
# filter_min_subjects distinct mice (in any one sample)
# -----------------------------------------------------------------------------
result <- filter_genes_by_subjects(
  seqtab = foli_data,
  meta_data = meta_data,
  subject_col = "mouse",
  count_thresh = filter_count_thresh, # e.g. 10, 20
  min_subjects = filter_min_subjects
)

filtered_foli_data <- result$counts
filtered_meta <- result$metadata
# Re-order filtered count matrix rows to match meta_data's sample order
# (meta_data is kept as the canonical sample ordering/reference downstream).
filtered_foli_data <- filtered_foli_data[rownames(meta_data), ]

# Save the filtered count matrix - this becomes an input for plot_heatmap.R
write.table(filtered_foli_data, file.path(output_dir_name, "filtered_foli_data.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# -----------------------------------------------------------------------------
# Map raw time codes to study-day integers
# -----------------------------------------------------------------------------
# The raw "time" column in foli.tsv uses arbitrary internal codes; this maps
# them to actual study days for interpretability and ordered factor levels.
meta_data <- meta_data %>%
  mutate(time_days = recode(as.character(time),
                            "121" = 1,
                            "124" = 3,
                            "129" = 8,
                            "205" = 14,
                            "207" = 16,
                            "210" = 19,
                            "214" = 23))

# Three biologically motivated pairwise comparisons across the infection
# time course:
#   colonization    : baseline (day 1) vs onset of infection (day 14)
#   acute_infection : onset (day 14) vs peak/acute phase (day 19)
#   recovery        : peak (day 19) vs resolution phase (day 23)
meta_data$time_factor <- factor(meta_data$time_days,
                                levels = c(1, 3, 8, 14, 16, 19, 23))
meta_data$mouse <- factor(meta_data$mouse)

# Define comparisons as (reference_day, comparison_day) pairs, matched against
# the time_factor level. results() contrast below reads these as
# c(later, earlier) i.e. effect of "later" relative to "earlier".
comparisons <- list(
  colonization    = c("1", "14"),
  acute_infection = c("14", "19"),
  recovery        = c("19", "23")
  # extended_recovery = c("14", "23")
)

# Lists to store DESeq2 results objects per comparison
res_list <- list()

# -----------------------------------------------------------------------------
# Build DESeq2 dataset and fit dispersions
# -----------------------------------------------------------------------------
# Design is ~ time_factor only (no per-mouse term), i.e. this models the
# average effect of time across mice rather than within-mouse paired changes.
count_sub <- t(filtered_foli_data[rownames(meta_data), ])
dds <- DESeqDataSetFromMatrix(
  countData = count_sub,
  colData   = meta_data,
  design    = ~ time_factor
  # design    = ~ mouse + time_factor
)

# Fit dispersions using the configured method, and save a diagnostic plot.
# Each branch follows the same pattern: estimate size factors, estimate
# dispersions with the chosen fit, run the Wald test, then plot dispersion
# estimates for visual QC of the fit.
if (deseq2_disp_fit_type == "parametric") {
  dds <- DESeq(dds) # Runs the full default DESeq2 pipeline (parametric fit)
  pdf(file.path(output_dir_name, "dispersion_plot_parametric.pdf"), width = 6, height = 6)
  plotDispEsts(dds, main = "Dispersion estimates (parametric fit)")
  dev.off()
} else if (deseq2_disp_fit_type == "local") {
  dds <- estimateSizeFactors(dds)
  dds <- estimateDispersions(dds, fitType="local")
  dds <- nbinomWaldTest(dds)
  pdf(file.path(output_dir_name, "dispersion_plot_local.pdf"), width = 6, height = 6)
  plotDispEsts(dds, main = "Dispersion estimates (local fit)")
  dev.off()
} else if (deseq2_disp_fit_type == "mean") {
  dds <- estimateSizeFactors(dds)
  dds <- estimateDispersions(dds, fitType="mean")
  dds <- nbinomWaldTest(dds)
  pdf(file.path(output_dir_name, "dispersion_plot_mean.pdf"), width = 6, height = 6)
  plotDispEsts(dds, main = "Dispersion estimates (mean fit)")
  dev.off()
} else if (deseq2_disp_fit_type == "gene_est_only") {
  # Bypass dispersion shrinkage entirely and use raw gene-wise MLE estimates.
  # See comment by Michael Love (DESeq2 author):
  # https://www.biostars.org/p/149165/#149204
  dds <- estimateSizeFactors(dds)
  # Step 1: estimate gene-wise dispersions but DO NOT run the MAP/shrinkage step
  dds <- estimateDispersionsGeneEst(dds)
  # Step 2: force DESeq2 to use the raw gene-wise dispersions directly
  mcols(dds)$dispersion <- mcols(dds)$dispGeneEst
  # Ensure no fitted/shrinkage curve is applied on top of the raw estimates
  dispersionFunction(dds) <- function(mu) rep(1, length(mu))
  # Run Wald testing using these raw per-gene dispersions
  dds <- nbinomWaldTest(dds)
  pdf(file.path(output_dir_name, "dispersion_plot_gene_est_only.pdf"), width = 6, height = 6)
  plotDispEsts(dds, main = "Dispersion estimates (gene_est_only fit)")
  dev.off()
} else {
  stop("Unknown deseq2_disp_fit_type: ", deseq2_disp_fit_type)
}

# -----------------------------------------------------------------------------
# Extract DE results per comparison
# -----------------------------------------------------------------------------
for (name in names(comparisons)) {
  pair <- comparisons[[name]]

  # results() contrast = c(factor_name, level_to_compare, base_level), i.e.
  # log2FC reflects pair[2] (later timepoint) relative to pair[1] (earlier).
  res <- results(dds, contrast = c("time_factor", pair[2], pair[1]), alpha = 0.05)
  res_list[[name]] <- res
}

reslog_list <- res_list

# -----------------------------------------------------------------------------
# Global p-value correction across all three comparisons
# -----------------------------------------------------------------------------
# Standard DESeq2 padj is computed independently within each comparison
# (BH-corrected per contrast). Since we're testing 3 contrasts on the same
# gene set, we additionally compute a *global* BH correction pooling p-values
# across all comparisons together, stored as `padj_global`, to control the
# overall false discovery rate across the full set of tests reported.
all_pvals <- unlist(lapply(names(reslog_list), function(name) {
  res <- reslog_list[[name]]
  names(res$pvalue) <- paste(rownames(res), name, sep = "_")
  res$pvalue
}))
all_padj <- p.adjust(all_pvals, method = "BH")

global_reslog_list <- list()
for (name in names(reslog_list)) {
  res <- reslog_list[[name]]
  keys <- paste(rownames(res), name, sep = "_")
  res$padj_global <- all_padj[keys]
  global_reslog_list[[name]] <- res
}

# -----------------------------------------------------------------------------
# Annotate genes with full gene names (descriptions)
# -----------------------------------------------------------------------------
for (name in names(global_reslog_list)) {
  res <- global_reslog_list[[name]]

  res$GENENAME <- mapIds(
    org.Mm.eg.db,
    keys = rownames(res),
    keytype = "SYMBOL",
    column = "GENENAME",
    multiVals = "first"
  )

  global_reslog_list[[name]] <- res
}

# -----------------------------------------------------------------------------
# Write per-comparison result tables, and print significant genes to console
# -----------------------------------------------------------------------------
for (name in names(global_reslog_list)) {
  res <- global_reslog_list[[name]] %>% as.data.frame()

  res$gene <- rownames(res)

  # Significance defined by the GLOBAL (cross-comparison) adjusted p-value,
  # not the per-comparison padj column that DESeq2 produces by default.
  sig <- res[!is.na(res$padj_global) & res$padj_global < 0.05, ]

  if (nrow(sig) > 0) {
    cat("\n=== Comparison:", name, "===\n")
    print(sig)
    print(nrow(sig))
  }

  file_path <- file.path(output_dir_name, paste0(name, "_res.csv"))
  write.csv(res, file_path, row.names = FALSE)
}

# Save per-gene dispersion estimates (useful for diagnosing the chosen fit type)
file_path <- file.path(output_dir_name, "dds_dispersions.csv")
write.csv(mcols(dds), file_path, row.names = TRUE)

# -----------------------------------------------------------------------------
# Per-gene relative-abundance trajectory plots
# -----------------------------------------------------------------------------
# `gene_list`: if non-empty, only these genes get trajectory plots (typically
# genes of known biological interest, e.g. chemokines/cytokines here). If
# left empty (`c()`), the script instead plots every gene that was
# significant (padj_global < 0.05) in any comparison.
gene_list <- c("Cxcl1", "Cxcl2", "Cxcl3", "Cxcl5", "Cxcl10",
               "Ccl4", "Ccr1", "Cxcr2", "Cxcr4")

if (plot_trajectories) {
  gene_plot_dir <- file.path(output_dir_name, "gene_trajectory_plots")
  dir.create(gene_plot_dir, showWarnings = FALSE)

  if (length(gene_list) == 0) {
    # ---- Branch A: plot all significant genes per comparison ----
    # Sanity check: confirm the pseudocount used in plotting (1e-8) is well
    # below the smallest nonzero relative abundance in the dataset, so it
    # doesn't distort the log10 scale for real low-abundance observations.
    rel_abund <- sweep(filtered_foli_data, 1, rowSums(filtered_foli_data), FUN = "/")
    rel_abund[is.na(rel_abund)] <- 0
    min(rel_abund[rel_abund > 0]) # smallest nonzero relative abundance, e.g. 1.770977e-05

    for (name in names(global_reslog_list)) {
      res <- global_reslog_list[[name]] %>% as.data.frame()
      res$gene <- rownames(res)
      sig <- res[!is.na(res$padj_global) & res$padj_global < 0.05, ]

      if (nrow(sig) > 0) {
        cat("\n=== Comparison:", name, "===\n")
        print(nrow(sig))

        for (gene in sig$gene) {
          # Uses the FILTERED count matrix (post gene-filtering step above)
          p <- plot_gene_trajectory(gene, filtered_foli_data, meta_data, pseudocount=1e-8)

          filename <- gsub("[/: ]", "_", paste0(name, "_", gene, ".pdf"))
          filename <- file.path(gene_plot_dir, filename)
          ggsave(filename, plot = p, width = 6, height = 4)
        }
      }
    }
  } else {
    # ---- Branch B: plot a fixed, predefined gene list ----
    # Re-load metadata WITHOUT the 2F/day-19 exclusion, and re-derive
    # time_days/time_factor/mouse, so trajectory plots for this manually
    # curated gene list show all timepoints/samples including 2F at day 19
    # (unlike the DE analysis above, which excluded it).
    meta_data_orig <- read.table("data/foli.tsv", sep = "\t", header = TRUE, row.names = 1)
    meta_data_orig <- meta_data_orig %>%
    mutate(time_days = recode(as.character(time),
                              "121" = 1,
                              "124" = 3,
                              "129" = 8,
                              "205" = 14,
                              "207" = 16,
                              "210" = 19,
                              "214" = 23))

    meta_data_orig$time_factor <- factor(meta_data_orig$time_days,
                                    levels = c(1, 3, 8, 14, 16, 19, 23))
    meta_data_orig$mouse <- factor(meta_data_orig$mouse)

    # Sanity check on pseudocount scale, as above, but using the UNFILTERED
    # (raw) count matrix since this branch plots from `foli_data` directly.
    rel_abund <- sweep(foli_data, 1, rowSums(foli_data), FUN = "/")
    rel_abund[is.na(rel_abund)] <- 0
    min(rel_abund[rel_abund > 0]) # smallest nonzero relative abundance, e.g. 1.770977e-05

    for (gene in gene_list) {
      # Plots from the raw (unfiltered) count matrix and the full metadata
      # (including mouse 2F at day 19), unlike Branch A above.
      p <- plot_gene_trajectory(gene, foli_data, meta_data_orig, pseudocount=1e-8)

      filename <- gsub("[/: ]", "_", paste0("gene_", gene, ".pdf"))
      filename <- file.path(gene_plot_dir, filename)
      ggsave(filename, plot = p, width = 6, height = 4)
    }
  }
}
