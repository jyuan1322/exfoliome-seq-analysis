# =============================================================================
# utils.R
# -----------------------------------------------------------------------------
# Purpose:
#   Shared helper functions used across the foliome-seq analysis pipeline:
#     - QC/filtering helpers for deciding which genes to retain before DESeq2
#     - Per-gene and per-gene-set relative-abundance trajectory plotting
#     - A generic GO/ORA dot-plot visualization helper
#
#   Sourced by process_foliome-seq.R and run_ORA.R via source("utils.R").
#   (plot_heatmap.R does not currently source this file, even though it
#   loads several of the same Bioconductor packages independently - see note
#   in plot_heatmap.R header.)
#
# Dependencies: dplyr, tidyverse (loads ggplot2, tidyr, etc.)
# =============================================================================

library(dplyr)
library(tidyverse)

# -----------------------------------------------------------------------------
# plot_qc_filtering_subjects_counts()
# -----------------------------------------------------------------------------
# Generates a QC "elbow plot" showing, for a grid of (count_thresh,
# min_subjects) combinations, how many genes/features would survive
# filtering. Used to visually choose reasonable filter_count_thresh /
# filter_min_subjects values in process_foliome-seq.R before committing to
# them - i.e. to confirm the chosen thresholds aren't in a region where
# small threshold changes cause large swings in retained feature count.
#
# Args:
#   seqtab            - samples x genes (or ASVs) count matrix
#   meta_data         - sample metadata, rownames = sample IDs, must contain
#                        a "mouse" column identifying the subject per sample
#   count_thresh_range - vector of absolute count thresholds to sweep over
#   min_subjects       - vector of minimum-subject-count thresholds to sweep over
#
# Returns:
#   A ggplot object: x = count threshold, y = number of features passing
#   filter, one line per min_subjects value.
# -----------------------------------------------------------------------------
plot_qc_filtering_subjects_counts <- function(seqtab, meta_data,
                                              count_thresh_range = seq(0, 500, length.out = 100),
                                              min_subjects = c(1, 2, 3)) {
  # Step 1: Map each sample to its subject (mouse)
  subjects <- meta_data$mouse[match(rownames(seqtab), rownames(meta_data))]

  # Step 2: Prepare a results grid covering every combination of threshold x min_subjects
  results <- expand.grid(
    count_thresh = count_thresh_range,
    min_subjects = min_subjects
  )
  results$n_features <- 0

  # Step 3: For each (threshold, min_subjects) combination, count how many
  # genes/features would pass the filter
  for (i in seq_len(nrow(results))) {
    thresh <- results$count_thresh[i]
    min_subj <- results$min_subjects[i]

    # For each gene/ASV, check whether it reaches the threshold in at least
    # one sample for each of >= min_subj distinct subjects
    feature_pass <- sapply(1:ncol(seqtab), function(j) {
      counts_j <- seqtab[, j]
      subj_pass <- tapply(counts_j, subjects, function(x) any(x >= thresh))
      sum(subj_pass) >= min_subj
    })

    results$n_features[i] <- sum(feature_pass)
  }

  # Step 4: Plot number of features retained vs threshold, one line per min_subjects
  p <- ggplot(results, aes(x = count_thresh, y = n_features, color = factor(min_subjects))) +
    geom_line(size = 1) +
    theme_bw() +
    labs(
      x = "Absolute count threshold",
      y = "Number of features passing filter",
      color = "Min subjects"
    )

  return(p)
}


# -----------------------------------------------------------------------------
# filter_genes_by_subjects()
# -----------------------------------------------------------------------------
# Applies the gene/feature filter actually used in process_foliome-seq.R: a
# gene is retained only if it reaches >= count_thresh counts in at least one
# sample, for at least min_subjects distinct subjects. This is a more
# conservative filter than a simple "total count" cutoff, since it requires
# the signal to be reproducible across multiple individual mice rather than
# driven by one outlier sample/animal.
#
# Args:
#   seqtab       - samples x genes count matrix
#   meta_data    - sample metadata, rownames = sample IDs
#   subject_col  - column name in meta_data identifying the subject (e.g. "mouse")
#   count_thresh - minimum count in any one sample to count as "expressed"
#                  in that subject
#   min_subjects - minimum number of distinct subjects that must express
#                  the gene for it to be retained
#
# Returns:
#   A list with:
#     counts            - filtered count matrix (genes passing the filter only)
#     metadata          - meta_data subset to match the filtered matrix's samples
#     expressed_counts  - named vector, per-gene count of how many subjects
#                          expressed it (useful for diagnostics)
# -----------------------------------------------------------------------------
filter_genes_by_subjects <- function(seqtab, meta_data,
                                     subject_col = "mouse",
                                     count_thresh = 5,
                                     min_subjects = 2) {
  # Map each sample to its subject
  subjects <- meta_data[[subject_col]][match(rownames(seqtab), rownames(meta_data))]

  # For each gene, count how many distinct subjects express it (>= count_thresh
  # in at least one of that subject's samples)
  expressed_in_subjects <- sapply(seq_len(ncol(seqtab)), function(j) {
    gene_counts <- seqtab[, j]
    subj_pass <- tapply(gene_counts, subjects, function(x) any(x >= count_thresh))
    sum(subj_pass)
  })
  names(expressed_in_subjects) <- colnames(seqtab)

  # Keep only genes expressed in at least min_subjects subjects
  genes_keep <- names(expressed_in_subjects[expressed_in_subjects >= min_subjects])

  # Filter the count matrix and corresponding metadata
  filtered_seqtab <- seqtab[, genes_keep, drop = FALSE]
  filtered_meta <- meta_data[rownames(filtered_seqtab), , drop = FALSE]

  message("Retained ", length(genes_keep), " genes expressed in >=",
          min_subjects, " subjects with >=", count_thresh, " reads.")

  return(list(counts = filtered_seqtab,
              metadata = filtered_meta,
              expressed_counts = expressed_in_subjects))
}


# -----------------------------------------------------------------------------
# plot_gene_trajectory()
# -----------------------------------------------------------------------------
# Plots a single gene's relative abundance over time, showing each mouse's
# individual trajectory (colored by mouse) plus an overlaid mean +/- SD
# trend line across all mice. Used in process_foliome-seq.R for both
# significant-gene plots and a fixed curated gene list.
#
# Args:
#   gene        - gene name (must be a column in count_data)
#   count_data  - samples x genes count matrix (raw or filtered)
#   meta_data   - sample metadata; must contain "mouse" and "time_days" columns,
#                 rownames = sample IDs matching rownames(count_data)
#   pseudocount - small constant added before log10 transform, to avoid
#                 log10(0) for samples with zero counts for this gene
#
# Returns:
#   A ggplot object: x = day, y = log10(relative abundance), colored by mouse,
#   with a black mean trend line and a gray +/-1 SD ribbon.
# -----------------------------------------------------------------------------
plot_gene_trajectory <- function(gene, count_data, meta_data, pseudocount = 1e-6) {
  # Normalize counts to within-sample relative abundance
  rel_abund <- sweep(count_data, 1, rowSums(count_data), FUN = "/")
  rel_abund[is.na(rel_abund)] <- 0

  # Combine this gene's relative abundance with sample metadata
  plot_data <- meta_data %>%
    dplyr::select(mouse, time_days) %>%
    mutate(expression = rel_abund[[gene]] + pseudocount) %>% # log10-transformed below in ggplot
    mutate(mouse = factor(mouse))

  # Compute mean and SD of log10(expression) per timepoint (across mice)
  summary_data <- plot_data %>%
    mutate(log_expr = log10(expression)) %>%
    group_by(time_days) %>%
    summarise(
      mean_log = mean(log_expr, na.rm = TRUE),
      sd_log   = sd(log_expr, na.rm = TRUE),
      .groups = "drop"
    )

  # Build the plot: individual mouse trajectories (faint) + group mean/SD overlay
  p <- ggplot() +
    # Individual mouse trajectories
    geom_line(data = plot_data, aes(x = time_days, y = log10(expression), group = mouse, color = mouse), alpha = 0.5) +
    geom_point(data = plot_data, aes(x = time_days, y = log10(expression), color = mouse), alpha = 0.5) +

    # Mean +/- SD across mice
    geom_line(data = summary_data, aes(x = time_days, y = mean_log), color = "black", size = 1.2) +
    geom_ribbon(data = summary_data,
                aes(x = time_days,
                    ymin = mean_log - sd_log,
                    ymax = mean_log + sd_log),
                fill = "grey70", alpha = 0.3) +

    theme_bw() +
    labs(
      x = "Day",
      y = paste0(gene, " relative abundance (log10 scale)"),
      color = "Mouse"
    ) +
    scale_x_continuous(breaks = sort(unique(plot_data$time_days)))

  return(p)
}


# -----------------------------------------------------------------------------
# plot_gene_set_trajectory()
# -----------------------------------------------------------------------------
# Like plot_gene_trajectory(), but for a SET of genes considered together as
# a group: computes a shared relative abundance (normalized over just this
# gene subset, not the whole transcriptome), then plots each gene's
# per-timepoint mean trajectory plus an overall mean +/- SD across the genes
# in the set. Useful for visualizing coordinated behavior of a functional
# gene module (e.g. a cytokine family) as a single summary trend.
#
# NOTE: this function is defined here but not currently called from any of
# process_foliome-seq.R, run_ORA.R, or plot_heatmap.R - it appears to be a
# utility kept available for ad hoc/exploratory use rather than part of the
# main pipeline's automated outputs.
#
# Args:
#   genes       - vector of gene names to include in the set
#   count_data  - samples x genes count matrix
#   meta_data   - sample metadata; must contain "time_days", rownames =
#                 sample IDs matching rownames(count_data)
#   pseudocount - small constant added before log10 transform
#
# Returns:
#   A ggplot object: x = day, y = log10 relative abundance (within-set
#   normalized), one line per gene plus a black mean +/- SD overlay across
#   genes.
# -----------------------------------------------------------------------------
plot_gene_set_trajectory <- function(genes, count_data, meta_data, pseudocount = 1e-6) {
  # Restrict to genes actually present in count_data
  genes <- intersect(genes, colnames(count_data))
  if (length(genes) == 0) stop("No input genes found in count_data")

  # Relative abundance computed ONLY over this gene subset (i.e. each gene's
  # share of the total counts among just the genes in this set, not the
  # whole transcriptome) - this differs from plot_gene_trajectory(), which
  # normalizes over all genes.
  rel_abund <- sweep(count_data[, genes, drop = FALSE], 1, rowSums(count_data[, genes, drop = FALSE], na.rm = TRUE), FUN = "/")
  rel_abund[is.na(rel_abund)] <- 0

  # Add pseudocount and log10-transform
  log_rel_abund <- log10(rel_abund + pseudocount)

  # Map each sample to its study day
  sample_times <- meta_data$time_days[match(rownames(count_data), rownames(meta_data))]

  # Average log-relative-abundance per gene per timepoint (across samples/mice)
  gene_time_means <- sapply(genes, function(g) {
    tapply(log_rel_abund[, g], sample_times, mean, na.rm = TRUE)
  })

  time_points <- as.numeric(rownames(gene_time_means))

  # Reshape to long format for per-gene line plotting
  gene_df <- data.frame(time_days = rep(time_points, times = ncol(gene_time_means)),
                        gene = rep(colnames(gene_time_means), each = nrow(gene_time_means)),
                        log_expr = as.vector(gene_time_means))

  # Compute mean +/- SD ACROSS GENES (not across mice) at each timepoint,
  # summarizing the overall behavior of the gene set as a whole
  summary_data <- data.frame(
    time_days = time_points,
    mean_log = rowMeans(gene_time_means, na.rm = TRUE),
    sd_log   = apply(gene_time_means, 1, sd, na.rm = TRUE)
  )

  # Build the plot: per-gene trajectories (faint) + gene-set mean/SD overlay
  p <- ggplot() +
    # Individual gene trajectories
    geom_line(data = gene_df, aes(x = time_days, y = log_expr, group = gene, color = gene), alpha = 0.5) +
    geom_point(data = gene_df, aes(x = time_days, y = log_expr, color = gene), alpha = 0.5) +

    # Aggregate mean +/- SD across genes
    geom_line(data = summary_data, aes(x = time_days, y = mean_log), color = "black", size = 1.2) +
    geom_ribbon(data = summary_data,
                aes(x = time_days,
                    ymin = mean_log - sd_log,
                    ymax = mean_log + sd_log),
                fill = "grey70", alpha = 0.3) +

    scale_y_continuous(labels = function(x) 10^x) +  # display y-axis back in relative-abundance units
    labs(x = "Day", y = "Log10 relative abundance", color = "Gene") +
    theme_bw(base_size = 14) +
    scale_x_continuous(breaks = sort(unique(time_points)))

  return(p)
}


# -----------------------------------------------------------------------------
# plot_top_go()
# -----------------------------------------------------------------------------
# Generic dot-plot visualization for GO/ORA enrichment results (used by
# run_ORA.R to plot the manual ORA output). Shows the top N terms by nominal
# p-value as a dot plot: x = gene count overlapping the term, y = term name,
# dot size = fold enrichment, dot color = -log10(adjusted p-value).
#
# Args:
#   ora - data.frame of ORA results; must contain columns Term, pvalue,
#         p.adjust, Count, FoldEnrichment (as produced by run_manual_ORA()
#         in run_ORA.R)
#   n   - number of top terms (by nominal p-value) to display
#
# Returns:
#   A ggplot object (dot plot).
# -----------------------------------------------------------------------------
plot_top_go <- function(ora, n = 15) {
  library(ggplot2)
  library(dplyr)

  # ---- Filter to top N terms by nominal p-value ----
  top <- ora %>%
    arrange(pvalue) %>%   # sort smallest p-value first
    slice(1:n)

  # ---- Order factor levels for plotting (most significant at bottom is
  # avoided here; this reverses so smallest p-value ends up at the bottom
  # of the y-axis when ggplot draws categorical axes bottom-to-top) ----
  top$Term <- factor(top$Term, levels = rev(top$Term[order(top$pvalue)]))

  # ---- Dot plot: x = gene count, y = term, size = fold enrichment,
  # color = -log10(adjusted p-value) ----
  p <- ggplot(top, aes(x = Count, y = Term)) +
    geom_point(aes(size = FoldEnrichment, color = -log10(p.adjust))) +
    scale_color_gradient(low = "blue", high = "red") +
    labs(
      x = "Gene Count",
      y = "",
      color = "-log10(adj p)",
      size = "Fold Enrichment",
      title = paste("Top", n, "Enriched GO Terms")
    ) +
    theme_bw(base_size = 14)

  return(p)
}
