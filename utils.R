library(dplyr)
library(tidyverse)

plot_qc_filtering_subjects_counts <- function(seqtab, meta_data,
                                              count_thresh_range = seq(0, 500, length.out = 100),
                                              min_subjects = c(1, 2, 3)) {
  # seqtab: samples x genes (or ASVs)
  # meta_data: dataframe with sample info, rownames = sample IDs
  # count_thresh_range: range of absolute count thresholds
  # min_subjects: minimum number of subjects that must have >= threshold in at least one sample
  
  # Step 1: Map sample -> subject
  subjects <- meta_data$mouse[match(rownames(seqtab), rownames(meta_data))]
  
  # Step 2: Prepare results data frame
  results <- expand.grid(
    count_thresh = count_thresh_range,
    min_subjects = min_subjects
  )
  results$n_features <- 0
  
  # Step 3: Loop over thresholds and min_subjects
  for (i in seq_len(nrow(results))) {
    thresh <- results$count_thresh[i]
    min_subj <- results$min_subjects[i]
    
    # For each gene/ASV, check in how many subjects it's above threshold in any sample
    feature_pass <- sapply(1:ncol(seqtab), function(j) {
      counts_j <- seqtab[, j]
      subj_pass <- tapply(counts_j, subjects, function(x) any(x >= thresh))
      sum(subj_pass) >= min_subj
    })
    
    results$n_features[i] <- sum(feature_pass)
  }
  
  # Step 4: Plot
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


filter_genes_by_subjects <- function(seqtab, meta_data,
                                     subject_col = "mouse",
                                     count_thresh = 5,
                                     min_subjects = 2) {
  # seqtab: samples x genes (count matrix)
  # meta_data: dataframe with sample info, rownames = sample IDs
  # subject_col: name of column in meta_data that identifies subjects
  # count_thresh: minimum count in any sample to consider gene "expressed" in a subject
  # min_subjects: minimum number of subjects that must express the gene
  
  # Map samples to subjects
  subjects <- meta_data[[subject_col]][match(rownames(seqtab), rownames(meta_data))]
  
  # For each gene, count how many subjects express it (≥ count_thresh in any sample)
  expressed_in_subjects <- sapply(seq_len(ncol(seqtab)), function(j) {
    gene_counts <- seqtab[, j]
    subj_pass <- tapply(gene_counts, subjects, function(x) any(x >= count_thresh))
    sum(subj_pass)
  })
  names(expressed_in_subjects) <- colnames(seqtab)
  
  # Select genes expressed in at least min_subjects subjects
  genes_keep <- names(expressed_in_subjects[expressed_in_subjects >= min_subjects])
  
  # Filter count matrix and metadata
  filtered_seqtab <- seqtab[, genes_keep, drop = FALSE]
  filtered_meta <- meta_data[rownames(filtered_seqtab), , drop = FALSE]
  
  # Return both
  message("Retained ", length(genes_keep), " genes expressed in >=", 
          min_subjects, " subjects with >=", count_thresh, " reads.")
  
  return(list(counts = filtered_seqtab,
              metadata = filtered_meta,
              expressed_counts = expressed_in_subjects))
}



plot_gene_trajectory <- function(gene, count_data, meta_data, pseudocount = 1e-6) {
  # count_data: samples x genes (rows = samples)
  # meta_data: dataframe with mouse and time_days columns
  # gene: string, name of the gene to plot
  # pseudocount: added before log to avoid log(0)

  # Normalize to relative abundance per sample
  rel_abund <- sweep(count_data, 1, rowSums(count_data), FUN = "/")
  rel_abund[is.na(rel_abund)] <- 0

  # Combine expression with metadata
  plot_data <- meta_data %>%
    dplyr::select(mouse, time_days) %>%
    mutate(expression = rel_abund[[gene]] + pseudocount) %>% # log10 transformed in ggplot
    mutate(mouse = factor(mouse))
  
  # Compute mean and SD per day
  summary_data <- plot_data %>%
    mutate(log_expr = log10(expression)) %>%
    group_by(time_days) %>%
    summarise(
      mean_log = mean(log_expr, na.rm = TRUE),
      sd_log   = sd(log_expr, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Generate plot
  p <- ggplot() +
    # Individual mouse trajectories
    geom_line(data = plot_data, aes(x = time_days, y = log10(expression), group = mouse, color = mouse), alpha = 0.5) +
    geom_point(data = plot_data, aes(x = time_days, y = log10(expression), color = mouse), alpha = 0.5) +
    
    # Mean ± SD
    geom_line(data = summary_data, aes(x = time_days, y = mean_log), color = "black", size = 1.2) +
    geom_ribbon(data = summary_data,
                aes(x = time_days,
                    ymin = mean_log - sd_log,
                    ymax = mean_log + sd_log),
                fill = "grey70", alpha = 0.3) +
    
    # scale_y_continuous(trans = "log10") +  # log scale
    theme_bw() +
    labs(
      x = "Day",
      y = paste0(gene, " relative abundance (log10 scale)"),
      color = "Mouse"
    ) +
    scale_x_continuous(breaks = sort(unique(plot_data$time_days)))
  
  return(p)
}



plot_gene_set_trajectory <- function(genes, count_data, meta_data, pseudocount = 1e-6) {
  # genes: vector of gene names
  # count_data: samples x genes
  # meta_data: dataframe with mouse and time_days columns (rownames = sample IDs)
  # pseudocount: small value to avoid log10(0)
  
  # Filter genes
  genes <- intersect(genes, colnames(count_data))
  if (length(genes) == 0) stop("No input genes found in count_data")
  
  # Compute relative abundance per sample for selected genes
  rel_abund <- sweep(count_data[, genes, drop = FALSE], 1, rowSums(count_data[, genes, drop = FALSE], na.rm = TRUE), FUN = "/")
  rel_abund[is.na(rel_abund)] <- 0
  
  # Add pseudocount and log10 transform
  log_rel_abund <- log10(rel_abund + pseudocount)
  
  # Map each sample to its time
  sample_times <- meta_data$time_days[match(rownames(count_data), rownames(meta_data))]
  
  # Compute mean expression per gene per time point
  gene_time_means <- sapply(genes, function(g) {
    tapply(log_rel_abund[, g], sample_times, mean, na.rm = TRUE)
  })
  
  time_points <- as.numeric(rownames(gene_time_means))
  
  # Convert to long format for plotting
  gene_df <- data.frame(time_days = rep(time_points, times = ncol(gene_time_means)),
                        gene = rep(colnames(gene_time_means), each = nrow(gene_time_means)),
                        log_expr = as.vector(gene_time_means))
  
  # Compute mean ± SD across genes at each time point
  summary_data <- data.frame(
    time_days = time_points,
    mean_log = rowMeans(gene_time_means, na.rm = TRUE),
    sd_log   = apply(gene_time_means, 1, sd, na.rm = TRUE)
  )
  
  # Plot
  p <- ggplot() +
    # Individual gene trajectories
    geom_line(data = gene_df, aes(x = time_days, y = log_expr, group = gene, color = gene), alpha = 0.5) +
    geom_point(data = gene_df, aes(x = time_days, y = log_expr, color = gene), alpha = 0.5) +
    
    # Aggregate mean ± SD
    geom_line(data = summary_data, aes(x = time_days, y = mean_log), color = "black", size = 1.2) +
    geom_ribbon(data = summary_data,
                aes(x = time_days,
                    ymin = mean_log - sd_log,
                    ymax = mean_log + sd_log),
                fill = "grey70", alpha = 0.3) +
    
    scale_y_continuous(labels = function(x) 10^x) +  # show relative abundance
    labs(x = "Day", y = "Log10 relative abundance", color = "Gene") +
    theme_bw(base_size = 14) +
    scale_x_continuous(breaks = sort(unique(time_points)))
  
  return(p)
}



plot_top_go <- function(ora, n = 15) {
  library(ggplot2)
  library(dplyr)

  # ---- Filter to top N by nominal p-value ----
  top <- ora %>%
    arrange(pvalue) %>%   # sort from smallest p → largest
    slice(1:n)

  # ---- Reverse order for plotting ----
  top$Term <- factor(top$Term, levels = rev(top$Term[order(top$pvalue)]))
  # reversed: highest p-value at top, lowest at bottom

  # ---- Dot plot ----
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