library(ggplot2)
library(DESeq2)
library(apeglm)
library(dplyr)
source("utils.R")

library(clusterProfiler)
library(org.Mm.eg.db)  # Mouse annotation
library(enrichplot)
library(GO.db)
library(AnnotationDbi)
library(pbapply)

filter_count_thresh <- 10
filter_min_subjects <- 2
# deseq2_disp_fit_type <- "parametric" # "parametric", "local", "mean"
deseq2_disp_fit_type <- "local"
# deseq2_disp_fit_type <- "mean"
# deseq2_disp_fit_type <- "gene_est_only"
output_dir_name <- paste0("results/deseq2_res_tables_filter", filter_count_thresh,
                             "_minsubj", filter_min_subjects,
                             "_disp", deseq2_disp_fit_type)
dir.create(output_dir_name, showWarnings = FALSE)
plot_trajectories <- TRUE

foli_data <- read.table("data/foli_counts.tsv", sep = "\t", header = TRUE, row.names = 1)
meta_data <- read.table("data/foli.tsv", sep = "\t", header = TRUE, row.names = 1)

# remove 2F mouse entirely
# meta_data <- meta_data[meta_data$mouse != "2F", ]
# remove 2F from day 19 only
meta_data <- meta_data[
  !(meta_data$mouse == "2F" & 
    meta_data$time == "210"),
]

p <- plot_qc_filtering_subjects_counts(foli_data, meta_data,
                                       count_thresh_range = seq(0, 200, by = 5),
                                       min_subjects = c(1, 2, 3))
ggsave(file.path(output_dir_name, "elbow_plot_filtering.pdf"), plot = p, width = 6, height = 4)
# ggsave(file.path"elbow_plot_filtering.pdf", plot = p, width = 6, height = 4)

# genes are kept if they have at least 5 counts in any one sample in at least 2 subjects
result <- filter_genes_by_subjects(
  seqtab = foli_data,
  meta_data = meta_data,
  subject_col = "mouse",
  count_thresh = filter_count_thresh, # 10, 20
  min_subjects = filter_min_subjects
)

filtered_foli_data <- result$counts
filtered_meta <- result$metadata
# meta_data <- filtered_meta
filtered_foli_data <- filtered_foli_data[rownames(meta_data), ]

# Save filtered matrix
write.table(filtered_foli_data, file.path(output_dir_name, "filtered_foli_data.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)






meta_data <- meta_data %>%
  mutate(time_days = recode(as.character(time),
                            "121" = 1,
                            "124" = 3,
                            "129" = 8,
                            "205" = 14,
                            "207" = 16,
                            "210" = 19,
                            "214" = 23))

# run DESeq2 on the following comparisons:
# 0 vs 14 (colonization)
# 14 vs 19 (acute infection)
# 19 vs 23 (recovery)

meta_data$time_factor <- factor(meta_data$time_days,
                                levels = c(1, 3, 8, 14, 16, 19, 23))
meta_data$mouse <- factor(meta_data$mouse)

# Define comparisons
comparisons <- list(
  colonization    = c("1", "14"),
  acute_infection = c("14", "19"),
  recovery        = c("19", "23")
  # extended_recovery = c("14", "23")
)

# Lists to store results
res_list <- list()
# reslog_list <- list()

count_sub <- t(filtered_foli_data[rownames(meta_data), ])
dds <- DESeqDataSetFromMatrix(
  countData = count_sub,
  colData   = meta_data,
  design    = ~ time_factor
  # design    = ~ mouse + time_factor
)
# Run DESeq
if (deseq2_disp_fit_type == "parametric") {
  dds <- DESeq(dds) # Default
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
  # comment by Michael Love
  # https://www.biostars.org/p/149165/#149204
  dds <- estimateSizeFactors(dds)
  # Step 1: estimate gene-wise dispersions but DO NOT run the MAP step
  dds <- estimateDispersionsGeneEst(dds)
  # Step 2: force DESeq2 to use the raw gene-wise dispersions
  mcols(dds)$dispersion <- mcols(dds)$dispGeneEst
  # Optional: ensure no fitted curve used
  dispersionFunction(dds) <- function(mu) rep(1, length(mu))
  # Then run testing with your assigned dispersions
  dds <- nbinomWaldTest(dds)
  pdf(file.path(output_dir_name, "dispersion_plot_gene_est_only.pdf"), width = 6, height = 6)
  plotDispEsts(dds, main = "Dispersion estimates (gene_est_only fit)")
  dev.off()
} else {
  stop("Unknown deseq2_disp_fit_type: ", deseq2_disp_fit_type)
}

for (name in names(comparisons)) {
  pair <- comparisons[[name]]
  
  # Extract standard DE results for this contrast
  res <- results(dds, contrast = c("time_factor", pair[2], pair[1]), alpha = 0.05)
  res_list[[name]] <- res
}

reslog_list <- res_list

# perform global padj adjustment across all comparisons
all_pvals <- unlist(lapply(names(reslog_list), function(name) {
  res <- reslog_list[[name]]
  names(res$pvalue) <- paste(rownames(res), name, sep = "_")
  res$pvalue
}))
# Remove NAs before BH
# valid <- !is.na(all_pvals)
# all_padj <- rep(NA, length(all_pvals))
# all_padj[valid] <- p.adjust(all_pvals[valid], method = "BH")
all_padj <- p.adjust(all_pvals, method = "BH")

global_reslog_list <- list()
for (name in names(reslog_list)) {
  res <- reslog_list[[name]]
  keys <- paste(rownames(res), name, sep = "_")
  res$padj_global <- all_padj[keys]
  global_reslog_list[[name]] <- res
}
# add gene annotation
for (name in names(global_reslog_list)) {
  res <- global_reslog_list[[name]]

  # Add gene descriptions
  res$GENENAME <- mapIds(
    org.Mm.eg.db,
    keys = rownames(res),
    keytype = "SYMBOL",
    column = "GENENAME",
    multiVals = "first"
  )

  global_reslog_list[[name]] <- res
}

# Loop through each comparison
for (name in names(global_reslog_list)) {
  res <- global_reslog_list[[name]] %>% as.data.frame()
  
  # Add gene column
  res$gene <- rownames(res)

  # Filter by global padj < 0.05
  sig <- res[!is.na(res$padj_global) & res$padj_global < 0.05, ]
  # sig <- res[!is.na(res$pvalue) & res$pvalue < 0.05, ]
  # Take top 30 genes with smallest p-values
  # top_sig <- res[order(res$pvalue), ]   # order ascending by p-value
  # top_sig <- head(top_sig, 30)          # take first 30 rows

  # Print only if any significant genes
  if (nrow(sig) > 0) {
    cat("\n=== Comparison:", name, "===\n")
    print(sig)
    print(nrow(sig))
  }

  file_path <- file.path(output_dir_name, paste0(name, "_res.csv"))
  write.csv(res, file_path, row.names = FALSE)
}
# write dispersion fit info
file_path <- file.path(output_dir_name, "dds_dispersions.csv")
write.csv(mcols(dds), file_path, row.names = TRUE)

# loop through sig results and print significant genes
gene_list <- c("Cxcl1", "Cxcl2", "Cxcl3", "Cxcl5", "Cxcl10",
               "Ccl4", "Ccr1", "Cxcr2", "Cxcr4")
if (plot_trajectories) {
  gene_plot_dir <- file.path(output_dir_name, "gene_trajectory_plots")
  dir.create(gene_plot_dir, showWarnings = FALSE)

  # check that your pseudocount epsilon is small enough
  if (length(gene_list) == 0) {
    rel_abund <- sweep(filtered_foli_data, 1, rowSums(filtered_foli_data), FUN = "/")
    rel_abund[is.na(rel_abund)] <- 0
    min(rel_abund[rel_abund > 0]) # 1.770977e-05

    # Loop through each comparison
    for (name in names(global_reslog_list)) {
      res <- global_reslog_list[[name]] %>% as.data.frame()

      # Add gene column
      res$gene <- rownames(res)

      # Filter by global padj < 0.05
      sig <- res[!is.na(res$padj_global) & res$padj_global < 0.05, ]

      # Only continue if there are significant genes
      if (nrow(sig) > 0) {
        cat("\n=== Comparison:", name, "===\n")
        print(nrow(sig))

        # Loop through each significant gene
        for (gene in sig$gene) {
          # Generate the plot
          # p <- plot_gene_trajectory(gene, foli_data, meta_data, pseudocount=1e-8)
          p <- plot_gene_trajectory(gene, filtered_foli_data, meta_data, pseudocount=1e-8)

          # Create a safe filename
          filename <- gsub("[/: ]", "_", paste0(name, "_", gene, ".pdf"))
          filename <- file.path(gene_plot_dir, filename)

          # Save the plot as PNG
          ggsave(filename, plot = p, width = 6, height = 4)
        }
      }
    }
  } else {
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

    rel_abund <- sweep(foli_data, 1, rowSums(foli_data), FUN = "/")
    rel_abund[is.na(rel_abund)] <- 0
    min(rel_abund[rel_abund > 0]) # 1.770977e-05
    for (gene in gene_list) {
      # Generate the plot
      # need meta_data keeping mouse 2F at day 19
      
      p <- plot_gene_trajectory(gene, foli_data, meta_data_orig, pseudocount=1e-8)

      # Create a safe filename
      filename <- gsub("[/: ]", "_", paste0("gene_", gene, ".pdf"))
      filename <- file.path(gene_plot_dir, filename)

      # Save the plot as PNG
      ggsave(filename, plot = p, width = 6, height = 4)
    }
  }
}