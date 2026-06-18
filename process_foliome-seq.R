
library(ggplot2)
library(DESeq2)
library(apeglm)
source("utils.R")

foli_data <- read.table("foli_counts.tsv", sep = "\t", header = TRUE, row.names = 1)
meta_data <- read.table("foli.tsv", sep = "\t", header = TRUE, row.names = 1)

p <- plot_qc_filtering_subjects_counts(foli_data, meta_data,
                                       count_thresh_range = seq(0, 200, by = 5),
                                       min_subjects = c(1, 2, 3))
ggsave("elbow_plot_filtering.pdf", plot = p, width = 6, height = 4)

# genes are kept if they have at least 5 counts in any one sample in at least 2 subjects
result <- filter_genes_by_subjects(
  seqtab = foli_data,
  meta_data = meta_data,
  subject_col = "mouse",
  count_thresh = 5,
  min_subjects = 2
)

filtered_foli_data <- result$counts
filtered_meta <- result$metadata

# Save filtered matrix
write.table(filtered_foli_data, "filtered_foli_data.tsv",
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
)

# Lists to store results
res_list <- list()
reslog_list <- list()

for (name in names(comparisons)) {
  pair <- comparisons[[name]]
  
  # Subset metadata and counts
  samples_pair <- meta_data$time_factor %in% pair
  meta_sub <- meta_data[samples_pair, ]
  count_sub <- t(filtered_foli_data[rownames(meta_sub), ])
  dds <- DESeqDataSetFromMatrix(
    countData = count_sub,
    colData   = meta_sub,
    design    = ~ mouse + time_factor
  )
  
  # Run DESeq
  dds <- DESeq(dds)
  
  # Standard results
  res <- results(dds, contrast = c("time_factor", pair[2], pair[1]), alpha = 0.05)
  res_list[[name]] <- res
  
  # Shrunken log fold changes with apeglm
  coef_names <- resultsNames(dds)
  coef_pattern <- paste0("time_factor_", pair[2], "_vs_", pair[1])
  coef_name <- coef_names[grep(coef_pattern, coef_names)]
  reslog <- lfcShrink(dds, coef = coef_name, type = "apeglm")
  reslog_list[[name]] <- reslog
}


# perform global padj adjustment across all comparisons
all_pvals <- unlist(lapply(reslog_list, function(x) x$pvalue))
all_pvals <- all_pvals[!is.na(all_pvals)]
all_padj <- p.adjust(all_pvals, method = "BH")

global_reslog_list <- list()
start <- 1

for(name in names(reslog_list)){
  res <- reslog_list[[name]]
  n <- nrow(res)
  
  # Extract p-values
  pvals <- res$pvalue
  padj <- rep(NA, n)
  
  # Assign global padj to non-NA entries
  idx <- which(!is.na(pvals))
  padj[idx] <- all_padj[start:(start + length(idx) - 1)]
  
  # Save new reslog with global padj
  res$padj_global <- padj
  global_reslog_list[[name]] <- res
  
  start <- start + length(idx)
}

# Loop through each comparison
for (name in names(global_reslog_list)) {
  res <- global_reslog_list[[name]] %>% as.data.frame()
  
  # Add gene column
  res$gene <- rownames(res)
  
  # Filter by global padj < 0.05
  # sig <- res[!is.na(res$padj_global) & res$padj_global < 0.05, ]
  # sig <- res[!is.na(res$pvalue) & res$pvalue < 0.05, ]
  # Take top 30 genes with smallest p-values
  top_sig <- res[order(res$pvalue), ]   # order ascending by p-value
  top_sig <- head(top_sig, 30)          # take first 30 rows

  # Print only if any significant genes
  if (nrow(top_sig) > 0) {
    cat("\n=== Comparison:", name, "===\n")
    print(top_sig)
    print(nrow(top_sig))
  }
}

# GO analysis (ORA using hypergeometric test)
library(clusterProfiler)
library(org.Mm.eg.db)  # Mouse annotation
library(enrichplot)
library(GO.db)

top_genes_list <- list()

for (name in names(global_reslog_list)) {
  res <- as.data.frame(global_reslog_list[[name]])
  res$gene <- rownames(res)
  
  # Filter out NA p-values
  sig <- res[!is.na(res$pvalue), ]
  
  # Take top 30 genes by smallest p-value
  top_genes <- head(sig[order(sig$pvalue), "gene"], 30)
  
  # Store in list
  top_genes_list[[name]] <- top_genes
}

background_genes <- rownames(res)  # 245 genes in the filtered dataset

ora_results <- list()

for (name in names(top_genes_list)) {
  gene_symbols <- top_genes_list[[name]]
  gene_symbols_clean <- sub("\\..*$", "", gene_symbols)
  background_genes_clean <- sub("\\..*$", "", background_genes)

  # Convert symbols to Entrez IDs
  entrez_genes <- bitr(gene_symbols_clean, fromType="SYMBOL", 
                       toType="ENTREZID", OrgDb=org.Mm.eg.db)$ENTREZID
  
  bg_entrez <- bitr(background_genes_clean, fromType="SYMBOL", 
                    toType="ENTREZID", OrgDb=org.Mm.eg.db)$ENTREZID
  
  # Run GO-BP enrichment
  # pvalueCutoff works on nominal p-value
  ego <- enrichGO(
    gene = entrez_genes,
    universe = bg_entrez,
    OrgDb = org.Mm.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    minGSSize = 5,
    maxGSSize = 100,
    readable = TRUE
  )
  
  ora_results[[name]] <- ego
}


output_dir <- "reslog_tables"
dir.create(output_dir, showWarnings = FALSE)
for (name in names(global_reslog_list)) {
  res <- as.data.frame(global_reslog_list[[name]])
  
  # Add gene column
  res$gene <- rownames(res)

  file_path <- file.path(output_dir, paste0(name, "_reslog.csv"))
  write.csv(res, file_path, row.names = FALSE)
  cat("Saved:", file_path, "\n")
}





# another attempt using manual hypergeometric test
# Manual ORA function
manualORA <- function(gene_set, background_genes, go_table, p.adjust.method = "BH") {
  # gene_set: vector of genes of interest (e.g., DE genes)
  # background_genes: vector of all genes tested (background)
  # go_table: data.frame with columns:
  #   - GO_term: GO ID or name
  #   - genes_in_term: genes in this GO term (as vector or ";"-separated string)
  
  N <- length(background_genes)
  n <- length(intersect(gene_set, background_genes))
  
  results <- go_table %>%
    rowwise() %>%
    mutate(
      term_genes = list(genes_in_term),   # wrap as list so each row is length 1
      M = sum(term_genes[[1]] %in% background_genes),
      k = sum(term_genes[[1]] %in% gene_set),
      pvalue = ifelse(k > 0, phyper(k-1, M, N-M, n, lower.tail = FALSE), 1)
    ) %>%
    ungroup() %>%
    mutate(padj = p.adjust(pvalue, method = p.adjust.method)) %>%
    filter(k > 0) %>%
    arrange(padj)
  
  return(results)
}

# Get all GO terms for mouse genes
all_go <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys = keys(org.Mm.eg.db, keytype = "ENTREZID"),
  columns = c("GO", "SYMBOL"),
  keytype = "ENTREZID"
)

# Keep only biological process (BP)
all_go <- all_go[all_go$ONTOLOGY == "BP", ]

# Collapse into GO-term table: each row = one GO term, column genes_in_term is ";"-separated
go_table <- all_go %>%
  group_by(GO) %>%
  summarise(genes_in_term = list(unique(ENTREZID)), .groups = "drop") %>%
  rename(GO_term = GO)


ora_results_manual <- list()
for (name in names(top_genes_list)) {
  gene_symbols <- top_genes_list[[name]]
  gene_symbols_clean <- sub("\\..*$", "", gene_symbols)
  background_genes_clean <- sub("\\..*$", "", background_genes)

  # Convert symbols to Entrez IDs
  entrez_genes <- bitr(gene_symbols_clean, fromType="SYMBOL", 
                       toType="ENTREZID", OrgDb=org.Mm.eg.db)$ENTREZID

  bg_entrez <- bitr(background_genes_clean, fromType="SYMBOL", 
                    toType="ENTREZID", OrgDb=org.Mm.eg.db)$ENTREZID

  ora_results_manual[[name]] <- manualORA(entrez_genes, bg_entrez, go_table)
}