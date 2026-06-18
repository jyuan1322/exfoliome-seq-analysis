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

foli_data <- read.table("foli_counts.tsv", sep = "\t", header = TRUE, row.names = 1)
meta_data <- read.table("foli.tsv", sep = "\t", header = TRUE, row.names = 1)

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
ggsave("elbow_plot_filtering.pdf", plot = p, width = 6, height = 4)

# genes are kept if they have at least 5 counts in any one sample in at least 2 subjects
result <- filter_genes_by_subjects(
  seqtab = foli_data,
  meta_data = meta_data,
  subject_col = "mouse",
  count_thresh = 5, # 10, 20
  min_subjects = 2
)

filtered_foli_data <- result$counts
filtered_meta <- result$metadata
# meta_data <- filtered_meta
filtered_foli_data <- filtered_foli_data[rownames(meta_data), ]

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
# Default:
# dds <- DESeq(dds) # This runs the below with fitType="parametric" by default
# Option 1: fittype = "mean", a single dispersion value for all genes
# Cxcl sig here
# dds <- estimateSizeFactors(dds)
# dds <- estimateDispersions(dds, fitType="mean")    # Or custom dispersions
# dds <- nbinomWaldTest(dds)
# Option 2: fittype = "local" (70 genes, but no Cxcl3 sig in acute)
# dds <- estimateSizeFactors(dds)
# dds <- estimateDispersions(dds, fitType="local")    # Or custom dispersions
# dds <- nbinomWaldTest(dds)
# Option 3: use raw gene-wise dispersion estimates without fitting
# dds <- estimateSizeFactors(dds)
# # Step 1: estimate gene-wise dispersions but DO NOT run the MAP step
# dds <- estimateDispersionsGeneEst(dds)
# # Step 2: force DESeq2 to use the raw gene-wise dispersions
# mcols(dds)$dispersion <- mcols(dds)$dispGeneEst
# # Optional: ensure no fitted curve used
# dispersionFunction(dds) <- function(mu) rep(1, length(mu))
# # Then run testing with your assigned dispersions
# dds <- nbinomWaldTest(dds)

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
}
# plot gene dispersions vs fold change
gene_disp <- dispersions(dds)
res <- global_reslog_list[["acute_infection"]] %>% as.data.frame()
plot_df <- data.frame(
  gene = rownames(res),
  log2FC = res$log2FoldChange,
  nlog10p = -log10(res$pvalue),
  dispersion = gene_disp
)
p <- ggplot(plot_df, aes(x = nlog10p, y = dispersion)) +
  geom_point(alpha = 0.6) +
  theme_minimal() +
  xlab("-Log10 p-value") +
  ylab("Dispersion")
ggsave("gene_dispersion_vs_nlog10pval.pdf", plot = p, width = 6, height = 4)


output_dir <- "reslog_tables_V4"
dir.create(output_dir, showWarnings = FALSE)
for (name in names(global_reslog_list)) {
  res <- as.data.frame(global_reslog_list[[name]])
  
  # Add gene column
  res$gene <- rownames(res)

  file_path <- file.path(output_dir, paste0(name, "_reslog.csv"))
  write.csv(res, file_path, row.names = FALSE)
  cat("Saved:", file_path, "\n")
}

# loop through sig results and print significant genes
output_dir <- "gene_trajectory_plots"
dir.create(output_dir, showWarnings = FALSE)

# check that your pseudocount epsilon is small enough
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
      p <- plot_gene_trajectory(gene, foli_data, meta_data, pseudocount=1e-8)

      # Create a safe filename
      filename <- file.path(output_dir, paste0(name, "_", gene, ".pdf"))
      filename <- gsub("[/: ]", "_", filename)  # remove problematic characters

      # Save the plot as PNG
      ggsave(filename, plot = p, width = 6, height = 4)
    }
  }
}


"""
for (name in names(global_reslog_list)) {
  res <- global_reslog_list[[name]] %>% as.data.frame()

  # Add gene column
  res$gene <- rownames(res)

  # Filter by global padj < 0.05
  sig <- res[!is.na(res$padj_global) & res$padj_global < 0.05, "gene"]
  p <- plot_gene_set_trajectory(sig, filtered_foli_data, meta_data, pseudocount = 1e-8)
  width <- 6
  if(length(sig) > 10) {
    width <- 12
  }
  ggsave(paste0(name, "_gene_mean_summary.pdf"), plot = p, width = width, height = 4)
}
"""

# Suppose your results are named:
# res_colonization, res_acute, res_recovery
# Each has columns: log2FoldChange, padj, rownames = gene names

# Prepare data
df <- data.frame(
  gene = rownames(global_reslog_list$recovery),
  fc_acute    = global_reslog_list$acute_infection[rownames(global_reslog_list$recovery), "log2FoldChange"],
  fc_recovery = global_reslog_list$recovery$log2FoldChange,
  sig_recovery = global_reslog_list$recovery$padj_global < 0.05
)

# Replace NA in significance with FALSE
df$sig_recovery[is.na(df$sig_recovery)] <- FALSE

# Identify top 20 genes by absolute fold change in recovery
top20_genes <- df %>%
  arrange(desc(abs(fc_recovery))) %>%
  slice_head(n = 20) %>%
  pull(gene)

# Scatter plot
p <- ggplot(df, aes(x = fc_acute, y = fc_recovery)) +
  geom_point(aes(color = sig_recovery), alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = "red")) +
  # Label top 20 by magnitude on y-axis
  geom_text_repel(
    data = df %>% filter(gene %in% top20_genes),
    aes(label = gene),
    size = 3,
    max.overlaps = 20
  ) +
  theme_bw(base_size = 14) +
  labs(
    x = "log2 Fold Change (Acute)",
    y = "log2 Fold Change (Recovery)",
    color = "Significant in Recovery"
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black")

ggsave("recovery_vs_acute_log2FC_scatter.pdf", plot = p, width = 10, height = 8)












# GO analysis (ORA using hypergeometric test)
library(clusterProfiler)
library(org.Mm.eg.db)  # Mouse annotation
library(enrichplot)
library(GO.db)
"""
top_genes_list <- list()

for (name in names(global_reslog_list)) {
  res <- as.data.frame(global_reslog_list[[name]])
  res$gene <- rownames(res)
  
  # Filter out NA p-values
  sig <- res[!is.na(res$pvalue), ]
  
  # Take top 30 genes by smallest p-value
  # top_genes <- head(sig[order(sig$pvalue), "gene"], 30)
  # Take sig genes with relaxed cutoff
  top_genes <- res[!is.na(res$pvalue) & res$pvalue < 0.05, "gene"]
  
  # Store in list
  top_genes_list[[name]] <- top_genes
}

background_genes <- rownames(res)  # 245 genes in the filtered dataset

ora_results <- list()

for (name in names(top_genes_list)) {
  gene_symbols <- top_genes_list[[name]]
  gene_symbols_clean <- gene_symbols[!grepl("\\.", gene_symbols)]
  background_genes_clean <- background_genes[!grepl("\\.", background_genes)]

  # Convert symbols to Entrez IDs
  mapped <- bitr(gene_symbols_clean, fromType="SYMBOL", 
                       toType="ENTREZID", OrgDb=org.Mm.eg.db)
  entrez_genes <- mapped$ENTREZID
  missing_genes <- setdiff(gene_symbols_clean, mapped$SYMBOL)
  print(paste0("missing: ", missing_genes))
  mapped <- bitr(background_genes_clean, fromType="SYMBOL", 
                    toType="ENTREZID", OrgDb=org.Mm.eg.db)
  bg_entrez <- mapped$ENTREZID
  missing_genes <- setdiff(background_genes_clean, mapped$SYMBOL)
  print(paste0("missing: ", missing_genes))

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
for (contrast in names(ora_results)) {
  df <- ora_results[[contrast]]@result
  filename <- paste0(contrast, "_ora_results.csv")
  write.csv(df, file = filename, row.names = FALSE)
}
"""

"""
# -----------------------------------------
# GO analysis (GSEA)
# -----------------------------------------

gsea_results <- list()

for (name in names(global_reslog_list)) {
  res <- as.data.frame(global_reslog_list[[name]])
  res$gene <- rownames(res)

  # Remove rows with NA p-values or log2FC
  res <- res[!is.na(res$pvalue) & !is.na(res$log2FoldChange), ]

  # Remove genes with periods in the symbol
  gene_symbols_clean <- res$gene[!grepl("\\.", res$gene)]
  res <- res[res$gene %in% gene_symbols_clean, ]

  # Convert gene symbols to Entrez IDs
  mapped <- bitr(res$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Mm.eg.db)
  res_mapped <- merge(res, mapped, by.x="gene", by.y="SYMBOL")

  # Create signed rank metric: sign(log2FC) * -log10(pvalue)
  res_mapped <- res_mapped %>%
    mutate(rank_metric = sign(log2FoldChange) * -log10(pvalue))

  # Build named vector for GSEA
  gene_ranks <- res_mapped$rank_metric
  names(gene_ranks) <- res_mapped$ENTREZID
  gene_ranks <- sort(gene_ranks, decreasing = TRUE)  # largest first

  # Run GSEA
  gsea <- gseGO(
    geneList = gene_ranks,
    OrgDb = org.Mm.eg.db,
    ont = "BP",
    minGSSize = 5,
    maxGSSize = 100,
    pvalueCutoff = 1.0,
    pAdjustMethod = "BH",
    verbose = TRUE,
    keyType = "ENTREZID"
  )

  gsea_results[[name]] <- gsea
}

# Export results
for (contrast in names(gsea_results)) {
  df <- gsea_results[[contrast]]@result
  filename <- paste0(contrast, "_gsea_results.csv")
  write.csv(df, file = filename, row.names = FALSE)
}
"""


"""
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
"""


# ------ Manual ORA method ------

# run hypergeometric test
# Input: 
# entrez_genes = your significant genes (ENTREZIDs)
# bg_entrez = background genes (ENTREZIDs)
run_manual_ORA <- function(entrez_genes, bg_entrez, go2gene_list) {
  # Population size (total background)
  N <- length(bg_entrez)
  # Sample size (test gene set)
  n <- length(entrez_genes)
  
  # Iterate through GO terms
  ora_results <- lapply(names(go2gene_list), function(goid) {
    term_genes <- intersect(go2gene_list[[goid]], bg_entrez)
    M <- length(term_genes)  # background genes in this term
    k <- sum(entrez_genes %in% term_genes)  # input genes in this term
    k_genes <- intersect(entrez_genes, term_genes)
    
    # Skip if no overlap
    if (k < 3) return(NULL)
    
    # if(length(k_genes) > 0) {
    k_genes <- mapIds(
      org.Mm.eg.db,          # organism DB
      keys = k_genes,     # Entrez IDs
      column = "SYMBOL",     # target type
      keytype = "ENTREZID",  # source type
      multiVals = "first"    # if multiple matches, take first
    )
    # }
    
    # Hypergeometric test (upper tail)
    pval <- phyper(k - 1, M, N - M, n, lower.tail = FALSE)
    
    data.frame(
      GOID = goid,
      Count = k,
      M = M,
      pvalue = pval,
      Genes = paste(k_genes, collapse = "/"),
      stringsAsFactors = FALSE
    )
  })
  
  # Combine into a single data.frame
  ora_results <- do.call(rbind, ora_results) 
  # Handle the case where no terms were enriched
  if (is.null(ora_results) || nrow(ora_results) == 0) {
    message("No overlapping GO terms found between input genes and background.")
    return(NULL)
  }
  # Multiple testing correction (Benjamini–Hochberg)
  ora_results$p.adjust <- p.adjust(ora_results$pvalue, method = "BH")
  # Calculate fold enrichment
  ora_results$FoldEnrichment <- (ora_results$Count / n) / (ora_results$M / N)
  # Add term names  
  ora_results$Term <- Term(GOTERM[ora_results$GOID])
  # Return the table
  return(ora_results[order(ora_results$p.adjust), ])
}


# reconstruct the DAG to compute exact levels
library(GO.db)
library(igraph)

# Extract all parent relationships (BP only)
parents <- as.list(GOBPPARENTS)

# Create edge list: parent → child
edges <- do.call(rbind, lapply(names(parents), function(child) {
  if (length(parents[[child]]) > 0) {
    data.frame(
      parent = unname(parents[[child]]),
      child = child,
      stringsAsFactors = FALSE
    )
  }
}))

# Build directed graph
g <- graph_from_data_frame(edges, directed = TRUE)

# Root of BP ontology
root <- "GO:0008150"

distances <- distances(g, v = root, to = V(g), mode = "out")

# Convert INF to NA
distances[is.infinite(distances)] <- NA

# Put into data frame
dmat <- distances(g, v = root, to = V(g), mode = "out")

# Convert to numeric, replace Inf with NA
levels_vec <- as.numeric(dmat[1, ])
levels_vec[is.infinite(levels_vec)] <- NA

go_levels <- data.frame(
  GOID = colnames(dmat),
  level = levels_vec,
  row.names = NULL
)
go_levels <- go_levels[!is.na(go_levels$level), ]

# GO:0006955 = immune response, at level 2. We want to find all level 4 terms under this
"""
level4_under_6955 <- intersect(
  go_levels$GOID[go_levels$level == 4],
  names(subcomponent(g, "GO:0006955", mode = "out"))
)
go_levels_to_test <- go_levels[go_levels$GOID %in% level4_under_6955, ]
level5_under_6955 <- intersect(
  go_levels$GOID[go_levels$level == 5],
  names(subcomponent(g, "GO:0006955", mode = "out"))
)
go_levels_to_test <- go_levels[go_levels$GOID %in% level5_under_6955, ]
"""
level5_under_50896 <- intersect(
  go_levels$GOID[go_levels$level == 5],
  names(subcomponent(g, "GO:0050896", mode = "out"))
)
go_levels_to_test <- go_levels[go_levels$GOID %in% level5_under_50896, ]


# level1_terms <- go_levels[!is.na(go_levels$level) & go_levels$level == 1, "GOID"] # 22
# level2_terms <- go_levels[!is.na(go_levels$level) & go_levels$level == 2, "GOID"] # 473
# level3_terms <- go_levels[!is.na(go_levels$level) & go_levels$level == 3, "GOID"] # 3716
# level4_terms <- go_levels[!is.na(go_levels$level) & go_levels$level == 4, "GOID"] # 7925
# level5_terms <- go_levels[!is.na(go_levels$level) & go_levels$level == 5, "GOID"] # 7856
# extract genes from each go term
library(org.Mm.eg.db)

# prepare genes of interest and background
res <- as.data.frame(global_reslog_list[["acute_infection"]])
res$gene <- rownames(res)

# Filter out NA p-values
sig <- res[!is.na(res$pvalue), ]
# Take sig genes with relaxed cutoff
# gene_symbols <- res[!is.na(res$pvalue) & res$pvalue < 0.05, "gene"]
gene_symbols <- res[!is.na(res$padj) & res$padj < 0.05, "gene"]
# gene_symbols <- res[!is.na(res$padj_global) & res$padj_global < 0.05, "gene"]
background_genes <- rownames(res)  # 245 genes in the filtered dataset
gene_symbols_clean <- gene_symbols[!grepl("\\.", gene_symbols)]
background_genes_clean <- background_genes[!grepl("\\.", background_genes)]
# 77 in gene_symbols_clean, 174 in background_genes_clean

# Convert symbols to Entrez IDs
mapped <- bitr(gene_symbols_clean, fromType="SYMBOL", 
                      toType="ENTREZID", OrgDb=org.Mm.eg.db)
entrez_genes <- mapped$ENTREZID
missing_genes <- setdiff(gene_symbols_clean, mapped$SYMBOL)
print(paste0("missing: ", missing_genes))
mapped <- bitr(background_genes_clean, fromType="SYMBOL", 
                  toType="ENTREZID", OrgDb=org.Mm.eg.db)
bg_entrez <- mapped$ENTREZID
missing_genes <- setdiff(background_genes_clean, mapped$SYMBOL)
print(paste0("missing: ", missing_genes))

# for level 5
exclude_terms <- c(
  "liver development",
  "regulation of neuron apoptotic process",
  "neuron apoptotic process",
  "positive regulation of mononuclear cell proliferation",
  "regulation of nuclear division",
  "heart contraction",
  "regulation of heart contraction",
  "myeloid cell apoptotic process",
  "regulation of myeloid cell apoptotic process",
  "negative regulation of myeloid cell apoptotic process",
  "positive regulation of nuclear division",
  "metanephros development",
  "striated muscle contraction",
  "neuron projection development",
  "regulation of muscle contraction",
  "negative regulation of neuron apoptotic process",
  "astrocyte development",
  "kidney epithelium development",
  "gliogenesis",
  "generation of neurons",
  "neuroinflammatory response",
  "astrocyte differentiation",
  "chordate embryonic development"
)
# Filter for level 4 (remove NAs)
for(i in 1:max(go_levels_to_test$level)) {
  go_terms_list <- go_levels_to_test[!is.na(go_levels_to_test$level) & go_levels_to_test$level == i, "GOID"]

  # Extract genes annotated to terms of the given level
  go2gene <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys = go_terms_list,
    columns = "ENTREZID",
    keytype = "GOALL"
  )
  # List format: GO term to vector of genes
  go2gene_list <- split(go2gene$ENTREZID, go2gene$GOALL)
  # map GOID to term name
  go_names <- Term(GOTERM[names(go2gene_list)])
  # drop GO terms where the name is in exclude list
  go2gene_list <- go2gene_list[ !(go_names %in% exclude_terms) ]
  ora_res <- run_manual_ORA(entrez_genes, bg_entrez, go2gene_list)
  if (is.null(ora_res)) { next }
  filename <- paste0("acute_infection", "_manual_ora_", i, ".csv")
  write.csv(ora_res, file = filename, row.names = FALSE)
}









"""
background_genes <- rownames(res)  # 245 genes in the filtered dataset

ora_results <- list()

for (name in names(top_genes_list)) {
  gene_symbols <- top_genes_list[[name]]
  gene_symbols_clean <- gene_symbols[!grepl("\\.", gene_symbols)]
  background_genes_clean <- background_genes[!grepl("\\.", background_genes)]

  # Convert symbols to Entrez IDs
  mapped <- bitr(gene_symbols_clean, fromType="SYMBOL", 
                       toType="ENTREZID", OrgDb=org.Mm.eg.db)
  entrez_genes <- mapped$ENTREZID
  missing_genes <- setdiff(gene_symbols_clean, mapped$SYMBOL)
  print(paste0("missing: ", missing_genes))
  mapped <- bitr(background_genes_clean, fromType="SYMBOL", 
                    toType="ENTREZID", OrgDb=org.Mm.eg.db)
  bg_entrez <- mapped$ENTREZID
  missing_genes <- setdiff(background_genes_clean, mapped$SYMBOL)
  print(paste0("missing: ", missing_genes))

  ora_res <- run_manual_ORA(entrez_genes, bg_entrez, go2gene_list)

  ora_results[[name]] <- ora_res
}
for (contrast in names(ora_results)) {
  df <- ora_results[[contrast]]
  filename <- paste0(contrast, "_manual_ora_results.csv")
  write.csv(df, file = filename, row.names = FALSE)
}
"""


"""
library(GO.db)
library(AnnotationDbi)

# Get all BP terms
go_info <- AnnotationDbi::select(
  GO.db,
  keys = keys(GO.db),
  columns = c("GOID", "ONTOLOGY"),
  keytype = "GOID"
)
all_bp_terms <- go_info$GOID[go_info$ONTOLOGY == "BP"]

# Compute level using GOBPANCESTOR
getGOlevel2 <- function(go_id) {
  ancestors <- GOBPANCESTOR[[go_id]]
  if (is.null(ancestors)) return(NA)
  return(length(ancestors) + 1)  # +1 for the term itself
}

levels_all <- pbsapply(all_bp_terms, getGOlevel2)
levels_all_df <- data.frame(name = names(levels_all), value = unlist(levels_all))
write.csv(levels_all_df, "GOBP_level_from_ancestor.csv", row.names = FALSE)

# Filter for level 4 (remove NAs)
level3_terms <- all_bp_terms[!is.na(levels_all) & levels_all == 3] # 18
level4_terms <- all_bp_terms[!is.na(levels_all) & levels_all == 4] # 183
level5_terms <- all_bp_terms[!is.na(levels_all) & levels_all == 5] # 457
# try more levels (level 9? see how many pass >= 3 gene members)

go_terms_list <- union(level4_terms, level5_terms)
# go_terms_list <- level4_terms

exclude_terms <- c(
  "regulation of biological process",
  "cellular response to stimulus",
  "response to chemical",
  "cell communication",
  "signaling",
  "response to stress",
  "response to external stimulus",
  "positive regulation of biological process",
  "cellular metabolic process",
  "response to biotic stimulus",
  "defense response",
  "primary metabolic process",
  "macromolecule metabolic process",
  "transport",
  "system process",
  "behavior",
  "digestion",
  "cell cycle",
  "hair cycle",
  "molting cycle",
  "molting cycle process",
  "developmental maturation",
  "head development"
)
"""


'''
top_genes_list <- list()

for (name in names(global_reslog_list)) {
  res <- as.data.frame(global_reslog_list[[name]])
  res$gene <- rownames(res)
  
  # Filter out NA p-values
  sig <- res[!is.na(res$pvalue), ]
  
  # Take top 30 genes by smallest p-value
  # top_genes <- head(sig[order(sig$pvalue), "gene"], 30)
  # Take sig genes with relaxed cutoff
  top_genes <- res[!is.na(res$pvalue) & res$pvalue < 0.05, "gene"]
  
  # Store in list
  top_genes_list[[name]] <- top_genes
}
write_list <- function(lst, file) {
  con <- file(file, "w")
  for (name in names(lst)) {
    cat("##", name, "\n", file = con)
    cat(paste(lst[[name]], collapse = "\n"), "\n\n", file = con)
  }
  close(con)
}
write_list(top_genes_list, "top_genes_nominal_pval_thresh_for_ora.txt")
'''
