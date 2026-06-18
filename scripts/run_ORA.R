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
library(igraph)

working_dir <- "/data/local/jy1008/spatial-cdiff-mcspace/foliome-seq/deseq2_res_tables_filter10_minsubj2_displocal"
filename <- file.path(working_dir, "acute_infection_res.csv")
res <- read.csv(filename, header = TRUE, stringsAsFactors = FALSE)
rownames(res) <- res$gene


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

# -------------------------------------------
# Reconstruct the DAG to compute exact levels
# -------------------------------------------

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
# level4_under_6955 <- intersect(
#   go_levels$GOID[go_levels$level == 4],
#   names(subcomponent(g, "GO:0006955", mode = "out"))
# )
# go_levels_to_test <- go_levels[go_levels$GOID %in% level4_under_6955, ]
# level5_under_6955 <- intersect(
#   go_levels$GOID[go_levels$level == 5],
#   names(subcomponent(g, "GO:0006955", mode = "out"))
# )
# go_levels_to_test <- go_levels[go_levels$GOID %in% level5_under_6955, ]

level5_under_50896 <- intersect(
  go_levels$GOID[go_levels$level == 5],
  names(subcomponent(g, "GO:0050896", mode = "out"))
)
go_levels_to_test <- go_levels[go_levels$GOID %in% level5_under_50896, ]


# prepare genes of interest and background
# res <- as.data.frame(global_reslog_list[["acute_infection"]])
# res$gene <- rownames(res)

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


# Example: your ORA results in a data frame named ora
# Columns needed:
# Term, p.adjust, Count, FoldEnrichment
ora <- ora_res
ora_p <- plot_top_go(ora, n = 15)
ggsave("acute_infection_manual_ora_top15_level5.pdf", plot = ora_p, width = 20, height = 10)