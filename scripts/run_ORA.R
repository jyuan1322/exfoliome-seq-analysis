# =============================================================================
# run_ORA.R
# -----------------------------------------------------------------------------
# Purpose:
#   Run Over-Representation Analysis (ORA) — a hypergeometric test for GO
#   Biological Process term enrichment — on the significant genes from the
#   "acute_infection" comparison produced by process_foliome-seq.R.
#
#   Rather than using clusterProfiler's built-in enrichGO(), this script
#   implements a MANUAL hypergeometric test so that GO terms can be
#   restricted to specific depths ("levels") of the GO DAG (computed via
#   shortest-path distance from the BP root), and to a specific GO subtree
#   (terms under "response to stimulus", GO:0050896). This gives more
#   interpretable, comparably-sized terms than testing the entire GO graph
#   at once.
#
# Inputs:
#   - results/deseq2_res_tables_filter10_minsubj2_displocal/acute_infection_res.csv
#     (output of process_foliome-seq.R for the "acute_infection" comparison)
#
# Outputs (written to current working directory):
#   - acute_infection_manual_ora_<level>.csv  : ORA results for each GO depth
#                                                level tested (depths 1 through
#                                                the max level under the
#                                                "response to stimulus" subtree)
#   - acute_infection_manual_ora_top15_level5.pdf : dot plot of the top 15
#                                                     enriched terms from the
#                                                     LAST level tested in the
#                                                     loop below (level 5,
#                                                     since the loop iterates
#                                                     through all levels found
#                                                     and `ora_res`/`ora` retain
#                                                     only the final iteration)
#
# Dependencies: utils.R (plot_top_go()), DESeq2, apeglm, clusterProfiler,
#   org.Mm.eg.db, enrichplot, GO.db, AnnotationDbi, pbapply, igraph, dplyr
#
# Run order: depends on process_foliome-seq.R having been run first (reads
#   its "acute_infection_res.csv" output). Independent of plot_heatmap.R.
# =============================================================================

library(ggplot2)
library(DESeq2)
library(apeglm)
library(dplyr)
source("utils.R")

library(clusterProfiler)
library(org.Mm.eg.db)  # Mouse gene annotation database
library(enrichplot)
library(GO.db)
library(AnnotationDbi)
library(pbapply)
library(igraph)  # used to build/traverse the GO DAG as a graph

# -----------------------------------------------------------------------------
# Load DE results for the acute_infection comparison
# -----------------------------------------------------------------------------
working_dir <- "results/deseq2_res_tables_filter10_minsubj2_displocal"
filename <- file.path(working_dir, "acute_infection_res.csv")
res <- read.csv(filename, header = TRUE, stringsAsFactors = FALSE)
rownames(res) <- res$gene


# -----------------------------------------------------------------------------
# Manual ORA method
# -----------------------------------------------------------------------------
# A from-scratch implementation of GO over-representation analysis using the
# hypergeometric test, equivalent in principle to clusterProfiler::enrichGO()
# but giving direct control over which GO terms are tested (here: terms at a
# specific DAG depth, restricted to a subtree of interest).
#
# For each GO term, the test asks: "given the background gene universe, is
# this term significantly over-represented among our significant genes
# compared to what we'd expect by chance?" This is the classic urn model:
#   - N = total genes in background (population size)
#   - n = number of significant genes (sample size, drawn without replacement)
#   - M = number of background genes annotated to this GO term
#   - k = number of significant genes annotated to this GO term
# phyper(k-1, M, N-M, n, lower.tail=FALSE) gives P(draw >= k successes).
#
# Inputs:
#   entrez_genes  - ENTREZIDs of significant/foreground genes
#   bg_entrez     - ENTREZIDs of the full background gene universe
#   go2gene_list  - named list, GO term ID -> vector of annotated ENTREZIDs
# Returns:
#   data.frame with one row per tested GO term (terms with < 3 overlapping
#   genes are skipped), including raw p-value, BH-adjusted p-value, fold
#   enrichment, and the overlapping gene symbols.
run_manual_ORA <- function(entrez_genes, bg_entrez, go2gene_list) {
  # Population size (total background)
  N <- length(bg_entrez)
  # Sample size (test gene set)
  n <- length(entrez_genes)

  # Iterate through GO terms
  ora_results <- lapply(names(go2gene_list), function(goid) {
    term_genes <- intersect(go2gene_list[[goid]], bg_entrez)
    M <- length(term_genes)  # background genes annotated to this term
    k <- sum(entrez_genes %in% term_genes)  # significant genes annotated to this term
    k_genes <- intersect(entrez_genes, term_genes)

    # Skip terms with too little overlap to be statistically meaningful
    if (k < 3) return(NULL)

    # Convert overlapping ENTREZIDs back to gene symbols for reporting
    k_genes <- mapIds(
      org.Mm.eg.db,          # organism DB
      keys = k_genes,        # Entrez IDs
      column = "SYMBOL",     # target type
      keytype = "ENTREZID",  # source type
      multiVals = "first"    # if multiple matches, take first
    )

    # Hypergeometric test, upper tail (probability of seeing >= k successes
    # by chance, i.e. testing for over-representation, not under-representation)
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
  # Handle the case where no terms had sufficient overlap
  if (is.null(ora_results) || nrow(ora_results) == 0) {
    message("No overlapping GO terms found between input genes and background.")
    return(NULL)
  }
  # Multiple testing correction across all tested terms (Benjamini-Hochberg)
  ora_results$p.adjust <- p.adjust(ora_results$pvalue, method = "BH")
  # Fold enrichment = (fraction of sig genes in term) / (fraction of background in term)
  ora_results$FoldEnrichment <- (ora_results$Count / n) / (ora_results$M / N)
  # Add human-readable GO term names
  ora_results$Term <- Term(GOTERM[ora_results$GOID])
  # Return sorted by adjusted p-value (most significant first)
  return(ora_results[order(ora_results$p.adjust), ])
}

# -----------------------------------------------------------------------------
# Reconstruct the GO Biological Process DAG to compute exact term depths
# -----------------------------------------------------------------------------
# GO terms don't have a single canonical "level" - depth depends on path from
# root. Here we compute depth as the shortest-path distance from the BP
# ontology root (GO:0008150, "biological_process") to each term, by building
# a directed graph of parent -> child relationships and running a graph
# distance calculation.

# Extract all parent relationships (BP only) - GOBPPARENTS maps each GO term
# to its direct parent term(s) in the Biological Process ontology.
parents <- as.list(GOBPPARENTS)

# Create edge list: parent -> child, suitable for igraph::graph_from_data_frame
edges <- do.call(rbind, lapply(names(parents), function(child) {
  if (length(parents[[child]]) > 0) {
    data.frame(
      parent = unname(parents[[child]]),
      child = child,
      stringsAsFactors = FALSE
    )
  }
}))

# Build directed graph representing the full BP ontology DAG
g <- graph_from_data_frame(edges, directed = TRUE)

# Root of the BP ontology ("biological_process")
root <- "GO:0008150"

# Shortest-path distance from root to every other node = term "level"/depth
distances <- distances(g, v = root, to = V(g), mode = "out")

# Convert unreachable nodes (Inf, i.e. not connected from root) to NA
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

# -----------------------------------------------------------------------------
# Restrict candidate GO terms to the "response to stimulus" subtree
# -----------------------------------------------------------------------------
# We only want to test GO terms that are biologically relevant to an immune/
# infection response context, rather than the entire BP ontology. GO:0050896
# ("response to stimulus") is a broad ancestor term covering immune,
# inflammatory, and stress response pathways; subcomponent() with mode="out"
# from this term retrieves all of its descendants in the DAG.
#
# Earlier exploratory attempts at narrower starting points are commented out
# below for reference (GO:0006955 = "immune response", tested at levels 4-5).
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


# -----------------------------------------------------------------------------
# Prepare significant genes (foreground) and background gene universe
# -----------------------------------------------------------------------------
# Filter out genes with NA p-values (failed DESeq2 testing, e.g. extreme
# outliers or all-zero counts)
sig <- res[!is.na(res$pvalue), ]

# NOTE: significance here uses the per-comparison `padj` column (DESeq2's
# standard BH-corrected p-value for this contrast alone), NOT the
# `padj_global` column computed in process_foliome-seq.R across all three
# comparisons. This is a narrower, comparison-specific significance
# threshold than what's used for the main DE result tables/plots.
gene_symbols <- res[!is.na(res$padj) & res$padj < 0.05, "gene"]
background_genes <- rownames(res)  # all genes retained after filtering (the full tested universe)

# Some gene symbols represent ambiguous/merged probe groups (e.g.
# "Defa24.Defa30") containing a "." - these can't be cleanly mapped to a
# single Entrez ID, so they're excluded from the ORA gene sets.
gene_symbols_clean <- gene_symbols[!grepl("\\.", gene_symbols)]
background_genes_clean <- background_genes[!grepl("\\.", background_genes)]

# Convert gene symbols to Entrez IDs (required for GO annotation lookups)
mapped <- bitr(gene_symbols_clean, fromType="SYMBOL",
                      toType="ENTREZID", OrgDb=org.Mm.eg.db)
entrez_genes <- mapped$ENTREZID
missing_genes <- setdiff(gene_symbols_clean, mapped$SYMBOL)
print(paste0("missing: ", missing_genes))  # symbols that failed to map - inspect if this list is large

mapped <- bitr(background_genes_clean, fromType="SYMBOL",
                  toType="ENTREZID", OrgDb=org.Mm.eg.db)
bg_entrez <- mapped$ENTREZID
missing_genes <- setdiff(background_genes_clean, mapped$SYMBOL)
print(paste0("missing: ", missing_genes))

# -----------------------------------------------------------------------------
# Manually curated exclusion list
# -----------------------------------------------------------------------------
# GO terms (by name) to exclude from level-5 testing even if they pass the
# subtree/depth filters above. These were identified as biologically
# off-topic for this infection-response analysis (e.g. neuronal, cardiac,
# renal, developmental processes) that happened to fall under the
# "response to stimulus" subtree at this depth, and would otherwise dilute
# or distract from the infection-relevant enrichment results.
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

# -----------------------------------------------------------------------------
# Run ORA at each GO depth level present in the filtered subtree, and write
# one results CSV per level
# -----------------------------------------------------------------------------
# NOTE: go_levels_to_test was filtered to level == 5 only (see above), so in
# practice this loop runs for i = 1 to 5, but only i = 5 will have any rows
# in go_terms_list (other levels will produce an empty go2gene_list and the
# iteration will be skipped via `next`). This loop structure was likely
# written to generalize to testing multiple levels at once; currently only
# level 5 is active given the upstream filtering.
for(i in 1:max(go_levels_to_test$level)) {
  go_terms_list <- go_levels_to_test[!is.na(go_levels_to_test$level) & go_levels_to_test$level == i, "GOID"]

  # Map each candidate GO term to its annotated genes (Entrez IDs), including
  # genes annotated via "is_a"/"part_of" relationships down the hierarchy
  # (GOALL keytype includes inherited annotations from descendant terms).
  go2gene <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys = go_terms_list,
    columns = "ENTREZID",
    keytype = "GOALL"
  )
  # List format: GO term ID -> vector of annotated genes
  go2gene_list <- split(go2gene$ENTREZID, go2gene$GOALL)
  # Map GOID to human-readable term name for filtering against exclude_terms
  go_names <- Term(GOTERM[names(go2gene_list)])
  # Drop manually excluded (biologically off-topic) GO terms
  go2gene_list <- go2gene_list[ !(go_names %in% exclude_terms) ]

  ora_res <- run_manual_ORA(entrez_genes, bg_entrez, go2gene_list)
  if (is.null(ora_res)) { next }  # skip writing output if no terms had sufficient overlap

  filename <- paste0("acute_infection", "_manual_ora_", i, ".csv")
  write.csv(ora_res, file = filename, row.names = FALSE)
}

# -----------------------------------------------------------------------------
# Plot top enriched terms (dot plot)
# -----------------------------------------------------------------------------
# `ora_res` here retains its value from the FINAL loop iteration above
# (level 5, since lower levels are skipped via `next`). plot_top_go() (see
# utils.R) selects the top 15 terms by nominal p-value and plots gene count
# vs term, with dot size = fold enrichment and dot color = -log10(adj p-value).
ora <- ora_res
ora_p <- plot_top_go(ora, n = 15)
ggsave("acute_infection_manual_ora_top15_level5.pdf", plot = ora_p, width = 20, height = 10)
