# =============================================================================
# plot_heatmap.R
# -----------------------------------------------------------------------------
# Purpose:
#   Visualize gene expression patterns across the infection time course in
#   two complementary ways:
#     1. A heatmap of log-relative-abundance, with genes grouped into curated
#        functional categories (read from heatmap_visual/gene_groups.yml) and
#        ordered by within-group hierarchical clustering.
#     2. A dot plot of log2 fold-change (and significance) per gene across
#        the three DE comparisons (colonization / acute_infection / recovery)
#        from process_foliome-seq.R, again organized by functional group.
#
#   Gene groupings are derived from GO Biological Process terms (selected to
#   be small, non-overlapping, and biologically interpretable), then manually
#   curated and saved to heatmap_visual/gene_groups.yml for reuse.
#
# Inputs:
#   - results/deseq2_res_tables_filter10_minsubj2_displocal/filtered_foli_data.tsv
#     (filtered count matrix, output of process_foliome-seq.R)
#   - data/foli.tsv (sample metadata)
#   - heatmap_visual/gene_groups.yml (manually curated gene -> functional
#     group mapping; see "Gene grouping derivation" section below for how
#     this was originally constructed)
#   - results/deseq2_res_tables_filter10_minsubj2_displocal/{colonization,
#     acute_infection,recovery}_res.csv (DE result tables, output of
#     process_foliome-seq.R)
#
# Outputs (written to current working directory):
#   - foliseq_heatmap.pdf            : grouped heatmap of log-rel-abundance
#                                       by time point, annotated by gene group
#   - foliseq_displocal_sigdotplot.pdf : dot plot of log2FC across the three
#                                         DE comparisons, with dot size =
#                                         significance and a group color strip
#
# Dependencies: utils.R (not directly used here but loaded for consistency
#   with the rest of the pipeline... NOTE: this script doesn't actually
#   source utils.R - confirm whether any helper functions are needed),
#   org.Mm.eg.db, GO.db, AnnotationDbi, igraph, pheatmap, viridisLite, dplyr,
#   tidyr, ggplot2, yaml, ggnewscale, tibble
#
# Run order: depends on process_foliome-seq.R having been run first (reads
#   its filtered count matrix and DE result tables). Independent of run_ORA.R.
# =============================================================================

library(org.Mm.eg.db)
library(GO.db)
library(AnnotationDbi)
library(igraph)
library(pheatmap)
library(viridisLite)
library(dplyr)
library(tidyr)
library(ggplot2)

# -----------------------------------------------------------------------------
# Load filtered count data and metadata (output of process_foliome-seq.R)
# -----------------------------------------------------------------------------
input_dir <- "results/deseq2_res_tables_filter10_minsubj2_displocal"
filtered_foli_data <- read.table(file.path(input_dir, "filtered_foli_data.tsv"),
                                 header = TRUE, row.names = 1, check.names = FALSE)
gene_names <- colnames(filtered_foli_data)

meta_data <- read.table("data/foli.tsv", sep = "\t", header = TRUE, row.names = 1)

# Apply the same sample exclusion as process_foliome-seq.R (mouse 2F at day
# 19/time code "210" only) so that metadata rows stay aligned with the
# filtered count matrix, which was generated under the same exclusion.
meta_data <- meta_data[
  !(meta_data$mouse == "2F" &
    meta_data$time == "210"),
]
# Sanity check: filtered_foli_data and meta_data must have identical sample
# ordering for downstream operations (mean aggregation, plotting, etc.) to
# line up correctly. Prints TRUE/FALSE to console - if FALSE, stop and
# investigate before proceeding.
identical(rownames(filtered_foli_data), rownames(meta_data))

# Map raw time codes to study-day integers (same mapping as process_foliome-seq.R)
meta_data <- meta_data %>%
  mutate(time_days = recode(as.character(time),
                            "121" = 1,
                            "124" = 3,
                            "129" = 8,
                            "205" = 14,
                            "207" = 16,
                            "210" = 19,
                            "214" = 23))

meta_data$time_factor <- factor(meta_data$time_days,
                                levels = c(1, 3, 8, 14, 16, 19, 23))
meta_data$mouse <- factor(meta_data$mouse)


# =============================================================================
# Gene grouping derivation
# -----------------------------------------------------------------------------
# The functions below build a small set of biologically interpretable,
# minimally-overlapping GO term groups to organize genes for the heatmap and
# dot plot. This was the EXPLORATORY process originally used to derive the
# gene -> group assignments now hardcoded in heatmap_visual/gene_groups.yml
# (loaded further below). The function definitions and calls here are kept
# for reference/reproducibility, but the actual grouping used for plotting
# comes from the YAML file, which reflects manual curation on top of this
# automated starting point.
# =============================================================================

# get_pathways(): build a depth ("level") annotation for every GO Biological
# Process term, where level = shortest-path distance from the BP root
# (GO:0008150). Optionally restrict to terms under "response to stimulus"
# (GO:0050896), since this analysis is focused on immune/infection biology.
get_pathways <- function(filter_immune=FALSE) {

    # Extract all parent relationships (BP only)
    parents <- as.list(GOBPPARENTS)

    # Create edge list: parent --> child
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

    # Restrict to pathways under "response to stimulus" (GO:0050896) if requested
    if(filter_immune) {
        resp_terms <- names(subcomponent(g, "GO:0050896", mode="out"))
        go_levels <- go_levels[go_levels$GOID %in% resp_terms, ]
    }
    return(go_levels)
}

# Restrict candidate GO terms to the immune/response-to-stimulus subtree
pathways <- get_pathways(filter_immune=TRUE)

# get_gene_matrix_at_GO_level(): build a binary (GO term x gene) incidence
# matrix for all GO terms at a given depth `path_level`, restricted to the
# gene set of interest (gene_names). 1 = gene is annotated to that GO term.
get_gene_matrix_at_GO_level <- function(gene_names, path_level=5) {
    pathways_level <- pathways[pathways$level == path_level, ]
    go_terms_list <- pathways_level$GOID

    # Map each candidate GO term to its annotated genes (including inherited
    # annotations from descendant terms, via GOALL)
    go2gene_df <- AnnotationDbi::select(
        org.Mm.eg.db,
        keys = go_terms_list,
        columns = "SYMBOL",
        keytype = "GOALL"
    )
    go2gene_df <- go2gene_df[go2gene_df$SYMBOL %in% gene_names, ]

    # Build the binary matrix: rows = GO terms, columns = genes
    gene_matrix <- matrix(
        0,
        nrow = length(unique(go2gene_df$GOALL)),
        ncol = length(gene_names),
        dimnames = list(unique(go2gene_df$GOALL), gene_names)
    )

    # Fill in 1s for each (GO term, gene) annotation pair
    for (i in seq_len(nrow(go2gene_df))) {
        go <- go2gene_df$GOALL[i]
        gene <- go2gene_df$SYMBOL[i]
        if (gene %in% gene_names) {
            gene_matrix[go, gene] <- 1
        }
    }

    gene_matrix_df <- as.data.frame(gene_matrix)
    gene_matrix_df <- gene_matrix_df[, order(names(gene_matrix_df))]
}

# select_nonoverlapping_pathways(): greedy set-cover-style selection of GO
# terms that together cover as many genes as possible with minimal overlap.
# Repeatedly picks the GO term covering the most still-uncovered genes,
# assigns those genes to it, and removes them from the uncovered pool. Any
# genes left uncovered after `max_pathways` iterations are bucketed into
# an "other" group. This produces a small number of mutually-exclusive,
# interpretable gene groups instead of genes being assigned to many
# overlapping GO terms simultaneously.
select_nonoverlapping_pathways <- function(gene_matrix, max_pathways = 10) {
  # gene_matrix: rows = pathways, cols = genes, 0/1
  uncovered_genes <- colnames(gene_matrix)
  selected_pathways <- c()
  pathway_genes <- list()

  mat <- gene_matrix  # make a copy

  for (i in seq_len(max_pathways)) {
    # Compute how many remaining uncovered genes each pathway would cover
    coverage <- rowSums(mat[, uncovered_genes, drop = FALSE])

    if (all(coverage == 0)) break  # no pathway covers any remaining gene

    # Greedily pick the pathway covering the most uncovered genes
    best_path <- names(which.max(coverage))
    selected_pathways <- c(selected_pathways, best_path)

    # Assign the genes covered by this pathway, then remove them from the pool
    assigned_genes <- uncovered_genes[mat[best_path, uncovered_genes] == 1]
    pathway_genes[[best_path]] <- assigned_genes

    uncovered_genes <- setdiff(uncovered_genes, assigned_genes)
  }

  # Any genes never covered by a selected pathway go into "other"
  if (length(uncovered_genes) > 0) {
    pathway_genes[["other"]] <- uncovered_genes
  }

  return(pathway_genes)
}

# ---- Example application of the above (kept for reference/reproducibility) ----
# Build a gene x GO-term incidence matrix at depth 3, then greedily select up
# to 4 non-overlapping covering pathways.
gene_matrix_df <- get_gene_matrix_at_GO_level(gene_names, path_level=3)
result <- select_nonoverlapping_pathways(gene_matrix_df, max_pathways = 4)
# Convert GO IDs to human-readable term names (skip the "other" bucket)
names(result)[names(result) != "other"] <- Term(GOTERM[names(result)[names(result) != "other"]])

# Recursive refinement: take genes assigned to "response to external biotic
# stimulus" at level 3, and further subdivide them using level-5 terms. This
# produces a finer-grained breakdown within that broader category.
response_genes <- result[["response to external biotic stimulus"]]
gene_matrix_df_resp <- get_gene_matrix_at_GO_level(response_genes, path_level=5)
result_resp <- select_nonoverlapping_pathways(gene_matrix_df_resp, max_pathways=4)
names(result_resp)[names(result_resp) != "other"] <- Term(GOTERM[names(result_resp)[names(result_resp) != "other"]])

# The final hardcoded gene_groups list (originally derived from inspecting
# `result`/`result_resp` above and manually curating/relabeling groups) was
# saved out via write_yaml(gene_groups, "gene_groups.yml") and now lives at
# heatmap_visual/gene_groups.yml, loaded fresh below. The literal list is no
# longer reconstructed here each run - this comment documents how it came to be.

# -----------------------------------------------------------------------------
# Load the curated gene -> functional group mapping
# -----------------------------------------------------------------------------
library(yaml)
gene_groups <- read_yaml("heatmap_visual/gene_groups.yml")
str(gene_groups)  # quick console check of the loaded structure


# =============================================================================
# Heatmap 1: grouped heatmap of log-relative-abundance over time
# =============================================================================

# Convert counts to within-sample relative abundance, then log10-transform
# with a small pseudocount to avoid log(0).
pseudocount <- 1e-6
rel_abund <- sweep(filtered_foli_data, 1, rowSums(filtered_foli_data), "/")
log_rel <- log10(rel_abund + pseudocount)

# Attach sample metadata needed for aggregation
log_rel$time_factor <- meta_data$time_factor
log_rel$mouse <- meta_data$mouse

# Average log-relative-abundance across mice within each timepoint, so the
# heatmap shows one summary column per timepoint rather than per sample.
agg <- log_rel %>%
    group_by(time_factor) %>%
    summarise(across(where(is.numeric), mean)) %>%
    ungroup() %>% as.data.frame()
rownames(agg) <- agg$time_factor
agg$time_factor <- NULL

# Order genes (columns) by their curated functional group membership
flat_genes <- unlist(gene_groups)
flat_genes <- flat_genes[flat_genes %in% colnames(agg)]
agg <- agg[, flat_genes]
gene_ann <- data.frame(
    Group = rep(names(gene_groups), lengths(gene_groups))
)
rownames(gene_ann) <- flat_genes

# Within each functional group, hierarchically cluster genes by their
# time-course pattern (rather than leaving them in arbitrary/alphabetical
# order), so visually similar trajectories sit near each other on the heatmap.
mat <- t(agg)  # genes x timepoints
mat_grouped <- do.call(rbind, lapply(names(gene_groups), function(gname) {
    genes <- gene_groups[[gname]]
    genes <- genes[genes %in% rownames(mat)]
    if(length(genes) == 0) return(NULL)

    submat <- mat[genes, , drop = FALSE]
    # Cluster genes within this group by Euclidean distance over timepoints
    hc <- hclust(dist(submat))
    submat <- submat[hc$order, , drop=FALSE]

    submat
}))
# Recompute gene order / group annotation to match the newly clustered order
flat_genes <- rownames(mat_grouped)
gene_ann <- data.frame(
    Group = rep(names(gene_groups), sapply(gene_groups, function(g) sum(g %in% flat_genes)))
)
rownames(gene_ann) <- flat_genes

# Compute row positions where group boundaries fall, to draw visual gaps
# between functional groups in the heatmap (pheatmap's gaps_row argument)
group_sizes <- sapply(gene_groups, function(g) sum(g %in% rownames(mat_grouped)))
row_gaps <- cumsum(group_sizes)[-length(group_sizes)]

# -----------------------------------------------------------------------------
# Color scale: explicitly map exact zero (no detected expression) to gray,
# distinct from the white-to-green gradient used for nonzero log-abundance
# values. This visually distinguishes "truly absent" from "present but low".
# -----------------------------------------------------------------------------
min_val <- min(mat_grouped, na.rm = TRUE)
max_val <- max(mat_grouped, na.rm = TRUE)

# Ensure 0 is explicitly included as its own break point
breaks <- c(
    0,
    seq(min_val, max_val, length.out = 100)[-1]
)
cols <- c(
    "gray80",                             # exactly zero
    colorRampPalette(c("white", "darkgreen"))(length(breaks) - 2)
)

# Preview heatmap WITHOUT group annotation/gaps, columns and rows both
# clustered freely (i.e. not yet organized by functional group) - useful as
# a quick sanity check / alternative view before the final grouped version.
p <- pheatmap(
    t(agg),
    cluster_cols = FALSE,
    cluster_rows = TRUE,
    scale = "none",
    fontsize = 5,
    color = cols,
    width=12,
    height=24,
    units="in",
    res = 300
)
print(p)

# Final heatmap: rows ordered by functional group (with visual gaps between
# groups) and within-group clustering applied above; columns (timepoints)
# kept in chronological order (cluster_cols = FALSE). This is the version
# saved to file.
p <- pheatmap(
    mat_grouped,
    annotation_row = gene_ann,
    cluster_cols = FALSE,
    cluster_rows = FALSE,
    scale = "none",
    fontsize = 9,
    gaps_row = row_gaps,
    color = cols,
    filename = "foliseq_heatmap.pdf",
    width=12,
    height=16,
    units="in",
    res = 300
)
print(p)


# =============================================================================
# Heatmap 2 (dot plot): log2 fold-change across DE comparisons, by gene group
# =============================================================================

# Load DE result tables from process_foliome-seq.R for all three comparisons
col_res <- read.csv(file.path(input_dir, "colonization_res.csv"),
                              header = TRUE, check.names = FALSE)
acu_res <- read.csv(file.path(input_dir, "acute_infection_res.csv"),
                              header = TRUE, check.names = FALSE)
rec_res <- read.csv(file.path(input_dir, "recovery_res.csv"),
                              header = TRUE, check.names = FALSE)

# Tag each result table with its comparison name before combining
col_res <- col_res %>% mutate(time = "colonization")
acu_res <- acu_res %>% mutate(time = "acute_infection")
rec_res <- rec_res %>% mutate(time = "recovery")

# Combine all three comparisons into one long-format table
all_res <- bind_rows(col_res, acu_res, rec_res)

# Ensure comparisons plot left-to-right in chronological/biological order
all_res$time <- factor(all_res$time, levels = c("colonization", "acute_infection", "recovery"))

# Restrict to genes that appear in the curated functional groups (i.e. the
# same gene set shown in the heatmap above), and attach each gene's group
genes_of_interest <- unlist(gene_groups)
all_res <- all_res %>% filter(gene %in% genes_of_interest)

gene_group_map <- data.frame(
  gene = genes_of_interest,
  group = rep(names(gene_groups), lengths(gene_groups))
)

all_res <- all_res %>%
  left_join(gene_group_map, by = "gene")

# Flag genes with global-adjusted significance for visual emphasis (black
# outline on the dot plot below)
all_res <- all_res %>%
  mutate(sig = padj_global < 0.05)  # logical TRUE/FALSE

# NOTE: at this point gene factor levels are set from `mat_grouped`, which
# was built for Heatmap 1 above using the SAME clustering as the log-relative
# -abundance heatmap (not yet re-clustered by log2FC pattern - that happens
# next, and overwrites this ordering).
all_res$gene <- factor(all_res$gene, levels = rownames(mat_grouped))


# -----------------------------------------------------------------------------
# Re-cluster genes within each group, this time by their log2FC pattern
# across the three comparisons (rather than by log-relative-abundance as in
# Heatmap 1), so genes with similar fold-change trajectories sit together.
# -----------------------------------------------------------------------------
mat <- all_res %>%
  select(gene, time, log2FoldChange) %>%
  tidyr::pivot_wider(names_from = time, values_from = log2FoldChange) %>%
  tibble::column_to_rownames("gene")

# Group order is REVERSED here (rev(names(gene_groups))) so that, combined
# with how ggplot draws categorical y-axes (first factor level at the
# bottom), the "OTHER" group (typically listed last in gene_groups.yml) ends
# up rendered at the bottom of the final dot plot rather than the top.
mat_grouped <- do.call(rbind, lapply(rev(names(gene_groups)), function(gname) {
  genes <- gene_groups[[gname]]
  genes <- genes[genes %in% rownames(mat)]
  if(length(genes) == 0) return(NULL)

  submat <- mat[genes, , drop = FALSE]

  # Cluster genes within this group by their log2FC pattern across comparisons
  hc <- hclust(dist(submat))
  submat <- submat[hc$order, , drop = FALSE]

  submat
}))

# Rebuild the gene -> group mapping to match this new (log2FC-based) gene order
gene_group_map <- data.frame(
  gene = rownames(mat_grouped),
  group = sapply(rownames(mat_grouped), function(g) {
    grp <- names(gene_groups)[sapply(gene_groups, function(x) g %in% x)]
    if(length(grp) == 0) NA else grp
  })
)

# Re-join the updated group mapping onto the long-format results table
all_res <- all_res %>%
  select(-group) %>%         # drop the old group column to avoid .x/.y suffixes on join
  left_join(gene_group_map, by = "gene") %>%
  mutate(sig = padj_global < 0.05)

# Set final gene factor order for plotting, matching the log2FC-based clustering
all_res$gene <- factor(all_res$gene, levels = rownames(mat_grouped))


# -----------------------------------------------------------------------------
# Build the dot plot: x = comparison, y = gene, dot fill = log2FC,
# dot size = -log10(adjusted p-value), black outline = significant
# (padj_global < 0.05). A narrow colored tile strip to the left of each row
# (at x = -0.5) indicates functional group membership.
# -----------------------------------------------------------------------------
p <- ggplot(all_res, aes(x = time, y = gene)) +
  geom_point(aes(
    fill = log2FoldChange,
    size = -log10(padj_global)
  ),
  shape = 21,
  color = "black",
  stroke = ifelse(all_res$sig, 1, 0)  # outline only significant genes
  ) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  scale_size_continuous(range = c(2,6)) +
  ggnewscale::new_scale_fill() +  # allows a second independent fill scale for the group strip
  geom_tile(aes(y = gene, x = -0.5, fill = group), width = 0.2) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_blank()
  )

ggsave(
  filename = "foliseq_displocal_sigdotplot.pdf",
  plot = p,
  width = 12,       # width in inches
  height = 20,      # height in inches
  units = "in",     # could also be "cm" or "mm"
  dpi = 300         # resolution, only used for raster formats like PNG
)
