library(org.Mm.eg.db)
library(GO.db)
library(AnnotationDbi)
library(igraph)
library(pheatmap)
library(viridisLite)
library(dplyr)
library(tidyr)
library(ggplot2)

input_dir <- "/data/local/jy1008/spatial-cdiff-mcspace/foliome-seq/deseq2_res_tables_filter10_minsubj2_displocal"
filtered_foli_data <- read.table(file.path(input_dir, "filtered_foli_data.tsv"),
                                 header = TRUE, row.names = 1, check.names = FALSE)
gene_names <- colnames(filtered_foli_data)

meta_data <- read.table("foli.tsv", sep = "\t", header = TRUE, row.names = 1)

# remove 2F from day 19 only
meta_data <- meta_data[
  !(meta_data$mouse == "2F" & 
    meta_data$time == "210"),
]
# assert that rownames of metadata and filtered_foli_data are the same
identical(rownames(filtered_foli_data), rownames(meta_data))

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
    
    # grab only pathways under "response to stimulus"
    if(filter_immune) {
        resp_terms <- names(subcomponent(g, "GO:0050896", mode="out"))
        go_levels <- go_levels[go_levels$GOID %in% resp_terms, ]
    }
    return(go_levels)
}

# pathways <- get_pathways()
pathways <- get_pathways(filter_immune=TRUE)

get_gene_matrix_at_GO_level <- function(gene_names, path_level=5) {
    pathways_level <- pathways[pathways$level == path_level, ]
    go_terms_list <- pathways_level$GOID
    # pathways_level1 <- pathways[pathways$level == 1, ]
    # go_terms_list <- pathways_level1$GOID

    # Extract genes annotated to terms of the given level
    go2gene_df <- AnnotationDbi::select(
        org.Mm.eg.db,
        keys = go_terms_list,
        columns = "SYMBOL",
        keytype = "GOALL"
    )
    go2gene_df <- go2gene_df[go2gene_df$SYMBOL %in% gene_names, ]



    # Make the binary matrix
    # Rows: GO terms, Columns: genes
    gene_matrix <- matrix(
        0,
        nrow = length(unique(go2gene_df$GOALL)),
        ncol = length(gene_names),
        dimnames = list(unique(go2gene_df$GOALL), gene_names)
    )

    # Fill in 1s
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

# Plot heatmap
# pheatmap(
#   as.matrix(gene_matrix_df),
#   color = c("white", "steelblue"),  # 0 = white, 1 = blue
#   cluster_rows = TRUE,              # cluster pathways
#   cluster_cols = TRUE,              # cluster genes
#   show_rownames = TRUE,
#   show_colnames = TRUE,
#   fontsize_row = 8,
#   fontsize_col = 8,
#   legend = FALSE
# )



select_nonoverlapping_pathways <- function(gene_matrix, max_pathways = 10) {
  # gene_matrix: rows = pathways, cols = genes, 0/1
  uncovered_genes <- colnames(gene_matrix)
  selected_pathways <- c()
  pathway_genes <- list()
  
  mat <- gene_matrix  # make a copy
  
  for (i in seq_len(max_pathways)) {
    # Compute coverage of remaining genes
    coverage <- rowSums(mat[, uncovered_genes, drop = FALSE])
    
    if (all(coverage == 0)) break
    
    # Pick pathway covering most uncovered genes
    best_path <- names(which.max(coverage))
    selected_pathways <- c(selected_pathways, best_path)
    
    # Record which genes are assigned
    assigned_genes <- uncovered_genes[mat[best_path, uncovered_genes] == 1]
    pathway_genes[[best_path]] <- assigned_genes
    
    # Remove assigned genes from uncovered set
    uncovered_genes <- setdiff(uncovered_genes, assigned_genes)
  }
  
  # Remaining genes go to "other"
  if (length(uncovered_genes) > 0) {
    pathway_genes[["other"]] <- uncovered_genes
  }
  
  return(pathway_genes)
}

gene_matrix_df <- get_gene_matrix_at_GO_level(gene_names, path_level=3)
result <- select_nonoverlapping_pathways(gene_matrix_df, max_pathways = 4)
# names(result)  # selected pathways + "other"
# result[["GO:0031503"]]  # genes assigned to that pathway
# result[["other"]]        # leftover genes
names(result)[names(result) != "other"] <- Term(GOTERM[names(result)[names(result) != "other"]])

# # path_level=2
# reg_genes <- result[["regulation of cellular process"]]
# gene_matrix_df_reg <- get_gene_matrix_at_GO_level(reg_genes, path_level=5)
# result_reg <- select_nonoverlapping_pathways(gene_matrix_df_reg, max_pathways=4)
# names(result_reg)[names(result_reg) != "other"] <- Term(GOTERM[names(result_reg)[names(result_reg) != "other"]])

# path_level=3
response_genes <- result[["response to external biotic stimulus"]]
gene_matrix_df_resp <- get_gene_matrix_at_GO_level(response_genes, path_level=5)
result_resp <- select_nonoverlapping_pathways(gene_matrix_df_resp, max_pathways=4)
names(result_resp)[names(result_resp) != "other"] <- Term(GOTERM[names(result_resp)[names(result_resp) != "other"]])

# # combine "other" from the original group and response group, then subdivide
# other_genes <- c(result[["other"]], result_resp[["other"]])
# gene_matrix_df_other <- get_gene_matrix_at_GO_level(other_genes, path_level=5)
# result_other <- select_nonoverlapping_pathways(gene_matrix_df_other, max_pathways=4)
# names(result_other)[names(result_other) != "other"] <- Term(GOTERM[names(result_other)[names(result_other) != "other"]])


# # for remaining genes, select again
# remaining_genes <- result[["other"]]
# gene_matrix_df_rem <- get_gene_matrix_at_GO_level(remaining_genes, path_level=4)
# result_rem <- select_nonoverlapping_pathways(gene_matrix_df_rem, max_pathways=20)
# names(result_rem)[names(result_rem) != "other"] <- Term(GOTERM[names(result_rem)[names(result_rem) != "other"]])

# provisional gene assignments
# gene_groups <- list(
#     `CELLULAR RESPONSE TO CYTOKINE STIMULUS` = 
#         c("Abcb1a", "Acod1", "Casp1", "Ccl17", "Ccl20", "Ccl25", "Ccl3", 
#         "Ccl4", "Ccr1", "Cd24a", "Coro1a", "Cxcl10", "Cxcl2", "Cxcl3", 
#         "Cxcl5", "Fcer1g", "Gapdh", "Gbp2", "Ifitm6", "Ifngr1", "Iigp1", 
#         "Il10rb", "Il18", "Il1a", "Il1b", "Isg15", "Jak2", "Lilrb4a", 
#         "Nos2", "Pparg", "Saa3", "Stat1", "Tlr4", "Tnf", "Tnfrsf1a", 
#         "Tyk2", "Vim", "Zbp1"),
#     `DEFENSE RESPONSE TO GRAM-NEGATIVE BACTERIUM` = 
#         c("Defa2", "Defa20", "Defa21", "Defa22", "Defa24", "Defa30", 
#         "Lypd8", "Lyz1", "Lyz2", "Reg3b", "Reg3g", "Tnfrsf14"),
#     `PATTERN RECOGNITION RECEPTOR SIGNALING PATHWAY` = 
#         c("Clec4e", "S100a8", "S100a9", "Slc15a3"),
#     `ACUTE INFLAMMATORY RESPONSE` = 
#         c("C3", "Fcgr4", "Hp", "Ptgs2"),
#     `CELL SURFACE RECEPTOR SIGNALING PATHWAY` = 
#         c("Acvr2a", "Ada", "Bcl2a1a", "Bcl2a1b", "Cela1", "Crlf2", "Csf2ra", 
#         "Csf3r", "Cxcr2", "Cxcr4", "Il13ra1", "Il1r2", "Il1rn", "Krt18", 
#         "Krt19", "Ltb", "Ltbr", "Mmp9", "Osm", "Pdgfa", "Socs3", "Stat3", 
#         "Tgfbr1", "Tnfrsf12a", "Tnfsf14", "Vegfa"),
#     `CELLULAR RESPONSE TO CHEMICAL STIMULUS` = 
#         c("Aqp8", "Clca1", "Cyp2c55", "Cyp2d9", "Fabp1", "Gnai3", "Ly6g", 
#         "Ly6m", "Psap", "Retnlg", "Sdhd", "Slc26a3", "Tmigd1"),
#     `INTRACELLULAR SIGNAL TRANSDUCTION` = 
#         c("Ace2", "Dbndd2", "Rnaseh2b", "Sct"),
#     `OTHER` =
#         c("Atf7ip", "Bcl2a1d.Bcl2a1a", "Bco1", "Car1", "Car4", "Cbll1", 
#         "Clca3b", "Clca4a", "Clca4b", "Cldn15", "Cog7", "Dazap2", "Defa24.Defa30", 
#         "Defa24.Defa33.Defa32.Defa20.Defa2", "Defa32", "Defa33.Defa2", 
#         "Fabp2", "Fcgbp", "Gm12033.Gm13394.Gm5559", "Gm14914", "Gm37738", 
#         "Gm9733", "Hdc", "Hnf4g", "Inpp1", "Lilrb4b.Lilrb4a", "Ly6d", 
#         "Muc2", "Myd88.Acaa1a", "Myoz3", "Ndufa9", "Oat", "Or5t9", "Pggt1b", 
#         "Plb1", "Ppy", "Prpsap1", "Ptma", "Pyy", "Rab8b", "Rtca", "Senp1", 
#         "Sirpb1c", "Slc5a1", "Slc6a14", "Slc9a3r1", "St6galnac6", "Sval1", 
#         "Syne2", "Tff3", "Tm4sf5", "Trappc10", "Tspan1", "Ugt1a6a.Ugt1a7c.Ugt1a6b", 
#         "X1810065E05Rik", "Arg2", "Bmp2", "Cd52", "Cd55", "Clec4d", "Cxcl16", "Gsta1", 
#         "Gzma", "Ido1", "Ifi27l2b", "Itln1", "Lamp1", "Lcn2", "Lrg1", 
#         "Ly6a", "Lypd8l", "Mptx1", "Nts", "Ptger4", "Reg4", "Retnlb", 
#         "Slfn4", "Tjp1", "Tyrobp", "Ubd", "Zg16")
# )
# write_yaml(gene_groups, "gene_groups.yml")

# read from yaml file
library(yaml)
# read YAML file
gene_groups <- read_yaml("heatmap_visual/gene_groups.yml")
# check
str(gene_groups)



# create log relative abundance matrix
pseudocount <- 1e-6
rel_abund <- sweep(filtered_foli_data, 1, rowSums(filtered_foli_data), "/")
log_rel <- log10(rel_abund + pseudocount)
# add metadata columns
log_rel$time_factor <- meta_data$time_factor
log_rel$mouse <- meta_data$mouse
# aggregate average per time point (averaging across mice)
agg <- log_rel %>%
    group_by(time_factor) %>%
    summarise(across(where(is.numeric), mean)) %>%
    ungroup() %>% as.data.frame()
rownames(agg) <- agg$time_factor
agg$time_factor <- NULL
# order genes
flat_genes <- unlist(gene_groups)
flat_genes <- flat_genes[flat_genes %in% colnames(agg)]
agg <- agg[, flat_genes]
gene_ann <- data.frame(
    Group = rep(names(gene_groups), lengths(gene_groups))
)
rownames(gene_ann) <- flat_genes

# within each group, cluster and order the genes
mat <- t(agg)
mat_grouped <- do.call(rbind, lapply(names(gene_groups), function(gname) {
    genes <- gene_groups[[gname]]
    genes <- genes[genes %in% rownames(mat)]
    if(length(genes) == 0) return(NULL)

    submat <- mat[genes, , drop = FALSE]
    # cluster rows (genes) within this group
    hc <- hclust(dist(submat))
    submat <- submat[hc$order, , drop=FALSE]
    
    submat
}))
flat_genes <- rownames(mat_grouped)
gene_ann <- data.frame(
    Group = rep(names(gene_groups), sapply(gene_groups, function(g) sum(g %in% flat_genes)))
)
rownames(gene_ann) <- flat_genes

# calculate row gaps
group_sizes <- sapply(gene_groups, function(g) sum(g %in% rownames(mat_grouped)))
row_gaps <- cumsum(group_sizes)[-length(group_sizes)]

# colors
# cols <- colorRampPalette(c("#6a0dad", "#ffff66"))(100)
# cols <- plasma(100)
# cols <- colorRampPalette(c("white", "darkgreen"))(100)

# set 0 (min value) to gray
min_val <- min(mat_grouped, na.rm = TRUE)
max_val <- max(mat_grouped, na.rm = TRUE)

# Ensure 0 is explicitly included
breaks <- c(
    0,
    seq(min_val, max_val, length.out = 100)[-1]
)
cols <- c(
    "gray80",                             # exactly zero
    colorRampPalette(c("white", "darkgreen"))(length(breaks) - 2)
)

# heatmap
# scale = "row" standard normalizes the rows; "none" don't standardize
p <- pheatmap(
    t(agg),
    # annotation_row = gene_ann,
    cluster_cols = FALSE,
    cluster_rows = TRUE,
    scale = "none",
    fontsize = 5,
    # gaps_row = row_gaps,
    color = cols,
    # filename = "foliseq_heatmap.pdf",
    width=12,
    height=24,
    units="in",
    res = 300
)
print(p)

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


# plot differential expression across different time points
col_res <- read.csv(file.path(input_dir, "colonization_res.csv"),
                              header = TRUE, check.names = FALSE)
acu_res <- read.csv(file.path(input_dir, "acute_infection_res.csv"),
                              header = TRUE, check.names = FALSE)
rec_res <- read.csv(file.path(input_dir, "recovery_res.csv"),
                              header = TRUE, check.names = FALSE)

# Add a column to indicate the time point
col_res <- col_res %>% mutate(time = "colonization")
acu_res <- acu_res %>% mutate(time = "acute_infection")
rec_res <- rec_res %>% mutate(time = "recovery")

# Combine all
all_res <- bind_rows(col_res, acu_res, rec_res)

# ensure factor levels for plotting in desired order
all_res$time <- factor(all_res$time, levels = c("colonization", "acute_infection", "recovery"))

genes_of_interest <- unlist(gene_groups)
all_res <- all_res %>% filter(gene %in% genes_of_interest)

gene_group_map <- data.frame(
  gene = genes_of_interest,
  group = rep(names(gene_groups), lengths(gene_groups))
)

all_res <- all_res %>%
  left_join(gene_group_map, by = "gene")

# black border for dots with significance
all_res <- all_res %>%
  mutate(sig = padj_global < 0.05)  # logical TRUE/FALSE

all_res$gene <- factor(all_res$gene, levels = rownames(mat_grouped)) 


# Cluster genes within each group by their log2FC pattern across time
mat <- all_res %>%
  select(gene, time, log2FoldChange) %>%
  tidyr::pivot_wider(names_from = time, values_from = log2FoldChange) %>%
  tibble::column_to_rownames("gene")

# names(gene_groups) here determines the order the groups are displayed
# rev() puts OTHER on the bottom
mat_grouped <- do.call(rbind, lapply(rev(names(gene_groups)), function(gname) {
  genes <- gene_groups[[gname]]
  genes <- genes[genes %in% rownames(mat)]
  if(length(genes) == 0) return(NULL)
  
  submat <- mat[genes, , drop = FALSE]
  
  # cluster rows (genes) within this group
  hc <- hclust(dist(submat))
  submat <- submat[hc$order, , drop = FALSE]
  
  submat
}))




# 1 Create a gene --> group mapping based on the final ordered genes
gene_group_map <- data.frame(
  gene = rownames(mat_grouped),
  group = sapply(rownames(mat_grouped), function(g) {
    grp <- names(gene_groups)[sapply(gene_groups, function(x) g %in% x)]
    if(length(grp) == 0) NA else grp
  })
)

# 2 Join gene group to long table
all_res <- all_res %>%
  select(-group) %>%         # remove old 'group' if it exists to avoid .x/.y
  left_join(gene_group_map, by = "gene") %>%
  mutate(sig = padj_global < 0.05)

# 3 Set factor levels for plotting in order of mat_grouped
all_res$gene <- factor(all_res$gene, levels = rownames(mat_grouped))



p <- ggplot(all_res, aes(x = time, y = gene)) +
  geom_point(aes(
    fill = log2FoldChange,
    size = -log10(padj_global)
  ),
  shape = 21,
  color = "black",
  stroke = ifelse(all_res$sig, 1, 0)
  ) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  scale_size_continuous(range = c(2,6)) +
  ggnewscale::new_scale_fill() +
  geom_tile(aes(y = gene, x = -0.5, fill = group), width = 0.2) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_blank()
  )
# print(p)

ggsave(
  filename = "foliseq_displocal_sigdotplot.pdf",
  plot = p,
  width = 12,       # width in inches
  height = 20,      # height in inches
  units = "in",     # could also be "cm" or "mm"
  dpi = 300         # resolution, only used for raster formats like PNG
)
