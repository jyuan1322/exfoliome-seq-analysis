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

# Jonckheere-Terpstra test for ordered differences across
# colonization, recovery, and acute stages
library(DescTools)
library(dplyr)

# --- Inputs ---
# counts: genes x samples matrix
# meta_data: dataframe with columns "sample" and "stage"
# stage values: "colonization", "recovery", "acute"

# --- Set factor levels for hypothesized expression ordering ---
meta_data$stage <- recode(as.character(meta_data$time_days),
                               "14" = "colonization",
                               "19" = "acute",
                               "23" = "recovery")
meta_data$stage <- factor(meta_data$stage, levels = c("colonization", "recovery", "acute"))
# --- Keep only the samples with these 3 stages ---
meta_data <- meta_data %>% filter(stage %in% c("colonization","acute","recovery"))

# --- Subset counts matrix to keep only these samples ---
# Assuming counts has columns = samples
counts <- t(filtered_foli_data)  # transpose to genes x samples
counts <- counts[, rownames(meta_data)]

# --- Compute relative abundance and log-transform ---
rel_ab <- sweep(counts, 2, colSums(counts), FUN = "/")  # divide by column sums
log_rel_ab <- log2(rel_ab + 1e-8)                        # add pseudocount to avoid log(0)


# --- Run Jonckheere-Terpstra test per gene ---
gene_names <- rownames(log_rel_ab)
pvals <- numeric(length(gene_names))
J_stats <- numeric(length(gene_names))

for (i in seq_along(gene_names)) {
  gene_expr <- log_rel_ab[i, ]
  jt <- JonckheereTerpstraTest(gene_expr ~ meta_data$stage, alternative="increasing")
  pvals[i] <- jt$p.value
  J_stats[i] <- jt$statistic
}

# --- Adjust p-values for multiple testing ---
padj <- p.adjust(pvals, method = "BH")

# --- Compile results ---
results <- data.frame(
  gene = gene_names,
  J_stat = J_stats,
  p_value = pvals,
  padj = padj
)

# # --- Filter significant genes ---
# sig_genes <- results %>% filter(padj < 0.05) %>% arrange(padj)

# # --- Plot top gene ---
# top_gene <- sig_genes$gene[1]
# boxplot(log_rel_ab[top_gene, ] ~ meta_data$stage,
#         main = top_gene, ylab = "log2-relative abundance")
