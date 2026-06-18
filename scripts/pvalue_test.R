
working_dir <- "/data/local/jy1008/spatial-cdiff-mcspace/foliome-seq/deseq2_res_tables_filter10_minsubj2_displocal"

filename <- file.path(working_dir, "colonization_res.csv")
temp1 <- read.csv(filename, header = TRUE, stringsAsFactors = FALSE)
rownames(temp1) <- temp1$gene
temp1$comparison <- "colonization"


filename <- file.path(working_dir, "acute_infection_res.csv")
temp2 <- read.csv(filename, header = TRUE, stringsAsFactors = FALSE)
rownames(temp2) <- temp2$gene
temp2$comparison <- "acute_infection"

filename <- file.path(working_dir, "recovery_res.csv")
temp3 <- read.csv(filename, header = TRUE, stringsAsFactors = FALSE)
rownames(temp3) <- temp3$gene
temp3$comparison <- "recovery"

bh_with_details <- function(df, p_col = "pvalue", prefix = "bh_") {
  # Extract p-values
  p <- df[[p_col]]
  na_idx <- is.na(p)
  p2 <- p[!na_idx]
  
  m <- length(p2)
  
  # Compute ranks among non-NA p-values
  ranks <- rank(p2, ties.method = "last")
  
  # Compute p * m / k
  p_mk <- p2 * m / ranks
  
  # Step-down min adjustment
  p_adj <- numeric(m)
  j_min_vec <- integer(m)
  j_min_rank_vec <- integer(m)   # <-- NEW
  
  for (i in seq_along(p2)) {
    tmp_rank <- ranks[i]
    
    # indices considered in step-down
    idx <- which(ranks >= tmp_rank)
    
    # index of the minimum
    j_min <- idx[which.min(p_mk[idx])]
    j_min_vec[i] <- j_min
    
    # NEW: rank at the minimum
    j_min_rank_vec[i] <- ranks[j_min]
    
    p_adj[i] <- min(1, p_mk[j_min])
  }
  
  # Reconstruct full vectors with NAs in original positions
  ranks_full <- rep(NA_real_, length(p))
  p_mk_full <- rep(NA_real_, length(p))
  p_adj_full <- rep(NA_real_, length(p))
  j_min_full <- rep(NA_integer_, length(p))
  j_min_rank_full <- rep(NA_integer_, length(p))   # <-- NEW
  
  ranks_full[!na_idx] <- ranks
  p_mk_full[!na_idx] <- p_mk
  p_adj_full[!na_idx] <- p_adj
  j_min_full[!na_idx] <- j_min_vec
  j_min_rank_full[!na_idx] <- j_min_rank_vec   # <-- NEW
  
  # Add columns to the data frame
  df[[paste0(prefix, "rank")]] <- ranks_full
  df[[paste0(prefix, "pm_over_k")]] <- p_mk_full
  df[[paste0(prefix, "padj_manual")]] <- p_adj_full
  # df[[paste0(prefix, "j_min")]] <- j_min_full
  df[[paste0(prefix, "j_min_rank")]] <- j_min_rank_full   # <-- NEW
  df[[paste0(prefix, "m")]] <- m
  
  return(df)
}

# within-comparison padj
temp1 <- bh_with_details(temp1, p_col = "pvalue", prefix="bh_1_")
temp2 <- bh_with_details(temp2, p_col = "pvalue", prefix="bh_1_")
temp3 <- bh_with_details(temp3, p_col = "pvalue", prefix="bh_1_")
# global padj
temp_all <- rbind(temp1, temp2, temp3)
rownames(temp_all) <- paste0(temp_all$gene, "_", temp_all$comparison)
temp_all <- bh_with_details(temp_all, p_col = "pvalue", prefix="bh_2_")

write.csv(
  temp_all,
  file = file.path("deseq2_global_results_with_bh_details.csv"),
  row.names = TRUE
)