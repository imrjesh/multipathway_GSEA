suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
  library(fgsea)
  library(msigdbr)
  library(ggplot2)
  library(RColorBrewer)
})

set.seed(42)

# ============================================================
# PATHS
# ============================================================
out_dir <- "/data/kumarr9/KIF18A/MCT_Revision/Cell_Line"

rnk_files <- list(
  Comparison1_4vs10 = file.path(out_dir, "Comparison1_4Sensitive_vs_10Resistant.rnk"),
  Comparison2_4vs4  = file.path(out_dir, "Comparison2_4Sensitive_vs_4Resistant.rnk")
)

for (nm in names(rnk_files))
  if (!file.exists(rnk_files[[nm]]))
    stop("RNK file not found: ", rnk_files[[nm]])

top_n    <- 5      # top N pathways per collection per side
min_size <- 10
max_size <- 500

# ============================================================
# THEME
# ============================================================
gsea_theme <- theme_classic(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold", size = 14,
                                 hjust = 0.5, colour = "black"),
    plot.subtitle = element_text(size = 11, hjust = 0.5, colour = "grey30"),
    axis.title    = element_text(face = "bold", size = 13, colour = "black"),
    axis.text     = element_text(face = "bold", size = 12, colour = "black"),
    legend.title  = element_text(face = "bold", size = 11),
    legend.text   = element_text(size = 12, face = "bold"), ## make pathway name bold 
    legend.position = "right",
    legend.key.size = unit(0.5, "cm")
  )

# ============================================================
# 1) FETCH MSigDB COLLECTIONS
# ============================================================
cat("Fetching MSigDB gene sets...\n")

fetch_pw <- function(category, subcategory = NULL) {
  ms <- msigdbr(species = "Homo sapiens",
                category = category, subcategory = subcategory)
  split(ms$gene_symbol, ms$gs_name)
}

collections <- list(
  Hallmark = fetch_pw("H"),
  GO_BP    = fetch_pw("C5", "GO:BP"),
  Reactome = fetch_pw("C2", "REACTOME")
)

for (nm in names(collections))
  cat(sprintf("  %-10s : %d gene sets\n", nm, length(collections[[nm]])))
cat("\n")

# ============================================================
# 2) COMPUTE RUNNING ENRICHMENT SCORE for one pathway
# ============================================================
calc_running_es <- function(pathway_genes, ranks) {
  # ranks: named numeric vector sorted descending
  n_total <- length(ranks)
  genes   <- names(ranks)

  # indicator
  is_hit  <- genes %in% pathway_genes
  n_hit   <- sum(is_hit)
  if (n_hit == 0) return(NULL)

  # weighted running sum (same as fgsea standard scoring)
  abs_ranks <- abs(ranks)
  hit_sum   <- sum(abs_ranks[is_hit])

  running <- numeric(n_total)
  cumsum_hit  <- 0
  cumsum_miss <- 0

  for (i in seq_len(n_total)) {
    if (is_hit[i]) {
      cumsum_hit  <- cumsum_hit + abs_ranks[i] / hit_sum
    } else {
      cumsum_miss <- cumsum_miss + 1 / (n_total - n_hit)
    }
    running[i] <- cumsum_hit - cumsum_miss
  }

  data.frame(
    rank = seq_len(n_total),
    ES   = running
  )
}

# ============================================================
# 3) MULTI-LINE ENRICHMENT PLOT HELPER
# ============================================================
make_multiline_plot <- function(ranks, res_dt, pathways,
                                coll_name, comp_name,
                                top_n, side = "positive") {

  res_dt <- as.data.table(res_dt)

  # select top N by NES for the requested side
  if (side == "positive") {
    top_pw <- res_dt[NES > 0][order(-NES)][1:min(top_n, .N)]$pathway
    side_label <- paste0("Top ", top_n, " Sensitive-enriched (NES > 0)")
  } else {
    top_pw <- res_dt[NES < 0][order(NES)][1:min(top_n, .N)]$pathway
    side_label <- paste0("Top ", top_n, " Resistant-enriched (NES < 0)")
  }

  if (length(top_pw) == 0) {
    message("  No pathways for ", side, " side — ", coll_name)
    return(NULL)
  }

  # assign colors
  pal    <- RColorBrewer::brewer.pal(max(3, length(top_pw)), "Set1")
  colors <- setNames(pal[seq_along(top_pw)], top_pw)

  # compute running ES for each pathway
  es_list <- lapply(top_pw, function(pw) {
    pg  <- pathways[[pw]]
    if (is.null(pg)) return(NULL)
    df  <- calc_running_es(pg, ranks)
    if (is.null(df)) return(NULL)
    df$pathway <- pw
    df
  })
  es_df <- bind_rows(es_list)
  if (nrow(es_df) == 0) return(NULL)

  # short labels for legend
  es_df$label <- gsub("_", " ", es_df$pathway)
  es_df$label <- ifelse(nchar(es_df$label) > 50,
                        paste0(substr(es_df$label, 1, 47), "..."),
                        es_df$label)
  # preserve factor order
  label_map <- setNames(
    ifelse(nchar(gsub("_", " ", top_pw)) > 50,
           paste0(substr(gsub("_", " ", top_pw), 1, 47), "..."),
           gsub("_", " ", top_pw)),
    top_pw
  )
  es_df$label <- factor(es_df$label,
                        levels = unname(label_map))
  colors_label <- setNames(pal[seq_along(top_pw)],
                           unname(label_map))

  p <- ggplot(es_df, aes(x = rank, y = ES,
                          colour = label, group = label)) +
    geom_line(linewidth = 0.9, alpha = 0.9) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "grey50", linewidth = 0.4) +
    scale_colour_manual(values = colors_label, name = "Pathway") +
    gsea_theme +
    labs(
      title    = paste0(coll_name, " — ", side_label),
      subtitle = comp_name,
      x        = "Gene Rank",
      y        = "Enrichment Score"
    ) +
    guides(colour = guide_legend(
      ncol = 1,
      override.aes = list(linewidth = 2)
    ))

  p
}

# ============================================================
# 4) RUN FOR EACH COMPARISON + COLLECTION
# ============================================================
for (comp_name in names(rnk_files)) {

  cat("══════════════════════════════════════════════\n")
  cat("Processing:", comp_name, "\n\n")

  # load and prepare rank vector
  rnk_dt <- fread(rnk_files[[comp_name]], header = FALSE,
                  col.names = c("Gene", "stat"))
  rnk_dt <- rnk_dt[!is.na(stat) & !is.na(Gene) & Gene != ""]
  rnk_dt <- rnk_dt[, .(stat = stat[which.max(abs(stat))]), by = Gene]
  rnk_dt <- rnk_dt[order(-stat)]
  ranks  <- setNames(rnk_dt$stat, rnk_dt$Gene)

  cat("  Rank vector: n =", length(ranks), "\n\n")

  comp_dir <- file.path(out_dir, "GSEA_multiline", comp_name)
  dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)

  for (coll_name in names(collections)) {

    cat("  fgsea:", coll_name, "...")
    pw  <- collections[[coll_name]]
    res <- tryCatch(
      fgsea(pathways = pw, stats = ranks,
            minSize = min_size, maxSize = max_size,
            eps = 0, nproc = 1),
      error = function(e) { message(e$message); NULL }
    )
    if (is.null(res)) next
    res_dt <- as.data.table(res)[order(padj, -NES)]
    cat(" done\n")

    # save GSEA results CSV
    res_dt[, leadingEdge := sapply(leadingEdge, paste, collapse = ";")]
    fwrite(res_dt,
           file.path(comp_dir,
                     paste0(comp_name, "_", coll_name, "_GSEA_results.csv")))

    # ── positive side (Sensitive-enriched) ────────────────
    p_pos <- make_multiline_plot(ranks, res_dt, pw,
                                 coll_name, comp_name,
                                 top_n, side = "positive")
    if (!is.null(p_pos)) {
      ggsave(
        file.path(comp_dir,
                  paste0(comp_name, "_", coll_name,
                         "_top", top_n, "_Sensitive_multiline.png")),
        p_pos, width = 12, height = 6, dpi = 300, bg = "white"
      )
      cat("    Saved: Sensitive multiline —", coll_name, "\n")
    }

    # ── negative side (Resistant-enriched) ────────────────
    p_neg <- make_multiline_plot(ranks, res_dt, pw,
                                 coll_name, comp_name,
                                 top_n, side = "negative")
    if (!is.null(p_neg)) {
      ggsave(
        file.path(comp_dir,
                  paste0(comp_name, "_", coll_name,
                         "_top", top_n, "_Resistant_multiline.png")),
        p_neg, width = 12, height = 6, dpi = 300, bg = "white"
      )
      cat("    Saved: Resistant multiline —", coll_name, "\n")
    }

    # ── combined: positive on top, negative on bottom ─────
    if (!is.null(p_pos) && !is.null(p_neg)) {
      combined <- p_pos / p_neg +
        plot_annotation(
          title = paste0(coll_name, " — Top ", top_n,
                         " each side | ", comp_name),
          theme = theme(plot.title = element_text(
            face = "bold", size = 14, hjust = 0.5))
        )
      ggsave(
        file.path(comp_dir,
                  paste0(comp_name, "_", coll_name,
                         "_top", top_n, "_combined_multiline.png")),
        combined, width = 12, height = 12, dpi = 300, bg = "white"
      )
      cat("    Saved: Combined multiline —", coll_name, "\n\n")
    }
  }
}

# ============================================================
# 5) DONE
# ============================================================
cat("══════════════════════════════════════════════\n")
cat("ALL DONE\n")
cat("Outputs in:", file.path(out_dir, "GSEA_multiline"), "\n\n")
cat("Per comparison, per collection:\n")
cat("  *_Sensitive_multiline.png  — top 5 Sensitive-enriched curves\n")
cat("  *_Resistant_multiline.png  — top 5 Resistant-enriched curves\n")
cat("  *_combined_multiline.png   — both stacked\n")
cat("  *_GSEA_results.csv         — full fgsea results\n")
cat("══════════════════════════════════════════════\n")
