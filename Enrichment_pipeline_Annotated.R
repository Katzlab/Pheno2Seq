# =============================================================================
# Generalized GO Enrichment Analysis Pipeline
# =============================================================================
# Performs ORA (Over-Representation Analysis) and GSEA (Gene Set Enrichment
# Analysis) on differential expression results.
#
# Input:
#   - GO annotation table
#   - DESeq2 result tables for each comparison
#   - Comparison metadata table
#
# Output:
#   - ORA tables and plots
#   - GSEA tables and plots
#   - Summary table across all comparisons
# =============================================================================

# =============================================================================
# Load required libraries
# =============================================================================
library(tidyverse)
library(clusterProfiler)
library(fgsea)
library(enrichplot)
library(ggplot2)
library(data.table)

# =============================================================================
# Set working directory
# =============================================================================

setwd("/Users/gribeiro/Documents/01_Projects/03_GMR_PhD/Arsenic/enrichment")
# =============================================================================
# Load Configuration
# =============================================================================
cat("Loading configuration...\n")

config_file <- "enrichment_config.txt"
if (!file.exists(config_file)) {
  stop("Configuration file 'enrichment_config.txt' not found!")
}

config <- read.table(config_file, header = TRUE, sep = "\t", 
                     stringsAsFactors = FALSE, comment.char = "#")

# Helper function to extract config values
get_config <- function(param_name, default = NULL) {
  val <- config$Value[config$Parameter == param_name]
  if (length(val) == 0) {
    if (is.null(default)) {
      stop("Required parameter '", param_name, "' not found in enrichment_config.txt")
    }
    return(default)
  }
  return(val[1])
}

# =============================================================================
# Read configuration parameters
# =============================================================================

go_annotation_file <- get_config("go_annotation_file")
deseq_results_dir <- get_config("deseq_results_dir")
comparisons_file <- get_config("comparisons_file")
output_dir <- get_config("output_dir", "enrichment_results")

# Thresholds
lfc_threshold <- as.numeric(get_config("log2fc_threshold", 1.0))
padj_threshold <- as.numeric(get_config("padj_threshold", 0.05))

# Enrichment parameters
min_deg_for_ora <- as.numeric(get_config("min_deg_for_ora", 10))
ora_pvalue_cutoff <- as.numeric(get_config("ora_pvalue_cutoff", 0.05))
ora_qvalue_cutoff <- as.numeric(get_config("ora_qvalue_cutoff", 0.05))
min_geneset_size <- as.numeric(get_config("min_geneset_size", 5))
max_geneset_size <- as.numeric(get_config("max_geneset_size", 500))
gsea_permutations <- as.numeric(get_config("gsea_permutations", 10000))

# Column names in GO annotation file
go_id_col <- get_config("go_id_column", "GO_ID")
gene_id_col <- get_config("gene_id_column", "SeqName")
go_name_col <- get_config("go_name_column", "GO_name")
go_category_col <- get_config("go_category_column", "GO_category")

# Optional: Category names (if different from standard)
bp_category_name <- get_config("bp_category_name", "Biological Process")
mf_category_name <- get_config("mf_category_name", "Molecular Function")
cc_category_name <- get_config("cc_category_name", "Cellular component")

# Output options
max_plot_categories <- as.numeric(get_config("max_plot_categories", 15))
max_cnet_categories <- as.numeric(get_config("max_cnet_categories", 10))
max_gsea_curves <- as.numeric(get_config("max_gsea_curves", 4))

cat("\nConfiguration loaded:\n")
cat("  GO annotation:     ", go_annotation_file, "\n")
cat("  DESeq2 results:    ", deseq_results_dir, "\n")
cat("  Comparisons file:  ", comparisons_file, "\n")
cat("  Output directory:  ", output_dir, "\n")
cat("  Log2FC threshold:  ", lfc_threshold, "\n")
cat("  Adj p-value cutoff:", padj_threshold, "\n")

# =============================================================================
# Load GO Annotation
# =============================================================================
cat("\nLoading GO annotation from:", go_annotation_file, "\n")

if (!file.exists(go_annotation_file)) {
  stop("GO annotation file not found: ", go_annotation_file)
}

Ref_GO <- read.delim(go_annotation_file, header = TRUE, sep = "\t", 
                     stringsAsFactors = FALSE)

# Verify required columns exist
required_cols <- c(go_id_col, gene_id_col, go_name_col, go_category_col)
missing_cols <- setdiff(required_cols, colnames(Ref_GO))
if (length(missing_cols) > 0) {
  stop("Missing required columns in GO annotation: ", paste(missing_cols, collapse = ", "))
}

cat("GO annotation loaded:", nrow(Ref_GO), "entries\n")

# =============================================================================
# Prepare annotation maps
# =============================================================================

# Prepare TERM2GENE and TERM2NAME (all categories)
TERM2GENE <- Ref_GO[, c(go_id_col, gene_id_col)]
colnames(TERM2GENE) <- c("GO_ID", "Gene")

TERM2NAME <- Ref_GO[, c(go_id_col, go_name_col)]
colnames(TERM2NAME) <- c("GO_ID", "GO_name")
TERM2NAME <- unique(TERM2NAME)
TERM2NAME <- TERM2NAME[!duplicated(TERM2NAME$GO_ID), ]

# Biological Process subset
cat("  Biological Process terms:", 
    sum(Ref_GO[[go_category_col]] == bp_category_name), "\n")
TERM2GENE_BP <- Ref_GO[Ref_GO[[go_category_col]] == bp_category_name, 
                       c(go_id_col, gene_id_col)]
colnames(TERM2GENE_BP) <- c("GO_ID", "Gene")
TERM2NAME_BP <- TERM2NAME

# Molecular Function subset
cat("  Molecular Function terms:", 
    sum(Ref_GO[[go_category_col]] == mf_category_name), "\n")
TERM2GENE_MF <- Ref_GO[Ref_GO[[go_category_col]] == mf_category_name, 
                       c(go_id_col, gene_id_col)]
colnames(TERM2GENE_MF) <- c("GO_ID", "Gene")
TERM2NAME_MF <- TERM2NAME

# Cellular Component subset
cat("  Cellular Component terms:", 
    sum(Ref_GO[[go_category_col]] == cc_category_name), "\n")
TERM2GENE_CC <- Ref_GO[Ref_GO[[go_category_col]] == cc_category_name, 
                       c(go_id_col, gene_id_col)]
colnames(TERM2GENE_CC) <- c("GO_ID", "Gene")
TERM2NAME_CC <- TERM2NAME

# Universe for enrichment (all genes with GO annotations)
universe <- unique(TERM2GENE$Gene)
cat("  Universe size:", length(universe), "genes\n")

# Build pathways list for fgsea
pathways_list <- split(TERM2GENE$Gene, TERM2GENE$GO_ID)
cat("  Pathways for GSEA:", length(pathways_list), "\n")

# =============================================================================
# Load Comparisons
# =============================================================================
cat("\nLoading comparisons from:", comparisons_file, "\n")

if (!file.exists(comparisons_file)) {
  stop("Comparisons file not found: ", comparisons_file)
}

comp_table <- read.table(comparisons_file, header = TRUE, sep = "\t", 
                         stringsAsFactors = FALSE, check.names = FALSE)

required_comp_cols <- c("Name")
if (!all(required_comp_cols %in% colnames(comp_table))) {
  stop("Comparisons file must contain column: Name")
}

# Add description if not present
if (!"Description" %in% colnames(comp_table)) {
  comp_table$Description <- comp_table$Name
}

cat("Comparisons to analyze:", nrow(comp_table), "\n")
print(comp_table[, c("Name", "Description")])

# =============================================================================
# Create Output Directories
# =============================================================================
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(output_dir, "plots"), showWarnings = FALSE)
dir.create(file.path(output_dir, "tables"), showWarnings = FALSE)

# =============================================================================
# Helper Functions
# =============================================================================

# Convert enrichment results to data frame
to_df <- function(obj) {
  if (is.null(obj)) return(NULL)
  if (inherits(obj, "data.table") || inherits(obj, "data.frame")) {
    return(as.data.frame(obj))
  }
  df <- tryCatch(as.data.frame(obj), error = function(e) NULL)
  return(df)
}

# =============================================================================
# Main Enrichment Analysis Function
# =============================================================================

run_enrichment_analysis <- function(comp_name, comp_description) {
  
  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat("Analyzing:", comp_name, "\n")
  cat("Description:", comp_description, "\n")
  cat(paste(rep("=", 70), collapse = ""), "\n")
  
  # Construct filename for DESeq2 results
  filename <- file.path(deseq_results_dir, paste0(comp_name, "_all_results.txt"))
  
  # Check if file exists
  if (!file.exists(filename)) {
    cat("WARNING: File not found:", filename, "\n")
    cat("Skipping this comparison.\n")
    return(NULL)
  }
  
  # Read DESeq2 results
  All_DEG <- read.table(filename, header = TRUE, sep = "\t", 
                        stringsAsFactors = FALSE, row.names = 1, check.names = FALSE)
  cat("Loaded", nrow(All_DEG), "genes from DESeq2 results\n")
  
  # Check for required columns
  if (!all(c("log2FoldChange", "padj") %in% colnames(All_DEG))) {
    cat("ERROR: Required columns (log2FoldChange, padj) not found\n")
    return(NULL)
  }
  
  # Gene IDs are in rownames
  All_DEG$Gene <- rownames(All_DEG)
  
  # Extract UP-regulated genes
  up_genes <- All_DEG %>% 
    filter(!is.na(log2FoldChange) & !is.na(padj)) %>%
    filter(log2FoldChange > lfc_threshold & padj < padj_threshold) %>%
    pull(Gene)
  
  # Extract DOWN-regulated genes
  down_genes <- All_DEG %>% 
    filter(!is.na(log2FoldChange) & !is.na(padj)) %>%
    filter(log2FoldChange < -lfc_threshold & padj < padj_threshold) %>%
    pull(Gene)
  
  cat("  UP-regulated genes:   ", length(up_genes), "\n")
  cat("  DOWN-regulated genes: ", length(down_genes), "\n")
  
  # Create results list
  results <- list(
    comparison = comp_name,
    description = comp_description,
    up_genes = up_genes,
    down_genes = down_genes,
    all_deg = All_DEG
  )
  
  # Safe enricher wrapper
  safe_enricher <- function(gene_vector, T2G, T2N, direction = "") {
    if (length(gene_vector) == 0) {
      cat("  No genes for", direction, "enrichment\n")
      return(NULL)
    }
    
    tryCatch({
      enricher(
        gene = gene_vector,
        pvalueCutoff = ora_pvalue_cutoff,
        qvalueCutoff = ora_qvalue_cutoff,
        pAdjustMethod = "fdr",
        universe = universe,
        minGSSize = min_geneset_size,
        maxGSSize = max_geneset_size,
        TERM2GENE = T2G,
        TERM2NAME = T2N
      )
    }, error = function(e) { 
      cat("  ORA error (", direction, "):", e$message, "\n")
      NULL 
    })
  }
  
  # -------------------------
  # ORA for UP genes
  # -------------------------
  
  if (length(up_genes) >= min_deg_for_ora) {
    cat("\n  Running ORA for UP-regulated genes (",
        length(up_genes), "genes)...\n")
    
    results$up_ALL <- safe_enricher(up_genes, TERM2GENE, TERM2NAME, "UP ALL")
    results$up_BP  <- safe_enricher(up_genes, TERM2GENE_BP, TERM2NAME_BP, "UP BP")
    results$up_MF  <- safe_enricher(up_genes, TERM2GENE_MF, TERM2NAME_MF, "UP MF")
    results$up_CC  <- safe_enricher(up_genes, TERM2GENE_CC, TERM2NAME_CC, "UP CC")
    
  } else {
    cat("\n  Skipping ORA for UP genes:",
        length(up_genes), "<", min_deg_for_ora, "\n")
    
    results$up_ALL <- results$up_BP <- 
      results$up_MF <- results$up_CC <- NULL
  }
  
  # -------------------------
  # ORA for DOWN genes
  # -------------------------
  if (length(down_genes) >= min_deg_for_ora) {
    cat("\n  Running ORA for DOWN-regulated genes (",
        length(down_genes), "genes)...\n")
    
    results$down_ALL <- safe_enricher(down_genes, TERM2GENE, TERM2NAME, "DOWN ALL")
    results$down_BP  <- safe_enricher(down_genes, TERM2GENE_BP, TERM2NAME_BP, "DOWN BP")
    results$down_MF  <- safe_enricher(down_genes, TERM2GENE_MF, TERM2NAME_MF, "DOWN MF")
    results$down_CC  <- safe_enricher(down_genes, TERM2GENE_CC, TERM2NAME_CC, "DOWN CC")
    
  } else {
    cat("\n  Skipping ORA for DOWN genes:",
        length(down_genes), "<", min_deg_for_ora, "\n")
    
    results$down_ALL <- results$down_BP <- 
      results$down_MF <- results$down_CC <- NULL
  }
  
  # -------------------------
  # Prepare ranked gene list for GSEA
  # -------------------------
  cat("\n  Preparing gene list for GSEA...\n")
  
  rank_df <- All_DEG[!is.na(All_DEG$log2FoldChange), ]
  geneList <- rank_df$log2FoldChange
  names(geneList) <- rank_df$Gene
  
  # Filter to genes in GO annotation
  geneList <- geneList[names(geneList) %in% universe]
  geneList <- sort(geneList, decreasing = TRUE)
  
  results$geneList <- geneList
  
  if (length(geneList) == 0) {
    cat("  No genes available for GSEA\n")
    results$gsea_ALL <- NULL
    return(results)
  }
  
  cat("  Running GSEA with", length(geneList), "ranked genes...\n")
  
  # -------------------------
  # Run GSEA (fgsea)
  # -------------------------
  fg <- tryCatch({
    fgsea(
      pathways = pathways_list,
      stats = geneList,
      minSize = min_geneset_size,
      maxSize = max_geneset_size
    )
  }, error = function(e) { 
    cat("  fgsea error:", e$message, "\n")
    NULL 
  })
  
  if (!is.null(fg) && nrow(as.data.frame(fg)) > 0) {
    fg_dt <- as.data.frame(fg)
    
    # Convert leadingEdge list to string
    if ("leadingEdge" %in% colnames(fg_dt)) {
      fg_dt$leadingEdge_str <- sapply(fg$leadingEdge, function(x) {
        if (length(x) > 0) paste(x, collapse = ";") else ""
      })
    }
    
    results$gsea_ALL <- fg_dt
    n_sig <- sum(fg_dt$padj < padj_threshold, na.rm = TRUE)
    cat("  GSEA complete:", nrow(fg_dt), "pathways tested,", n_sig, "significant\n")
  } else {
    results$gsea_ALL <- NULL
    cat("  No GSEA results\n")
  }
  
  return(results)
}

# =============================================================================
# Plotting Functions
# =============================================================================

create_enrichment_plots <- function(results) {
  
  comparison <- results$comparison
  
  # Create subdirectory for this comparison
  plot_dir <- file.path(output_dir, "plots", comparison)
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  
  cat("\n  Creating plots for", comparison, "...\n")
  
  # -------------------------
  # Helper for ORA dotplots
  # -------------------------
  ora_plot_save <- function(enrich_obj, name_suffix, title_sub) {
    df <- to_df(enrich_obj)
    if (!is.null(df) && nrow(df) > 0 && max(df$Count, na.rm = TRUE) >= 2) {
      tryCatch({
        p <- dotplot(enrich_obj, showCategory = max_plot_categories, 
                     font.size = 10, label_format = 40) +
          labs(title = paste(comparison, name_suffix),
               subtitle = title_sub)
        
        ggsave(file.path(plot_dir, paste0(comparison, name_suffix, "_dotplot.pdf")), 
               plot = p, width = 10, height = 8)
        cat("    Saved:", name_suffix, "dotplot\n")
      }, error = function(e) {
        cat("    Error creating dotplot for", name_suffix, ":", e$message, "\n")
      })
    }
  }
  
  # ORA dotplots
  ora_plot_save(results$up_ALL, "_UP_ALL", "All GO (UP-regulated)")
  ora_plot_save(results$up_BP, "_UP_BP", "Biological Process (UP)")
  ora_plot_save(results$up_MF, "_UP_MF", "Molecular Function (UP)")
  ora_plot_save(results$up_CC, "_UP_CC", "Cellular Component (UP)")
  
  ora_plot_save(results$down_ALL, "_DOWN_ALL", "All GO (DOWN-regulated)")
  ora_plot_save(results$down_BP, "_DOWN_BP", "Biological Process (DOWN)")
  ora_plot_save(results$down_MF, "_DOWN_MF", "Molecular Function (DOWN)")
  ora_plot_save(results$down_CC, "_DOWN_CC", "Cellular Component (DOWN)")
  
  # -------------------------
  # CNET plots
  # -------------------------
  ora_cnet_save <- function(enrich_obj, name_suffix, category_type = "ALL") {
    df <- to_df(enrich_obj)
    if (!is.null(df) && nrow(df) > 0 && nrow(df) <= 30) {
      tryCatch({
        n_terms <- min(max_cnet_categories, nrow(df))
        
        p <- cnetplot(enrich_obj, 
                      node_label = "category", 
                      showCategory = n_terms, 
                      layout = "kk") +
          labs(title = paste(comparison, name_suffix),
               subtitle = category_type)
        
        ggsave(file.path(plot_dir, paste0(comparison, name_suffix, "_cnetplot.pdf")),
               plot = p, width = 14, height = 12)
        cat("    Saved:", name_suffix, "cnetplot\n")
      }, error = function(e) {
        cat("    Error creating cnetplot for", name_suffix, ":", e$message, "\n")
      })
    } else if (!is.null(df) && nrow(df) > 30) {
      cat("    Skipping cnetplot for", name_suffix, ": too many terms\n")
    }
  }
  
  ora_cnet_save(results$up_ALL, "_UP_ALL", "All GO Categories")
  ora_cnet_save(results$up_BP, "_UP_BP", "Biological Process")
  ora_cnet_save(results$up_MF, "_UP_MF", "Molecular Function")
  ora_cnet_save(results$up_CC, "_UP_CC", "Cellular Component")
  
  ora_cnet_save(results$down_ALL, "_DOWN_ALL", "All GO Categories")
  ora_cnet_save(results$down_BP, "_DOWN_BP", "Biological Process")
  ora_cnet_save(results$down_MF, "_DOWN_MF", "Molecular Function")
  ora_cnet_save(results$down_CC, "_DOWN_CC", "Cellular Component")
  
  # -------------------------
  # GSEA plots
  # -------------------------
  fg <- results$gsea_ALL
  geneList <- results$geneList
  
  if (!is.null(fg) && nrow(fg) > 0) {
    if (!"padj" %in% colnames(fg)) fg$padj <- NA_real_
    
    fg_sig <- fg[!is.na(fg$padj) & fg$padj < padj_threshold, , drop = FALSE]
    
    if (nrow(fg_sig) > 0) {
      cat("    Creating GSEA plots for", nrow(fg_sig), "significant pathways\n")
      
      # Add GO term names and categories
      fg_sig$GO_name <- TERM2NAME$GO_name[match(fg_sig$pathway, TERM2NAME$GO_ID)]
      fg_sig$GO_category <- Ref_GO[[go_category_col]][match(fg_sig$pathway, 
                                                            Ref_GO[[go_id_col]])]
      
      # Replace NA names with pathway ID
      fg_sig$GO_name[is.na(fg_sig$GO_name)] <- fg_sig$pathway[is.na(fg_sig$GO_name)]
      
      # Create combined label
      fg_sig$GO_label <- paste0(fg_sig$pathway, " | ", fg_sig$GO_name)
      
      # === COMBINED PLOT - All significant pathways ===
      fg_plot_all <- fg_sig[order(fg_sig$padj), , drop = FALSE][1:min(nrow(fg_sig), 20), , drop = FALSE]
      
      # Shorten labels if too long
      fg_plot_all$GO_label_short <- ifelse(
        nchar(fg_plot_all$GO_label) > 80,
        paste0(substr(fg_plot_all$GO_label, 1, 77), "..."),
        fg_plot_all$GO_label
      )
      
      p_bar_all <- ggplot(fg_plot_all, aes(x = reorder(GO_label_short, NES), 
                                           y = NES, fill = NES > 0)) +
        geom_col() +
        coord_flip() +
        scale_fill_manual(
          values = c("TRUE" = "#d73027", "FALSE" = "#1a9850"),
          labels = c("Enriched (Up)", "Enriched (Down)")
        ) +
        labs(
          title = paste(comparison, "- Top 20 GSEA Pathways"),
          subtitle = "All GO categories combined",
          x = "GO Term",
          y = "Normalized Enrichment Score (NES)",
          fill = "Direction"
        ) +
        theme_minimal() +
        theme(axis.text.y = element_text(size = 7))
      
      ggsave(file.path(plot_dir, paste0(comparison, "_GSEA_ALL_NES_barplot.pdf")),
             plot = p_bar_all, width = 14, height = 10)
      
      # === SEPARATE PLOTS BY GO CATEGORY ===
      go_categories <- c(bp_category_name, mf_category_name, cc_category_name)
      
      for (go_cat in go_categories) {
        fg_cat <- fg_sig[!is.na(fg_sig$GO_category) & 
                           fg_sig$GO_category == go_cat, , drop = FALSE]
        
        if (nrow(fg_cat) > 0) {
          fg_cat_plot <- fg_cat[order(fg_cat$padj), , drop = FALSE][1:min(nrow(fg_cat), 15), , drop = FALSE]
          
          fg_cat_plot$GO_label_short <- ifelse(
            nchar(fg_cat_plot$GO_label) > 80,
            paste0(substr(fg_cat_plot$GO_label, 1, 77), "..."),
            fg_cat_plot$GO_label
          )
          
          cat_filename <- gsub(" ", "_", go_cat)
          
          p_cat <- ggplot(fg_cat_plot, aes(x = reorder(GO_label_short, NES), 
                                           y = NES, fill = NES > 0)) +
            geom_col() +
            coord_flip() +
            scale_fill_manual(
              values = c("TRUE" = "#d73027", "FALSE" = "#1a9850"),
              labels = c("Enriched (Up)", "Enriched (Down)")
            ) +
            labs(
              title = paste(comparison, "- GSEA:", go_cat),
              subtitle = paste("Top", nrow(fg_cat_plot), "pathways (padj < ", padj_threshold, ")"),
              x = "GO Term",
              y = "Normalized Enrichment Score (NES)",
              fill = "Direction"
            ) +
            theme_minimal(base_size = 11) +
            theme(
              axis.text.y = element_text(size = 8),
              plot.title = element_text(size = 13, face = "bold")
            )
          
          ggsave(file.path(plot_dir, paste0(comparison, "_GSEA_", cat_filename, "_barplot.pdf")),
                 plot = p_cat, width = 13, height = max(7, nrow(fg_cat_plot) * 0.4))
          
          cat("    Saved: GSEA", go_cat, "barplot\n")
        }
      }
      
      # === ENRICHMENT CURVES for top pathways ===
      top_paths <- fg_plot_all$pathway[1:min(max_gsea_curves, nrow(fg_plot_all))]
      
      for (i in seq_along(top_paths)) {
        pid <- top_paths[i]
        if (!is.null(geneList) && pid %in% names(pathways_list)) {
          go_name <- fg_sig$GO_name[fg_sig$pathway == pid]
          if (length(go_name) == 0 || is.na(go_name)) go_name <- pid
          
          p_enr <- tryCatch({
            plotEnrichment(pathways_list[[pid]], geneList) +
              labs(
                title = paste0(pid, " | ", go_name),
                subtitle = paste0(
                  "padj = ", signif(fg[fg$pathway == pid, "padj"], 3),
                  " | NES = ", signif(fg[fg$pathway == pid, "NES"], 3)
                )
              ) +
              theme_minimal()
          }, error = function(e) NULL)
          
          if (!is.null(p_enr)) {
            ggsave(file.path(plot_dir, paste0(comparison, "_GSEA_enrichment_", i, ".pdf")),
                   plot = p_enr, width = 9, height = 6)
          }
        }
      }
      
      # === NES HEATMAP ===
      df_heat <- fg_sig[order(fg_sig$NES), , drop = FALSE]
      
      if (nrow(df_heat) > 50) {
        top_n <- 25
        df_heat <- rbind(head(df_heat, top_n), tail(df_heat, top_n))
      }
      
      df_heat$GO_label_short <- ifelse(
        nchar(df_heat$GO_label) > 70,
        paste0(substr(df_heat$GO_label, 1, 67), "..."),
        df_heat$GO_label
      )
      
      df_heat$GO_label_short <- factor(df_heat$GO_label_short, 
                                       levels = df_heat$GO_label_short)
      
      p_heat <- ggplot(df_heat, aes(x = 1, y = GO_label_short, fill = NES)) +
        geom_tile() +
        scale_fill_gradient2(
          low = "#1a9850", mid = "white", high = "#d73027",
          midpoint = 0
        ) +
        labs(
          title = paste(comparison, "- Significant GSEA Pathways"),
          subtitle = "Ordered by Normalized Enrichment Score",
          x = "", y = "GO Term"
        ) +
        theme_minimal() +
        theme(
          axis.text.y = element_text(size = 6.5),
          axis.ticks.x = element_blank(),
          axis.text.x = element_blank()
        )
      
      ggsave(file.path(plot_dir, paste0(comparison, "_GSEA_NES_heatmap.pdf")),
             plot = p_heat, width = 11, height = max(6, 0.2 * nrow(df_heat)))
      
    } else {
      cat("    No significant GSEA results (padj <", padj_threshold, ")\n")
    }
  } else {
    cat("    No GSEA results to plot\n")
  }
  
  cat("  Plots saved to:", plot_dir, "\n")
}

# =============================================================================
# Save Enrichment Tables
# =============================================================================

save_enrichment_tables <- function(results) {
  
  comparison <- results$comparison
  
  table_dir <- file.path(output_dir, "tables", comparison)
  dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
  
  cat("\n  Saving tables for", comparison, "...\n")
  
  # Helper to save if data exists
  save_if_exists <- function(obj, filename) {
    df <- to_df(obj)
    if (!is.null(df) && nrow(df) > 0) {
      write.csv(df, file.path(table_dir, filename), row.names = FALSE)
      cat("    Saved:", filename, "\n")
    }
  }
  
  # ORA tables
  save_if_exists(results$up_ALL, paste0(comparison, "_UP_ALL.csv"))
  save_if_exists(results$up_BP, paste0(comparison, "_UP_BP.csv"))
  save_if_exists(results$up_MF, paste0(comparison, "_UP_MF.csv"))
  save_if_exists(results$up_CC, paste0(comparison, "_UP_CC.csv"))
  
  save_if_exists(results$down_ALL, paste0(comparison, "_DOWN_ALL.csv"))
  save_if_exists(results$down_BP, paste0(comparison, "_DOWN_BP.csv"))
  save_if_exists(results$down_MF, paste0(comparison, "_DOWN_MF.csv"))
  save_if_exists(results$down_CC, paste0(comparison, "_DOWN_CC.csv"))
  
  # GSEA table
  if (!is.null(results$gsea_ALL) && nrow(results$gsea_ALL) > 0) {
    gsea_df <- results$gsea_ALL
    
    # Handle list columns
    list_cols <- sapply(gsea_df, is.list)
    if (any(list_cols)) {
      for (cname in names(list_cols)[list_cols]) {
        gsea_df[[cname]] <- sapply(gsea_df[[cname]], function(x) {
          if (length(x) > 0) paste(x, collapse = ";") else NA_character_
        })
      }
    }
    
    write.csv(as.data.frame(gsea_df),
              file.path(table_dir, paste0(comparison, "_GSEA_ALL.csv")),
              row.names = FALSE)
    cat("    Saved: GSEA results\n")
  }
  
  cat("  Tables saved to:", table_dir, "\n")
}

# =============================================================================
# Main Execution
# =============================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("STARTING ENRICHMENT ANALYSIS\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

all_results <- list()

for (i in 1:nrow(comp_table)) {
  comp_name <- comp_table$Name[i]
  comp_description <- comp_table$Description[i]
  
  results <- run_enrichment_analysis(comp_name, comp_description)
  
  if (!is.null(results)) {
    all_results[[comp_name]] <- results
    create_enrichment_plots(results)
    save_enrichment_tables(results)
  }
}

# =============================================================================
# Create Summary Table
# =============================================================================

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("CREATING SUMMARY TABLE\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

summary_df <- tibble(
  Comparison = character(),
  Description = character(),
  UP_genes = integer(),
  DOWN_genes = integer(),
  UP_enriched_ALL = integer(),
  DOWN_enriched_ALL = integer(),
  UP_enriched_BP = integer(),
  DOWN_enriched_BP = integer(),
  UP_enriched_MF = integer(),
  DOWN_enriched_MF = integer(),
  UP_enriched_CC = integer(),
  DOWN_enriched_CC = integer(),
  GSEA_significant = integer()
)

for (i in 1:nrow(comp_table)) {
  comp_name <- comp_table$Name[i]
  comp_description <- comp_table$Description[i]
  r <- all_results[[comp_name]]
  
  if (!is.null(r)) {
    summary_df <- summary_df %>% add_row(
      Comparison = comp_name,
      Description = comp_description,
      UP_genes = length(r$up_genes),
      DOWN_genes = length(r$down_genes),
      UP_enriched_ALL = if (!is.null(r$up_ALL)) nrow(to_df(r$up_ALL)) else 0,
      DOWN_enriched_ALL = if (!is.null(r$down_ALL)) nrow(to_df(r$down_ALL)) else 0,
      UP_enriched_BP = if (!is.null(r$up_BP)) nrow(to_df(r$up_BP)) else 0,
      DOWN_enriched_BP = if (!is.null(r$down_BP)) nrow(to_df(r$down_BP)) else 0,
      UP_enriched_MF = if (!is.null(r$up_MF)) nrow(to_df(r$up_MF)) else 0,
      DOWN_enriched_MF = if (!is.null(r$down_MF)) nrow(to_df(r$down_MF)) else 0,
      UP_enriched_CC = if (!is.null(r$up_CC)) nrow(to_df(r$up_CC)) else 0,
      DOWN_enriched_CC = if (!is.null(r$down_CC)) nrow(to_df(r$down_CC)) else 0,
      GSEA_significant = if (!is.null(r$gsea_ALL)) {
        sum(r$gsea_ALL$padj < padj_threshold, na.rm = TRUE)
      } else 0
    )
  }
}

write.csv(summary_df, file.path(output_dir, "enrichment_summary.csv"), row.names = FALSE)

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("ENRICHMENT SUMMARY\n")
cat(paste(rep("=", 70), collapse = ""), "\n\n")
print(summary_df)

# =============================================================================
# Final messages
# =============================================================================

cat("\n")
cat("Summary saved to:", file.path(output_dir, "enrichment_summary.csv"), "\n")
cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("✅ ANALYSIS COMPLETE!\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("\nResults saved to:", output_dir, "\n")
cat("  - plots/    : All visualization plots\n")
cat("  - tables/   : Enrichment results tables\n")
cat("  - enrichment_summary.csv : Overall summary\n")

