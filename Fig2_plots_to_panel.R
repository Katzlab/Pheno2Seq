#!/usr/bin/env Rscript
# =============================================================================
# Figure 2 support script
#
# This script generates the individual plots first.
# The final multi-panel figure is then assembled manually in Illustrator.
#
# Two parts are included below:
#   1) DE gene comparison bar plot script
#   2) Volcano plot re-coloring script
#
# Final workflow:
#   - Run this script to export all plots as PDF/PNG
#   - Assemble the publication figure panels in Illustrator
# =============================================================================

# =============================================================================
# PART 1 — Figure 1-style bar plot comparing DE genes across analysis types
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(RColorBrewer)

# Set working directory to script location or specify path
setwd("/Users/gribeiro/Documents/sandbox/Allogromia/Manuscript/Figures/DEgenes")

# Read the summary data
data <- read.csv("01_all_comparisons_summary.csv", 
                 stringsAsFactors = FALSE)

# Create a simplified comparison label for the x-axis
data$Comparison_short <- gsub("mu_", "mu_", data$Comparison)
data$Comparison_short <- gsub("un_", "un_", data$Comparison_short)
data$Comparison_short <- gsub("zl_", "zl_", data$Comparison_short)

# Reshape data for plotting - we need UP and DOWN as separate rows
plot_data <- data %>%
  dplyr::select(Comparison, Comparison_short, Upregulated_A, Downregulated_A, Analysis) %>%
  pivot_longer(cols = c(Upregulated_A, Downregulated_A),
               names_to = "Regulation",
               values_to = "Count") %>%
  mutate(Regulation = ifelse(Regulation == "Upregulated_A", "UP", "DOWN"),
         # Make DOWN negative for diverging bar plot
         Plot_count = ifelse(Regulation == "DOWN", -Count, Count))

# Order comparisons by lifecycle stage
comparison_order <- c("mu_Schizont_vs_mu_Juvenile",
                      "mu_Juvenile_vs_Adult",
                      "mu_Adult_vs_un_Schizont",
                      "un_Schizont_vs_un_Juvenile",
                      "un_Juvenile_vs_un_Adult",
                      "un_Adult_vs_zl_Zerfall",
                      "zl_Zerfall_vs_mu_Schizont")

# Reverse order for bottom-to-top display in coord_flip plots
comparison_order_reversed <- rev(comparison_order)

plot_data$Comparison <- factor(plot_data$Comparison, 
                               levels = comparison_order_reversed)

# Create the plot with facets for each analysis type
p1 <- ggplot(plot_data, aes(x = Comparison, y = Plot_count, fill = Regulation)) +
  geom_col(position = "identity", width = 0.7) +
  scale_fill_manual(values = c("UP" = "#E41A1C", "DOWN" = "#377EB8"),
                    name = "Regulation") +
  facet_wrap(~Analysis, ncol = 1, scales = "free_y") +
  coord_flip() +
  labs(title = "Differentially Expressed Genes Across Analysis Types",
       subtitle = "Comparison across lifecycle stages",
       x = "Life cycle stage comparison",
       y = "Differentially expressed genes") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 11)
  ) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.5)

# Save the plot
ggsave("Figure1_all_analyses_comparison.pdf", p1, 
       width = 10, height = 12, units = "in")
ggsave("Figure1_all_analyses_comparison.png", p1, 
       width = 10, height = 12, units = "in", dpi = 300)

# Alternative version with all analyses on same plot
# Use normal order for horizontal display (left to right)
plot_data_horizontal <- plot_data
plot_data_horizontal$Comparison <- factor(plot_data_horizontal$Comparison, 
                                          levels = comparison_order)

p1_alt <- ggplot(plot_data_horizontal, aes(x = Comparison, y = Plot_count, fill = Regulation)) +
  geom_col(position = "identity", width = 0.7) +
  scale_fill_manual(values = c("UP" = "#E41A1C", "DOWN" = "#377EB8"),
                    name = "Regulation") +
  facet_wrap(~Analysis, ncol = 3) +
  labs(title = "Differentially Expressed Genes Across Analysis Types",
       subtitle = "Comparison across lifecycle stages",
       x = "Life cycle stage comparison",
       y = "Differentially expressed genes") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 11)
  ) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.5)

ggsave("Figure1_all_analyses_comparison_horizontal.pdf", p1_alt, 
       width = 14, height = 6, units = "in")
ggsave("Figure1_all_analyses_comparison_horizontal.png", p1_alt, 
       width = 14, height = 6, units = "in", dpi = 300)

cat("Figure 1 completed! Files saved:\n")
cat("  - Figure1_all_analyses_comparison.pdf\n")
cat("  - Figure1_all_analyses_comparison.png\n")
cat("  - Figure1_all_analyses_comparison_horizontal.pdf\n")
cat("  - Figure1_all_analyses_comparison_horizontal.png\n")


# =============================================================================
# PART 2 — Volcano plot re-coloring script
#
# This section regenerates volcano plots from the DESeq2 results.
# The plots are saved separately and then assembled into the final
# publication panel in Illustrator.
#
# Color logic:
#   - NS: dark gray
#   - FC only: light gray
#   - Significant points:
#       * right side / positive log2FC = numerator color
#       * left side / negative log2FC  = denominator color
# =============================================================================

library(ggplot2)

# -----------------------------------------------------------------------------
# Stage colors used for volcano point coloring
# -----------------------------------------------------------------------------

stage_colors <- list(
  # Multinucleate (mu) isolate
  mu_Juvenile  = "#90CAF9",
  mu_Adult     = "#2196F3",
  mu_Schizont  = "#0D47A1",
  
  # Uninucleate (un) isolate
  un_Juvenile  = "#A8E6A3",
  un_Adult     = "#4CAF50",
  un_Schizont  = "#1B5E20",
  
  # Zerfall (shared color)
  zl_Zerfall   = "#c51b8a"
)


# Point colors for non-significant categories
COL_NS <- "#636363"   # dark gray
COL_FC <- "#BDBDBD"   # light gray

# =============================================================================
# HELPER: get color for a given group label
# =============================================================================

get_stage_color <- function(group_label) {
  col <- stage_colors[[group_label]]
  if (is.null(col)) {
    warning("No color found for group: '", group_label,
            "'. Falling back to red (#e31a1c).")
    return("#e31a1c")
  }
  return(col)
}

# =============================================================================
# BATCH PROCESSING SETUP
# =============================================================================

output_dir <- "DESeq2_WithZerfall_SVA"   # folder containing your all_results.tsv files

comparisons <- list(
  
  list(name        = "zl_Zerfall_vs_mu_Schizont",
       numerator   = "zl_Zerfall",
       denominator = "mu_Schizont",
       description = "Zerfall vs Multinucleate Schizont"),
  
  list(name        = "mu_Schizont_vs_mu_Juvenile",
       numerator   = "mu_Schizont",
       denominator = "mu_Juvenile",
       description = "Multinucleate: Schizont vs Juvenile"),
  
  list(name        = "mu_Juvenile_vs_Adult",
       numerator   = "mu_Juvenile",
       denominator = "mu_Adult",
       description = "Multinucleate: Juvenile vs Adult"),
  
  list(name        = "mu_Adult_vs_un_Schizont",
       numerator   = "mu_Adult",
       denominator = "un_Schizont",
       description = "Multinucleate Adult vs Uninucleate Schizont"),
  
  list(name        = "un_Schizont_vs_un_Juvenile",
       numerator   = "un_Schizont",
       denominator = "un_Juvenile",
       description = "Uninucleate: Schizont vs Juvenile"),
  
  list(name        = "un_Juvenile_vs_un_Adult",
       numerator   = "un_Juvenile",
       denominator = "un_Adult",
       description = "Uninucleate: Juvenile vs Adult"),
  
  list(name        = "un_Adult_vs_zl_Zerfall",
       numerator   = "un_Adult",
       denominator = "zl_Zerfall",
       description = "Uninucleate Adult vs Zerfall"),
  
  list(name        = "un_Adult_vs_mu_Schizont",
       numerator   = "un_Adult",
       denominator = "mu_Schizont",
       description = "Uninucleate Adult vs Multinucleate Schizont")
)

# =============================================================================
# GLOBAL AXIS LIMITS ACROSS ALL COMPARISONS
# =============================================================================

all_res <- list()

for (comp in comparisons) {
  res_file <- file.path(output_dir, paste0(comp$name, "_all_results.tsv"))
  if (!file.exists(res_file)) next
  
  tmp <- read.table(
    res_file, header = TRUE, sep = "\t",
    stringsAsFactors = FALSE, row.names = 1,
    check.names = FALSE, quote = ""
  )
  tmp$padj[is.na(tmp$padj)] <- 1
  tmp$neg_log10_padj <- -log10(pmax(tmp$padj, 1e-300))
  all_res[[comp$name]] <- tmp
}

if (length(all_res) == 0) {
  stop("No result files found in output_dir for the specified comparisons.")
}

global_xlim <- max(
  vapply(all_res,
         function(df) max(abs(df$log2FoldChange), na.rm = TRUE),
         numeric(1)),
  na.rm = TRUE
) * 1.05

global_ylim <- max(
  vapply(all_res,
         function(df) max(df$neg_log10_padj, na.rm = TRUE),
         numeric(1)),
  na.rm = TRUE
) * 1.05

# =============================================================================
# MAIN FUNCTION: custom_volcano
# =============================================================================

custom_volcano <- function(res_file,
                           numerator,
                           denominator,
                           comp_name    = NULL,
                           description  = NULL,
                           output_dir   = ".",
                           padj_cutoff  = 0.05,
                           log2fc_cutoff = 1.0,
                           width  = 10,
                           height = 8,
                           xlim_global = NULL,
                           ylim_global = NULL) {
  
  # ---- load results ----
  res_df <- read.table(res_file, header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, row.names = 1,
                       check.names = FALSE, quote = "")
  
  # Replace NA padj with 1
  res_df$padj[is.na(res_df$padj)] <- 1
  
  # ---- default naming ----
  if (is.null(comp_name))   comp_name   <- paste0(numerator, "_vs_", denominator)
  if (is.null(description)) description <- paste(numerator, "vs", denominator)
  
  # ---- get directional colors ----
  col_up   <- get_stage_color(numerator)    # right side  (up in numerator)
  col_down <- get_stage_color(denominator)  # left side   (up in denominator)
  
  # ---- classify each gene ----
  sig_fc <- abs(res_df$log2FoldChange) >= log2fc_cutoff
  sig_p  <- res_df$padj <= padj_cutoff
  
  res_df$point_class <- "NS"
  res_df$point_class[!sig_p &  sig_fc]                               <- "FC"
  res_df$point_class[ sig_p & !sig_fc]                               <- "P_only"
  res_df$point_class[ sig_p &  sig_fc & res_df$log2FoldChange  > 0]  <- "UP_numerator"
  res_df$point_class[ sig_p &  sig_fc & res_df$log2FoldChange  < 0]  <- "UP_denom"
  
  res_df$point_class <- factor(
    res_df$point_class,
    levels = c("NS", "FC", "P_only", "UP_numerator", "UP_denom")
  )
  
  point_colors <- c(
    "NS"           = COL_NS,
    "FC"           = COL_FC,
    "P_only"       = COL_FC,
    "UP_numerator" = col_up,
    "UP_denom"     = col_down
  )
  
  # ---- counts ----
  n_up   <- sum(res_df$point_class == "UP_numerator", na.rm = TRUE)
  n_down <- sum(res_df$point_class == "UP_denom",     na.rm = TRUE)
  
  # ---- safe -log10(padj) ----
  res_df$neg_log10_padj <- -log10(pmax(res_df$padj, 1e-300))
  
  # ---- x / y ranges (use global if provided) ----
  xlim_val <- if (is.null(xlim_global)) {
    max(abs(res_df$log2FoldChange), na.rm = TRUE) * 1.05
  } else {
    xlim_global
  }
  
  ylim_val <- if (is.null(ylim_global)) {
    max(res_df$neg_log10_padj, na.rm = TRUE) * 1.05
  } else {
    ylim_global
  }
  
  # ---- legend labels ----
  legend_labels <- c(
    "NS"           = paste0("NS  (n=", sum(res_df$point_class == "NS"), ")"),
    "FC"           = paste0("FC only  (n=",
                            sum(res_df$point_class %in% c("FC", "P_only")),
                            ")"),
    "P_only"       = "P only",
    "UP_numerator" = paste0("Up in ", numerator,   " (n=", n_up,   ")"),
    "UP_denom"     = paste0("Up in ", denominator, " (n=", n_down, ")")
  )
  
  # ---- build plot ----
  p <- ggplot(res_df, aes(x = log2FoldChange,
                          y = neg_log10_padj,
                          color = point_class)) +
    
    geom_hline(yintercept = -log10(padj_cutoff),
               linetype = "dashed", color = "black", linewidth = 0.5) +
    geom_vline(xintercept = c(-log2fc_cutoff, log2fc_cutoff),
               linetype = "dashed", color = "black", linewidth = 0.5) +
    
    geom_point(size = 1.8, alpha = 0.8) +
    
    scale_color_manual(
      values = point_colors,
      breaks = c("NS", "FC", "UP_numerator", "UP_denom"),
      labels = legend_labels[c("NS", "FC", "UP_numerator", "UP_denom")]
    ) +
    
    scale_x_continuous(
      limits = c(-xlim_val, xlim_val),
      expand = expansion(mult = 0.02)
    ) +
    scale_y_continuous(
      limits = c(0, ylim_val),
      expand = expansion(mult = 0.02)
    ) +
    
    labs(
      title    = comp_name,
      subtitle = description,
      x        = expression(Log[2] ~ "fold change"),
      y        = expression(-Log[10] ~ "adjusted p-value"),
      color    = NULL,
      caption  = paste0("total = ", nrow(res_df), " variables")
    ) +
    
    theme_bw(base_size = 13) +
    theme(
      plot.title    = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 11, color = "gray30"),
      legend.position   = "top",
      legend.text       = element_text(size = 10),
      panel.grid.minor  = element_blank(),
      plot.caption      = element_text(hjust = 1, size = 9, color = "gray50")
    )
  
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  out_pdf <- file.path(output_dir, paste0(comp_name, "_volcano_custom.pdf"))
  
  pdf(out_pdf, width = width, height = height)
  print(p)
  dev.off()
  
  message("Saved: ", out_pdf)
  invisible(p)
}

# =============================================================================
# RUN ALL COMPARISONS
# =============================================================================

for (comp in comparisons) {
  
  res_file <- file.path(output_dir, paste0(comp$name, "_all_results.tsv"))
  
  if (!file.exists(res_file)) {
    warning("Results file not found, skipping: ", res_file)
    next
  }
  
  custom_volcano(
    res_file     = res_file,
    numerator    = comp$numerator,
    denominator  = comp$denominator,
    comp_name    = comp$name,
    description  = comp$description,
    output_dir   = output_dir,
    padj_cutoff   = 0.05,
    log2fc_cutoff = 1.0,
    xlim_global  = global_xlim,
    ylim_global  = global_ylim
  )
}

message("\nAll volcano plots complete!")

