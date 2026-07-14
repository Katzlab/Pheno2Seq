# =============================================================================
# Heatmap for Specific Gene List — LIFECYCLE ORDERED, OG-GROUP ROW BLOCKS
# =============================================================================

library(DESeq2)
library(pheatmap)
library(RColorBrewer)

# =============================================================================
# USER INPUTS
# =============================================================================

norm_counts_file    <- "03_normalized_counts.tsv"
sample_metadata_file <- "sample_metadata_batch.tsv"
gene_list_file      <- "Histone_DEG.txt"
output_dir          <- "DESeq2_Results"

lifecycle_order <- c(
  "Zerfall",
  "Schizont_mu",
  "Juvenile_mu",
  "Adult_mu",
  "Schizont_un",
  "Juvenile_un",
  "Adult_un"
)

lifecycle_colors <- c(
  "Zerfall"     = "#c51b8a",
  "Schizont_mu" = "#0D47A1",
  "Juvenile_mu" = "#90CAF9",
  "Adult_mu"    = "#2196F3",
  "Schizont_un" = "#1B5E20",
  "Juvenile_un" = "#A8E6A3",
  "Adult_un"    = "#4CAF50"
)

isolate_colors <- c(
  "mu" = "#7570B3",
  "un" = "#1B9E77",
  "zl" = "#D95F02"
)

# ### NEW: colors for OG group row annotation
og_colors <- c(
  "OG6_100077" = "#E08214",
  "OG6_100120" = "#8073AC"
)

annotation_vars <- c("Isolate", "Lifecycle_Stage")

# =============================================================================
# Load data
# =============================================================================

message("Loading normalized counts: ", norm_counts_file)
norm_counts_raw <- read.table(norm_counts_file, header = TRUE, sep = "\t",
                              check.names = FALSE, quote = "", row.names = 1)
norm_counts <- as.matrix(norm_counts_raw)

message("Loading sample metadata: ", sample_metadata_file)
sample_info <- read.table(sample_metadata_file, header = TRUE, sep = "\t",
                          stringsAsFactors = FALSE, check.names = FALSE)
colnames(sample_info)[1] <- "SampleID"
rownames(sample_info) <- sample_info$SampleID

sample_info$Lifecycle_Stage <- mapply(function(stage, isolate) {
  if (stage == "Zerfall" || isolate == "zl") "Zerfall"
  else paste0(stage, "_", isolate)
}, sample_info$Stage, sample_info$Isolate)

message("Loading gene list: ", gene_list_file)
gene_list <- readLines(gene_list_file)
gene_list <- trimws(gene_list[gene_list != ""])
message("Genes in list: ", length(gene_list))

# =============================================================================
# Match samples between counts and metadata
# =============================================================================

common_samples <- intersect(colnames(norm_counts), sample_info$SampleID)
if (length(common_samples) < 2) {
  stop("Not enough common samples between normalized counts and metadata.")
}
norm_counts <- norm_counts[, common_samples, drop = FALSE]
sample_info <- sample_info[common_samples, , drop = FALSE]
message("Samples matched: ", ncol(norm_counts))

# =============================================================================
# Subset to gene list
# =============================================================================

genes_found   <- intersect(gene_list, rownames(norm_counts))
genes_missing <- setdiff(gene_list, rownames(norm_counts))

if (length(genes_missing) > 0) {
  message("WARNING: ", length(genes_missing), " gene(s) not found in count matrix:")
  message("  ", paste(genes_missing, collapse = "\n  "))
}
if (length(genes_found) == 0) {
  stop("None of the genes in the list were found in the count matrix. Check gene IDs.")
}
message("Genes found and used: ", length(genes_found))

norm_subset <- norm_counts[genes_found, , drop = FALSE]

# =============================================================================
# Log2 transform and row-center (z-score)
# =============================================================================

log2_norm        <- log2(norm_subset + 1)
heatmap_centered <- t(scale(t(log2_norm)))
heatmap_centered[is.na(heatmap_centered)] <- 0

# =============================================================================
# COLUMN ORDER: lifecycle-aware
# =============================================================================

existing_stages <- intersect(lifecycle_order, unique(sample_info$Lifecycle_Stage))

samples_ordered <- character()
for (stage in existing_stages) {
  samples_stage <- rownames(sample_info)[sample_info$Lifecycle_Stage == stage]
  samples_ordered <- c(samples_ordered, samples_stage)
}
samples_ordered <- intersect(samples_ordered, colnames(heatmap_centered))

heatmap_centered <- heatmap_centered[, samples_ordered, drop = FALSE]
sample_info      <- sample_info[samples_ordered, , drop = FALSE]

lifecycle_gaps <- cumsum(table(sample_info$Lifecycle_Stage)[existing_stages])
if (length(lifecycle_gaps) > 1) {
  lifecycle_gaps <- lifecycle_gaps[-length(lifecycle_gaps)]
} else {
  lifecycle_gaps <- NULL
}

# =============================================================================
# ### NEW: ROW ORDER — OG6_100077 block first, OG6_100120 block second
# =============================================================================

# Extract OG group from gene name (last underscore-separated token after "OG6_")
extract_og <- function(gene_name) {
  # Match OG6_XXXXXX at the end of the gene ID
  m <- regmatches(gene_name, regexpr("OG6_[0-9]+", gene_name))
  if (length(m) == 0 || m == "") return("Other")
  return(m)
}

og_groups <- sapply(rownames(heatmap_centered), extract_og)

# Separate and cluster within each OG group
genes_77  <- names(og_groups)[og_groups == "OG6_100077"]
genes_120 <- names(og_groups)[og_groups == "OG6_100120"]
genes_other <- names(og_groups)[!og_groups %in% c("OG6_100077", "OG6_100120")]

# Cluster within each block (by hclust) to keep internal ordering meaningful
cluster_block <- function(mat) {
  if (nrow(mat) <= 1) return(rownames(mat))
  d   <- dist(mat)
  hc  <- hclust(d, method = "complete")
  rownames(mat)[hc$order]
}

genes_77_ord    <- if (length(genes_77)    > 0) cluster_block(heatmap_centered[genes_77,    , drop = FALSE]) else character()
genes_120_ord   <- if (length(genes_120)   > 0) cluster_block(heatmap_centered[genes_120,   , drop = FALSE]) else character()
genes_other_ord <- if (length(genes_other) > 0) cluster_block(heatmap_centered[genes_other, , drop = FALSE]) else character()

genes_row_order <- c(genes_77_ord, genes_120_ord, genes_other_ord)
heatmap_centered <- heatmap_centered[genes_row_order, , drop = FALSE]

# Row gap after OG6_100077 block (and after OG6_100120 if "Other" exists)
row_gaps <- c()
if (length(genes_77_ord)  > 0) row_gaps <- c(row_gaps, length(genes_77_ord))
if (length(genes_120_ord) > 0 && length(genes_other_ord) > 0)
  row_gaps <- c(row_gaps, length(genes_77_ord) + length(genes_120_ord))

# =============================================================================
# ### NEW: Row annotation for OG group
# =============================================================================

og_annotation <- data.frame(
  OG_Group = og_groups[genes_row_order],
  row.names = genes_row_order
)

# =============================================================================
# Build column annotation
# =============================================================================

all_categorical <- colnames(sample_info)[sapply(sample_info, function(x)
  is.character(x) | is.factor(x))]
all_categorical <- all_categorical[all_categorical != "SampleID"]

valid_annotation_vars <- intersect(annotation_vars, all_categorical)
if (length(valid_annotation_vars) == 0) {
  valid_annotation_vars <- all_categorical[1]
}

annotation_col <- sample_info[, valid_annotation_vars, drop = FALSE]

ann_colors <- list()
for (var_name in valid_annotation_vars) {
  vals <- unique(annotation_col[[var_name]])
  if (var_name == "Lifecycle_Stage") {
    ann_colors[[var_name]] <- lifecycle_colors[intersect(names(lifecycle_colors), vals)]
  } else if (var_name == "Isolate") {
    ann_colors[[var_name]] <- isolate_colors[intersect(names(isolate_colors), vals)]
  } else {
    n_colors <- length(vals)
    cols <- colorRampPalette(brewer.pal(max(3, min(n_colors, 12)), "Set3"))(n_colors)
    names(cols) <- vals
    ann_colors[[var_name]] <- cols
  }
}

# Add OG group colors to annotation color list
ann_colors[["OG_Group"]] <- og_colors[intersect(names(og_colors), unique(og_annotation$OG_Group))]

# =============================================================================
# Plot and save heatmap
# =============================================================================

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
out_file <- file.path(output_dir, "Heatmap_specific_gene_list_lifecycle_OGblocks.pdf")

message("Saving heatmap to: ", out_file)

pdf(out_file, width = 12, height = max(6, length(genes_row_order) * 0.4 + 4))
pheatmap(
  heatmap_centered,
  annotation_col    = annotation_col,
  annotation_row    = og_annotation,      # ### NEW: row annotation bar
  annotation_colors = ann_colors,
  cluster_rows      = FALSE,              # ### CHANGED: respect OG block order
  cluster_cols      = FALSE,
  gaps_col          = lifecycle_gaps,
  gaps_row          = row_gaps,           # ### NEW: gap between OG blocks
  show_rownames     = TRUE,
  show_colnames     = TRUE,
  color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  main              = sprintf("Specific Gene List (n=%d) — lifecycle ordered, OG blocks", length(genes_row_order))
)
dev.off()

message("Done! Heatmap saved to: ", out_file)