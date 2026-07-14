# ==============================================================================
# DESeq2 Differential Expression Pipeline with Optional Batch Correction
# ==============================================================================
# This script performs differential expression analysis from a raw count matrix
# using DESeq2. It supports multiple batch-handling strategies, including:
#   1. Including batch in the design formula
#   2. ComBat-seq correction
#   3. RUVSeq-based unwanted variation adjustment
#   4. SVA-based surrogate variable adjustment
#
# The pipeline also generates QC plots, PCA visualizations, heatmaps, volcano
# plots, MA plots, result tables, and a comparison summary.
# ==============================================================================

# ==============================================================================
# 1. Package setup
# ==============================================================================

install_if_missing <- function(pkgs) {
  to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(to_install)) {
    install.packages(to_install, repos = "https://cloud.r-project.org")
  }
}

bioc_install_if_missing <- function(pkgs) {
  to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(to_install)) {
    if (!"BiocManager" %in% rownames(installed.packages())) {
      install.packages("BiocManager", repos = "https://cloud.r-project.org")
    }
    BiocManager::install(to_install, ask = FALSE, update = FALSE)
  }
}

install_if_missing(c("ggplot2", "pheatmap", "RColorBrewer", "VennDiagram"))
bioc_install_if_missing(c("DESeq2", "edgeR", "EnhancedVolcano", "sva", "RUVSeq"))

library(DESeq2)
library(edgeR)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(EnhancedVolcano)
library(VennDiagram)
library(sva)
library(RUVSeq)

# ==============================================================================
# 2. Load configuration
# ==============================================================================

config_file <- "config_with_zerfall_sva.txt"
if (!file.exists(config_file)) {
  stop("Configuration file 'config.txt' not found!")
}

config <- read.table(config_file, header = TRUE, sep = "\t", 
                     stringsAsFactors = FALSE, comment.char = "#")

get_config <- function(param_name, default = NULL) {
  val <- config$Value[config$Parameter == param_name]
  if (length(val) == 0) {
    if (is.null(default)) {
      stop("Required parameter '", param_name, "' not found in config.txt")
    }
    return(default)  # FIXED: was return(val[1])
  }
  return(val[1])
}

# File paths
count_matrix_file <- get_config("count_matrix_file")
sample_metadata_file <- get_config("sample_metadata_file")
comparisons_file <- get_config("comparisons_file")
output_dir <- get_config("output_dir", "DESeq2_Results")

# Filtering parameters
MIN_REPS <- as.numeric(get_config("min_replicates", 2))
MIN_CPM <- as.numeric(get_config("min_cpm", 1))

# DE thresholds
PADJ_CUTOFF <- as.numeric(get_config("padj_cutoff", 0.05))
LOG2FC_CUTOFF <- as.numeric(get_config("log2fc_cutoff", 1.0))

# Batch correction parameters
batch_correction_method <- get_config("batch_correction_method", "none")
batch_variable <- get_config("batch_variable", "Batch")
grouping_variable <- get_config("grouping_variable", "Condition")
top_variable_genes <- as.numeric(get_config("top_variable_genes", 4000))

# Optional: samples to exclude
samples_to_exclude <- get_config("samples_to_exclude", "")
if (samples_to_exclude != "") {
  samples_to_exclude <- unlist(strsplit(samples_to_exclude, ","))
  samples_to_exclude <- trimws(samples_to_exclude)
} else {
  samples_to_exclude <- character(0)
}

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

message("Configuration loaded successfully:")
message("  Batch correction method: ", batch_correction_method)
if (batch_correction_method != "none") {
  message("  Batch variable: ", batch_variable)
}
message("  Grouping variable: ", grouping_variable)

# ==============================================================================
# 3. Define plot aesthetics
# ==============================================================================

stage_colors <- c(
  "Juvenile" = "#009E73",
  "Adult"    = "#E69F00",
  "Schizont" = "#56B4E9",
  "Zerfall"  = "#D55E00"
)
isolate_shapes <- c("mu" = 16, "un" = 17, "zl" = 15)


# ==============================================================================
# 4. Load count matrix
# ==============================================================================

message("\nLoading count matrix: ", count_matrix_file)

raw_counts <- read.table(count_matrix_file, header = TRUE, sep = "\t", 
                         check.names = FALSE, quote = "", comment.char = "", 
                         stringsAsFactors = FALSE, row.names = 1)

counts_df <- as.matrix(raw_counts)
mode(counts_df) <- "numeric"
counts_df <- round(counts_df)

# Remove specified samples
if (length(samples_to_exclude) > 0) {
  present_to_remove <- intersect(samples_to_exclude, colnames(counts_df))
  if (length(present_to_remove) > 0) {
    message("Removing samples: ", paste(present_to_remove, collapse = ", "))
    counts_df <- counts_df[, setdiff(colnames(counts_df), present_to_remove), drop = FALSE]
  }
}

message("Counts loaded. Dimensions: ", nrow(counts_df), " genes x ", 
        ncol(counts_df), " samples")

write.table(data.frame(Gene = rownames(counts_df), counts_df, check.names = FALSE),
            file = file.path(output_dir, "00_raw_counts_matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)


# ==============================================================================
# 5. Load sample metadata
# ==============================================================================

message("\nLoading sample metadata: ", sample_metadata_file)

sample_info <- read.table(sample_metadata_file, header = TRUE, sep = "\t", 
                          stringsAsFactors = FALSE, check.names = FALSE)

colnames(sample_info)[1] <- "SampleID"
rownames(sample_info) <- sample_info$SampleID

# Match samples
common_samples <- intersect(colnames(counts_df), sample_info$SampleID)
if (length(common_samples) < 2) {
  stop("Not enough common samples between count matrix and metadata.")
}

counts_df <- counts_df[, common_samples, drop = FALSE]
sample_info <- sample_info[common_samples, , drop = FALSE]

message("Samples matched: ", ncol(counts_df))

# Check for grouping and batch variables
if (!grouping_variable %in% colnames(sample_info)) {
  stop("Grouping variable '", grouping_variable, "' not found in sample metadata!")
}

if (batch_correction_method != "none" && !batch_variable %in% colnames(sample_info)) {
  stop("Batch variable '", batch_variable, "' not found in sample metadata!")
}

cat("\nSample summary by", grouping_variable, ":\n")
print(table(sample_info[[grouping_variable]]))

if (batch_correction_method != "none") {
  cat("\nBatch distribution:\n")
  print(table(sample_info[[batch_variable]]))
  cat("\nCondition vs Batch:\n")
  print(table(sample_info[[grouping_variable]], sample_info[[batch_variable]]))
}


# ==============================================================================
# 6. Load comparison table
# ==============================================================================


message("\nLoading comparisons: ", comparisons_file)

comp_table <- read.table(comparisons_file, header = TRUE, sep = "\t", 
                         stringsAsFactors = FALSE, check.names = FALSE)

required_cols <- c("Name", "Numerator", "Denominator")
if (!all(required_cols %in% colnames(comp_table))) {
  stop("Comparisons file must contain columns: ", paste(required_cols, collapse = ", "))
}

if (!"Description" %in% colnames(comp_table)) {
  comp_table$Description <- paste(comp_table$Numerator, "vs", comp_table$Denominator)
}

message("Number of comparisons: ", nrow(comp_table))


# ==============================================================================
# 7. Exploratory plots before filtering
# ==============================================================================


pdf(file.path(output_dir, "01_TotalReads_perSample.pdf"), width = 12, height = 6)
par(mar = c(10, 5, 4, 2))
barplot(colSums(counts_df), las = 2, main = "Total Reads per Sample",
        ylab = "Number of Reads", cex.names = 0.7, col = "steelblue")
dev.off()

pdf(file.path(output_dir, "01_Boxplot_RawCounts.pdf"), width = 12, height = 6)
par(mar = c(10, 5, 4, 2))
boxplot(log10(counts_df + 1), las = 2, main = "Raw Read Counts (log10)",
        ylab = "log10(Counts + 1)", cex.axis = 0.7, col = "lightblue")
dev.off()


# ==============================================================================
# 8. Filter genes by CPM
# ==============================================================================


message("\nFiltering genes by CPM...")
cpm_data <- cpm(counts_df)
keep_genes <- rowSums(cpm_data >= MIN_CPM) >= MIN_REPS
filtered_counts <- counts_df[keep_genes, , drop = FALSE]

message("Genes before filtering: ", nrow(counts_df))
message("Genes after filtering:  ", nrow(filtered_counts))

write.table(data.frame(Gene = rownames(filtered_counts), filtered_counts, check.names = FALSE),
            file = file.path(output_dir, paste0("02_filtered_counts_CPM", MIN_CPM, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)


# ==============================================================================
# 9. Batch effect assessment before correction
# ==============================================================================

message("\n=== BATCH EFFECT ASSESSMENT ===")

# PCA on raw filtered counts
dds_temp <- DESeqDataSetFromMatrix(countData = filtered_counts, 
                                   colData = sample_info, 
                                   design = ~ 1)
dds_temp <- estimateSizeFactors(dds_temp)
vsd_raw <- vst(dds_temp, blind = TRUE)

# Get plotting variables
pca_vars <- colnames(sample_info)[sapply(sample_info, function(x) is.character(x) | is.factor(x))]
pca_vars <- pca_vars[pca_vars != "SampleID"]

# Always try to visualize batch effects BEFORE correction if a batch variable is defined
if (!is.null(batch_variable) && batch_variable %in% colnames(sample_info)) {
  
  message("Generating PCA plots BEFORE batch correction using variable: ", batch_variable)
  
  # PCA colored only by batch
  pcaData_batch <- plotPCA(vsd_raw, intgroup = batch_variable, returnData = TRUE)
  percentVar_batch <- round(100 * attr(pcaData_batch, "percentVar"))
  
  p_batch <- ggplot(
    pcaData_batch,
    aes(x = PC1, y = PC2, color = .data[[batch_variable]])
  ) +
    geom_point(size = 4) +
    xlab(paste0("PC1: ", percentVar_batch[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar_batch[2], "% variance")) +
    theme_bw(base_size = 14) +
    ggtitle("PCA - Colored by Batch (Before Correction)")
  
  print(p_batch)
  
  pdf(file.path(output_dir, "03_PCA_by_Batch_before_correction.pdf"), width = 10, height = 8)
  print(p_batch)
  dev.off()
  
  # PCA colored by condition and shaped by batch
  pcaData_both <- plotPCA(vsd_raw, intgroup = c(grouping_variable, batch_variable), 
                          returnData = TRUE)
  
  p_both <- ggplot(
    pcaData_both,
    aes(x = PC1, y = PC2,
        color = .data[[grouping_variable]],
        shape = as.factor(.data[[batch_variable]]))
  ) +
    geom_point(size = 4) +
    xlab(paste0("PC1: ", percentVar_batch[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar_batch[2], "% variance")) +
    theme_bw(base_size = 14) +
    ggtitle("PCA - Condition vs Batch (Before Correction)")
  
  print(p_both)
  
  pdf(file.path(output_dir, "03_PCA_Condition_vs_Batch_before.pdf"), width = 10, height = 8)
  print(p_both)
  dev.off()
  
} else {
  message("Skipping 'before correction' PCA: batch variable not found or not defined")
}


# ==============================================================================
# 10. Apply batch correction or update the design
# ==============================================================================

message("\n=== APPLYING BATCH CORRECTION ===")
message("Method: ", batch_correction_method)

corrected_counts <- filtered_counts
design_formula <- as.formula(paste("~", grouping_variable))

if (batch_correction_method == "combat") {
  # Combat-seq batch correction
  message("Running Combat-seq...")
  
  batch_vector <- sample_info[[batch_variable]]
  condition_model <- model.matrix(~ sample_info[[grouping_variable]])
  
  corrected_counts <- ComBat_seq(
    counts = as.matrix(filtered_counts),
    batch = batch_vector,
    group = sample_info[[grouping_variable]],
    full_mod = TRUE
  )
  
  message("Combat-seq correction complete")
  
  write.table(data.frame(Gene = rownames(corrected_counts), corrected_counts, check.names = FALSE),
              file = file.path(output_dir, "02b_combat_corrected_counts.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  
} else if (batch_correction_method == "design") {
  # Include batch in design formula
  message("Including batch variable in design formula...")
  design_formula <- as.formula(paste("~", batch_variable, "+", grouping_variable))
  message("Design formula: ", deparse(design_formula))
  
} else if (batch_correction_method == "ruv") {
  # RUVSeq batch correction
  message("Running RUVSeq...")
  
  # Create preliminary DESeq object to identify control genes
  dds_prelim <- DESeqDataSetFromMatrix(countData = filtered_counts, 
                                       colData = sample_info, 
                                       design = design_formula)
  dds_prelim <- DESeq(dds_prelim)
  
  # Use empirical control genes (least DE genes)
  res_prelim <- results(dds_prelim)
  empirical_control <- rownames(res_prelim)[which(res_prelim$pvalue > 0.5)]
  
  message("Using ", length(empirical_control), " empirical control genes")
  
  # RUVg normalization
  set <- newSeqExpressionSet(as.matrix(filtered_counts))
  set_ruv <- RUVg(set, empirical_control, k = 1)
  
  # Add RUV factors to sample info
  sample_info$W_1 <- pData(set_ruv)$W_1
  
  # Update design to include RUV factors
  design_formula <- as.formula(paste("~ W_1 +", grouping_variable))
  message("Design formula with RUV: ", deparse(design_formula))
  
} else if (batch_correction_method == "sva") {
  # SVA - Surrogate Variable Analysis
  message("Running SVA...")
  
  dds_sva <- DESeqDataSetFromMatrix(countData = filtered_counts, 
                                    colData = sample_info, 
                                    design = design_formula)
  dds_sva <- estimateSizeFactors(dds_sva)
  
  # Normalize counts for SVA
  norm_counts_sva <- counts(dds_sva, normalized = TRUE)
  
  # Full model (with condition) and null model (intercept only)
  mod <- model.matrix(design_formula, data = sample_info)
  mod0 <- model.matrix(~ 1, data = sample_info)
  
  # Estimate surrogate variables
  svseq <- svaseq(norm_counts_sva, mod, mod0, n.sv = 2)
  
  message("Found ", svseq$n.sv, " surrogate variables")
  
  # Add SVs to sample info
  for (i in 1:svseq$n.sv) {
    sample_info[[paste0("SV", i)]] <- svseq$sv[, i]
  }
  
  # Update design to include SVs
  sv_terms <- paste0("SV", 1:svseq$n.sv, collapse = " + ")
  design_formula <- as.formula(paste("~", sv_terms, "+", grouping_variable))
  message("Design formula with SVA: ", deparse(design_formula))
  
} else if (batch_correction_method == "none") {
  message("No batch correction applied")
} else {
  stop("Unknown batch correction method: ", batch_correction_method)
}


# ==============================================================================
# 11. Create DESeq2 object and normalize
# ==============================================================================

message("\nCreating DESeq2 object...")

dds <- DESeqDataSetFromMatrix(countData = corrected_counts, 
                              colData = sample_info, 
                              design = design_formula)

dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)

write.table(data.frame(Gene = rownames(norm_counts), norm_counts, check.names = FALSE),
            file = file.path(output_dir, "03_normalized_counts.tsv"), 
            sep = "\t", quote = FALSE, row.names = FALSE)

message("Size factors:")
print(sizeFactors(dds))


# ==============================================================================
# 12. PCA after batch correction
# ==============================================================================

message("\nPerforming PCA after batch correction...")

vsd <- vst(dds, blind = FALSE)

# Identify categorical metadata variables
all_categorical <- colnames(sample_info)[sapply(sample_info, function(x) is.character(x) | is.factor(x))]
all_categorical <- all_categorical[all_categorical != "SampleID"]

plot_vars <- c("Stage", "Isolate")

# Verify required variables exist
missing_vars <- setdiff(plot_vars, colnames(sample_info))
if (length(missing_vars) > 0) {
  stop("These PCA variables are missing from metadata: ", paste(missing_vars, collapse = ", "))
}

message("PCA plot variables: ", paste(plot_vars, collapse = ", "))

# -----------------------------
# PCA by Stage + Isolate
# -----------------------------

pcaData <- plotPCA(vsd, intgroup = plot_vars, returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

p_pca <- ggplot(
  pcaData,
  aes(x = PC1, y = PC2, color = Stage, shape = Isolate)
) +
  geom_point(size = 4, alpha = 0.8) +
  scale_color_manual(values = stage_colors) +
  scale_shape_manual(values = isolate_shapes) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  ) +
  ggtitle(paste("PCA - After", batch_correction_method, "Correction"))

print(p_pca)

pdf(file.path(output_dir, "04_PCA_after_correction.pdf"), width = 10, height = 8)
print(p_pca)
dev.off()

# -----------------------------
# PCA colored by batch variable
# -----------------------------

if (batch_correction_method != "none") {
  
  message("Generating PCA colored by batch variable: ", batch_variable)
  
  # Safety check
  if (!(batch_variable %in% colnames(sample_info))) {
    stop("Batch variable not found in metadata: ", batch_variable)
  }
  
  pcaData_batch <- plotPCA(vsd, intgroup = batch_variable, returnData = TRUE)
  percentVar_batch <- round(100 * attr(pcaData_batch, "percentVar"))
  
  p_batch_after <- ggplot(
    pcaData_batch,
    aes(x = PC1, y = PC2, color = .data[[batch_variable]])
  ) +
    geom_point(size = 4, alpha = 0.8) +
    xlab(paste0("PC1: ", percentVar_batch[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar_batch[2], "% variance")) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "right",
      panel.grid.minor = element_blank()
    ) +
    ggtitle(paste("PCA - Colored by", batch_variable, "(After Correction)"))
  
  print(p_batch_after)
  
  pdf(file.path(output_dir, "04_PCA_by_Batch_after_correction.pdf"),
      width = 10, height = 8)
  print(p_batch_after)
  dev.off()
}

message("✓ PCA analysis complete!")

# ==============================================================================
# 13. Run DESeq2
# ==============================================================================


message("\nRunning DESeq2...")
dds <- DESeq(dds)
message("DESeq2 analysis complete!")


# ==============================================================================
# 14. Perform all comparisons
# ==============================================================================


message("\n", paste(rep("=", 60), collapse = ""))
message("PERFORMING DIFFERENTIAL EXPRESSION COMPARISONS")
message(paste(rep("=", 60), collapse = ""))

all_de_genes <- list()
all_de_genes_up <- list()
all_de_genes_down <- list()
comparison_summary <- data.frame()

for (i in 1:nrow(comp_table)) {
  comp_name <- comp_table$Name[i]
  numerator <- comp_table$Numerator[i]
  denominator <- comp_table$Denominator[i]
  description <- comp_table$Description[i]
  
  message("\n===== ", comp_name, " =====")
  message("Description: ", description)
  
  res <- results(dds, 
                 contrast = c(grouping_variable, numerator, denominator), 
                 alpha = PADJ_CUTOFF)
  
  res$baseMeanA <- rowMeans(counts(dds, normalized = TRUE)[, 
                                                           sample_info[[grouping_variable]] == numerator, drop = FALSE])
  res$baseMeanB <- rowMeans(counts(dds, normalized = TRUE)[, 
                                                           sample_info[[grouping_variable]] == denominator, drop = FALSE])
  
  # Convert to dataframe FIRST
  res_df <- as.data.frame(res)
  
  # THEN add columns
  res_df$GroupA <- numerator
  res_df$GroupB <- denominator
  res_df$baseMeanA <- res$baseMeanA
  res_df$baseMeanB <- res$baseMeanB
  
  # Reorder columns
  res_df <- res_df[, c(
    "GroupA", "GroupB",
    "baseMeanA", "baseMeanB",
    setdiff(colnames(res_df),
            c("GroupA", "GroupB", "baseMeanA", "baseMeanB"))
  )]
  
  res_df$padj[is.na(res_df$padj)] <- 1
  res_df <- res_df[order(res_df$pvalue), ]
  
  write.table(res_df, 
              file = file.path(output_dir, paste0(comp_name, "_all_results.tsv")), 
              sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)
  
  de_genes <- res_df[!is.na(res_df$log2FoldChange) & 
                       abs(res_df$log2FoldChange) >= LOG2FC_CUTOFF & 
                       res_df$padj <= PADJ_CUTOFF, ]
  
  all_de_genes[[comp_name]] <- rownames(de_genes)
  
  de_up <- de_genes[de_genes$log2FoldChange > 0, ]
  de_down <- de_genes[de_genes$log2FoldChange < 0, ]
  
  all_de_genes_up[[comp_name]] <- rownames(de_up)
  all_de_genes_down[[comp_name]] <- rownames(de_down)
  
  write.table(de_genes, 
              file = file.path(output_dir, paste0(comp_name, "_DE_genes_ALL.tsv")), 
              sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)
  write.table(de_up, 
              file = file.path(output_dir, paste0(comp_name, "_DE_genes_UP.tsv")), 
              sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)
  write.table(de_down, 
              file = file.path(output_dir, paste0(comp_name, "_DE_genes_DOWN.tsv")), 
              sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)
  
  message("  Total DE genes: ", nrow(de_genes))
  message("  Upregulated: ", nrow(de_up))
  message("  Downregulated: ", nrow(de_down))
  
  # Volcano plot
  pdf(file.path(output_dir, paste0(comp_name, "_volcano.pdf")), width = 10, height = 8)
  print(EnhancedVolcano(res_df, lab = rownames(res_df), 
                        x = "log2FoldChange", y = "padj",
                        title = comp_name, 
                        subtitle = description,
                        pCutoff = PADJ_CUTOFF, FCcutoff = LOG2FC_CUTOFF,
                        pointSize = 2, labSize = 3))
  dev.off()
  
  # MA plot
  pdf(file.path(output_dir, paste0(comp_name, "_MAplot.pdf")), width = 8, height = 6)
  plotMA(res, ylim = c(-5, 5), main = paste(comp_name, "\n", description))
  dev.off()
  
  comparison_summary <- rbind(comparison_summary, data.frame(
    Comparison = comp_name,
    Description = description,
    GroupA = numerator,
    GroupB = denominator,
    Total_genes = nrow(res_df),
    DE_genes = nrow(de_genes),
    Upregulated_A = nrow(de_up),
    Downregulated_A = nrow(de_down),
    stringsAsFactors = FALSE
  ))
}

write.table(comparison_summary, 
            file = file.path(output_dir, "00_comparison_summary.tsv"), 
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== COMPARISON SUMMARY ===\n")
print(comparison_summary)


# ==============================================================================
# 15. Heatmap generation
# ==============================================================================

message("\nGenerating heatmaps...")

# Get all categorical variables from sample_info
all_categorical <- colnames(sample_info)[sapply(sample_info, function(x) is.character(x) | is.factor(x))]
all_categorical <- all_categorical[all_categorical != "SampleID"]

message("Available categorical variables: ", paste(all_categorical, collapse = ", "))

# FIXED: Hardcode heatmap variables to Stage and Isolate
heatmap_vars <- c("Stage", "Isolate")

# Verify these variables exist in sample_info
missing_heatmap_vars <- setdiff(heatmap_vars, all_categorical)
if (length(missing_heatmap_vars) > 0) {
  stop("Required heatmap variables missing from metadata: ", 
       paste(missing_heatmap_vars, collapse = ", "))
}

message("Using for heatmap annotation: ", paste(heatmap_vars, collapse = ", "))

# Create annotation using the correct variables
annotation_col <- sample_info[, heatmap_vars, drop = FALSE]

# Generate colors - use direct indexing to avoid name collision
ann_colors <- list()
for (i in seq_along(heatmap_vars)) {
  var_name <- heatmap_vars[i]  # Store name in temporary variable
  unique_vals <- unique(sample_info[[var_name]])
  n_colors <- length(unique_vals)
  colors <- colorRampPalette(brewer.pal(max(3, min(n_colors, 12)), "Set3"))(n_colors)
  names(colors) <- unique_vals
  ann_colors[[var_name]] <- colors
}

log2_norm <- log2(norm_counts + 1)
heatmap_all_centered <- t(scale(t(log2_norm)))
heatmap_all_centered[is.na(heatmap_all_centered)] <- 0

gene_vars_all <- apply(heatmap_all_centered, 1, var)
top_genes_all <- names(sort(gene_vars_all, decreasing = TRUE)[1:min(top_variable_genes, length(gene_vars_all))])
heatmap_subset <- heatmap_all_centered[top_genes_all, ]

pdf(file.path(output_dir, "05_Heatmap_top_variable_genes.pdf"), width = 12, height = 16)
pheatmap(heatmap_subset, 
         annotation_col = annotation_col, 
         annotation_colors = ann_colors,
         cluster_rows = TRUE, 
         cluster_cols = TRUE, 
         show_rownames = FALSE, 
         show_colnames = TRUE,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), 
         main = sprintf("Top %d Variable Genes", length(top_genes_all)))
dev.off()

all_de_union <- unique(unlist(all_de_genes))
if (length(all_de_union) > 0) {
  heatmap_data <- log2_norm[all_de_union, ]
  heatmap_data_centered <- t(scale(t(heatmap_data)))
  heatmap_data_centered[is.na(heatmap_data_centered)] <- 0
  
  pdf(file.path(output_dir, "06_Heatmap_all_DE_genes.pdf"), width = 12, height = 16)
  pheatmap(heatmap_data_centered, 
           annotation_col = annotation_col, 
           annotation_colors = ann_colors,
           cluster_rows = TRUE, 
           cluster_cols = TRUE, 
           show_rownames = FALSE, 
           show_colnames = TRUE,
           color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), 
           main = sprintf("All DE Genes (n=%d)", length(all_de_union)))
  dev.off()
}


# ==============================================================================
# 17. Final summary
# ==============================================================================


cat("\n", paste(rep("=", 70), collapse = ""), "\n")
cat("ANALYSIS COMPLETE!\n")
cat(paste(rep("=", 70), collapse = ""), "\n\n")

cat("Batch correction method: ", batch_correction_method, "\n")
cat("Design formula:          ", deparse(design_formula), "\n\n")

cat("Results:\n")
cat("  Total genes analyzed:  ", nrow(filtered_counts), "\n")
cat("  Comparisons performed: ", nrow(comp_table), "\n")
cat("  Total unique DE genes: ", length(all_de_union), "\n\n")

cat("Output directory:      ", output_dir, "\n")
cat(paste(rep("=", 70), collapse = ""), "\n")


# ==============================================================================
# 18. Save session information
# ==============================================================================


sessionInfo()