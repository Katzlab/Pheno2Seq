# =============================================================================
# Panel 3A — GO enrichment bubble plots
#
# This script reads curated GO terms and the original enrichment CSV files,
# filters to the curated GO list, and creates bubble plots summarizing enriched
# GO categories across lifecycle comparisons.
#
# Final workflow:
#   1) Run enrichment pipeline (Enrichment_pipeline_Annotated.R) to get the enriched GOterms 
#   2) Run this script to generate the bubble plots
#   2) Export each plot as SVG/PDF/PNG
#   3) Assemble the final figure panel manually in Illustrator
# =============================================================================

library(dplyr)
library(readr)
library(ggplot2)
library(forcats)
library(purrr)

# =============================================================================
# CONFIGURATION
# =============================================================================

# Curated GO term list with categories
CURATED_FILE <- "ALL_Enriched_GOterms_categorized.tsv"

# Lifecycle ordering for comparisons
lifecycle_order <- c(
  "mu_Adult vs un_Schizont",
  "un_Schizont vs un_Juvenile",
  "un_Adult vs zl_Zerfall",
  "zl_Zerfall vs mu_Schizont"
)

# Color palette matching the lifecycle stages from the figure
# Individual life stage colors
lifestage_colors <- c(
  "mu_Adult" = "#3182bd",      # Adult multinucleate (blue)
  "un_Schizont" = "#006d2c",   # Schizont uninucleate (green)
  "un_Juvenile" = "#c7e9c0",   # Juvenile uninucleate (light green)
  "un_Adult" = "#74c476",      # Adult uninucleate (medium green)
  "zl_Zerfall" = "#c51b8a",    # Zerfall (magenta/pink)
  "mu_Schizont" = "#114593ff"  # Schizont multinucleate (dark blue)
)

# Category renaming and merging function
rename_categories <- function(category) {
  case_when(
    category %in% c("Nuclear organization", "Chromatin") ~ "Nuclear Organization/Chromatin",
    category == "Protein Degradation" ~ "Epigenetics",
    TRUE ~ category
  )
}

# Function to determine which life stage genes are enriched in
get_enriched_lifestage <- function(comparison, regulation) {
  # Parse comparison to get the two stages
  # Format: "stage1 vs stage2"
  # UP means enriched in stage1, DOWN means enriched in stage2
  
  sapply(1:length(comparison), function(i) {
    comp <- as.character(comparison[i])
    reg <- as.character(regulation[i])
    
    # Split comparison
    stages <- strsplit(comp, " vs ")[[1]]
    stage1 <- stages[1]
    stage2 <- stages[2]
    
    # Return the enriched stage based on regulation
    if (reg == "UP") {
      return(stage1)
    } else {
      return(stage2)
    }
  })
}

# Function to wrap long text into two lines
wrap_text <- function(text, max_width = 40) {
  sapply(text, function(x) {
    if (nchar(x) > max_width) {
      # Find a good break point (space) near the middle
      words <- strsplit(x, " ")[[1]]
      line1 <- ""
      line2 <- ""
      current_line <- 1
      
      for (word in words) {
        if (current_line == 1 && nchar(paste(line1, word)) < max_width) {
          line1 <- ifelse(line1 == "", word, paste(line1, word))
        } else {
          current_line <- 2
          line2 <- ifelse(line2 == "", word, paste(line2, word))
        }
      }
      
      if (line2 == "") {
        return(x)
      } else {
        return(paste(line1, line2, sep = "\n"))
      }
    } else {
      return(x)
    }
  }, USE.NAMES = FALSE)
}

# =============================================================================
# 1. LOAD CURATED GO TERM LIST
# =============================================================================

message("Loading curated GO term list from: ", CURATED_FILE)
df_curated <- read_tsv(CURATED_FILE, show_col_types = FALSE)

# Extract the GO terms we want to plot and their categories
go_term_categories <- df_curated %>%
  dplyr::select(ID, Category) %>%
  distinct() %>%
  filter(!is.na(ID), !is.na(Category)) %>%
  mutate(Category = rename_categories(Category))

message("Found ", nrow(go_term_categories), " unique GO terms with categories")
message("Categories: ", paste(unique(go_term_categories$Category), collapse = ", "))

# =============================================================================
# 2. FIND AND LOAD ORIGINAL CSV FILES
# =============================================================================

message("\nSearching for original CSV files...")

# Find all CSV files matching the pattern
csv_files <- list.files(
  path = ".",
  pattern = "_(UP|DOWN)_(ALL|BP|MF|CC)\\.csv$",
  full.names = TRUE
)

if (length(csv_files) == 0) {
  stop("No CSV files found! Looking for files like *_UP_BP.csv, *_DOWN_CC.csv, etc.")
}

message("Found ", length(csv_files), " CSV files")

# =============================================================================
# 3. PARSE FILENAME FUNCTION
# =============================================================================

parse_csv_filename <- function(fname) {
  base <- basename(fname)
  
  # Extract ontology (BP, MF, CC, ALL)
  ontology <- if (grepl("_BP\\.csv$", base)) "BP"
  else if (grepl("_MF\\.csv$", base)) "MF"
  else if (grepl("_CC\\.csv$", base)) "CC"
  else if (grepl("_ALL\\.csv$", base)) "ALL"
  else NA
  
  # Extract regulation (UP or DOWN)
  regulation <- if (grepl("_UP_", base)) "UP"
  else if (grepl("_DOWN_", base)) "DOWN"
  else NA
  
  # Remove regulation and ontology to get comparison
  base_clean <- sub(paste0("_", regulation, "_", ontology, "\\.csv$"), "", base)
  
  # Split comparison (e.g., "mu_Adult_vs_un_Schizont")
  base_clean <- gsub("_vs_", " vs ", base_clean)
  
  list(
    comparison = base_clean,
    regulation = regulation,
    ontology = ontology,
    filename = fname
  )
}

# =============================================================================
# 4. LOAD ALL CSV FILES
# =============================================================================

message("\nLoading CSV files...")

load_csv_data <- function(fname) {
  meta <- parse_csv_filename(fname)
  
  df <- tryCatch(
    read_csv(fname, show_col_types = FALSE),
    error = function(e) {
      message("  Warning: Could not read ", basename(fname), ": ", e$message)
      return(NULL)
    }
  )
  
  if (is.null(df) || nrow(df) == 0) return(NULL)
  
  # Check for required columns
  required_cols <- c("ID", "Description", "p.adjust", "Count")
  if (!all(required_cols %in% colnames(df))) {
    message("  Warning: ", basename(fname), " missing required columns")
    return(NULL)
  }
  
  # Add metadata
  df <- df %>%
    mutate(
      Comparison = meta$comparison,
      Regulation = meta$regulation,
      Ontology = meta$ontology,
      Source_File = basename(fname)
    )
  
  return(df)
}

# Load all CSV files and combine
df_all <- map_df(csv_files, load_csv_data)

if (nrow(df_all) == 0) {
  stop("No data loaded from CSV files!")
}

message("Loaded ", nrow(df_all), " total GO terms from CSV files")

# =============================================================================
# 5. FILTER FOR CURATED GO TERMS ONLY
# =============================================================================

message("\nFiltering for curated GO terms...")

df_filtered <- df_all %>%
  # Keep only GO terms in our curated list
  filter(ID %in% go_term_categories$ID) %>%
  # Add category information
  left_join(go_term_categories, by = "ID") %>%
  # Ensure we have a category
  filter(!is.na(Category))

message("After filtering for curated terms: ", nrow(df_filtered), " rows")

# =============================================================================
# 6. DATA PREPARATION
# =============================================================================

df <- df_filtered %>%
  mutate(
    # Ensure Count is numeric
    Count = as.numeric(Count),
    
    # Calculate -log10(p.adjust)
    neg_log_p = -log10(p.adjust),
    
    # Ensure Regulation is a factor
    Regulation = factor(Regulation, levels = c("UP", "DOWN")),
    
    # Ensure Comparison follows lifecycle order
    Comparison = factor(Comparison, levels = lifecycle_order),
    
    # Use Category as Root for plotting
    Root = Category,
    
    # Determine which life stage genes are enriched in
    Enriched_Stage = get_enriched_lifestage(Comparison, Regulation),
    
    # Make Enriched_Stage a factor with proper ordering
    Enriched_Stage = factor(Enriched_Stage, 
                            levels = c("mu_Adult", "un_Adult", "un_Schizont", 
                                       "un_Juvenile", "zl_Zerfall", "mu_Schizont")),
    
    # Wrap long descriptions
    Description_wrapped = wrap_text(Description, max_width = 40)
  ) %>%
  
  # Filter for significant terms
  filter(p.adjust < 0.05) %>%
  
  # Filter for minimum gene count (remove NA counts too)
  filter(!is.na(Count), Count >= 3) %>%
  
  # Remove any with NA Comparison (not in lifecycle order)
  filter(!is.na(Comparison))

message("After filtering p.adjust < 0.05 and Count >= 3: ", nrow(df), " terms")

# Check for any data quality issues
if (any(is.na(df$Count))) {
  message("WARNING: Found ", sum(is.na(df$Count)), " terms with NA Count values")
}

# Check unique comparisons
message("\nComparisons found:")
for (comp in levels(df$Comparison)) {
  n <- sum(df$Comparison == comp, na.rm = TRUE)
  if (n > 0) {
    message("  ", comp, ": ", n, " terms")
  }
}

# Check unique categories
message("\nCategories found:")
cat_summary <- df %>%
  group_by(Root) %>%
  summarise(n_terms = n(), .groups = "drop") %>%
  arrange(desc(n_terms))

print(cat_summary)

# =============================================================================
# 7. ORDER TERMS FOR CONSISTENT DISPLAY
# =============================================================================

# Order GO terms within each category alphabetically
df <- df %>%
  arrange(Root, Description) %>%
  mutate(
    Description_wrapped = factor(Description_wrapped, levels = unique(Description_wrapped)),
    Root = factor(Root, levels = unique(Root)),
    Comparison = droplevels(Comparison)
  )

# Additional cleanup: ensure no empty descriptions
df <- df %>%
  filter(!is.na(Description), Description != "")


# =============================================================================
# 8. SAVE PROCESSED DATA
# =============================================================================

write_csv(df, "GO_DNA_processed_for_plotting.csv")
message("\nSaved processed data to: GO_DNA_processed_for_plotting.csv")

# =============================================================================
# 9. BUBBLE PLOT FUNCTION
# =============================================================================

create_bubble_plot <- function(df, title_suffix = "") {
  
  # Drop unused factor levels to avoid empty facets
  df <- df %>%
    mutate(
      Root = droplevels(Root),
      Description_wrapped = droplevels(Description_wrapped),
      Comparison = droplevels(Comparison)
    )
  
  # Remove any Description that has zero rows of actual data
  descriptions_with_data <- df %>%
    group_by(Description_wrapped) %>%
    summarise(n = n(), .groups = "drop") %>%
    filter(n > 0) %>%
    pull(Description_wrapped)
  
  df <- df %>%
    filter(Description_wrapped %in% descriptions_with_data)
  
  # Reorder factor levels based on actual data
  df <- df %>%
    mutate(Description_wrapped = factor(Description_wrapped, levels = unique(Description_wrapped)))
  
  if (nrow(df) == 0) {
    message("    Warning: No data to plot for ", title_suffix)
    return(NULL)
  }
  
  # Create plot
  p <- ggplot(df, aes(x = Comparison, y = Description_wrapped)) +
    geom_point(aes(size = Count, fill = Enriched_Stage), 
               shape = 21, color = "white", stroke = 0.3, alpha = 0.9) +  # Filled circles with white border
    
    # Color scheme based on lifecycle stages
    scale_fill_manual(
      values = lifestage_colors,
      name = "Enriched in life stage",
      drop = FALSE
    ) +
    
    # Keep all comparisons on x-axis even if no data
    scale_x_discrete(drop = FALSE) +
    
    # Size scale for gene count - larger range for better visibility
    scale_size_continuous(
      range = c(4, 20),
      name = "Gene count",
      breaks = c(5, 10, 15, 20)
    ) +
    
    # Override guides to ensure size legend shows properly
    guides(
      fill = guide_legend(override.aes = list(size = 5)),
      size = guide_legend(override.aes = list(fill = "grey50", alpha = 0.9))
    ) +
    
    # Facet by category (Root) with labels on the right
    facet_grid(Root ~ ., scales = "free_y", space = "free_y") +
    
    # Theme
    theme_minimal(base_size = 13) +
    theme(
      # X-axis text
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7, face = "bold"),
      
      # Y-axis text (GO terms) - larger and bold
      axis.text.y = element_text(size = 7, hjust = 1, face = "plain"),
      
      # Facet strip text (category labels on the right)
      strip.text.y.right = element_text(
        angle = 0, 
        face = "bold", 
        size = 7, 
        hjust = 0.5,
        margin = margin(l = 5, r = 5)
      ),
      
      # Strip background (category boxes)
      strip.background = element_rect(fill = "grey90", color = "grey50", linewidth = 0.5),
      
      # Panel spacing and borders
      panel.spacing = unit(0.5, "lines"),
      panel.border = element_rect(color = "grey80", fill = NA, linewidth = 0.5),
      
      # Grid lines
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      
      # Background
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      
      # Legend
      legend.position = "right",
      legend.box = "vertical",
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 13, face = "bold"),
      
      # Title
      plot.title = element_text(face = "bold", size = 15),
      
      # Margins
      plot.margin = margin(10, 10, 10, 10)
    ) +
    
    # Labels
    labs(
      title = paste0("GO Enrichment — DNA-related processes", title_suffix),
      x = "Comparison",
      y = NULL
    )
  
  return(p)
}

# =============================================================================
# 10. GENERATE PLOTS
# =============================================================================

message("\n=== Generating bubble plots ===\n")

# Plot 1: All terms together
p_all <- create_bubble_plot(df, " (All Ontologies)")
if (!is.null(p_all)) {
  ggsave("GO_DNA_bubble_ALL.svg", p_all, width = 18, height = 20, dpi = 300, bg = "white")
  ggsave("GO_DNA_bubble_ALL.pdf", p_all, width = 18, height = 20, dpi = 300, bg = "white")
  message("✓ Saved: GO_DNA_bubble_ALL.svg and .pdf")
} else {
  message("⊗ Skipping ALL — no data")
}

# Plot 2-4: Separate by ontology
ontologies <- list(
  BP = "Biological Process",
  MF = "Molecular Function",
  CC = "Cellular Component"
)

for (onto in names(ontologies)) {
  df_onto <- df %>% filter(Ontology == onto)
  
  if (nrow(df_onto) > 0) {
    p <- create_bubble_plot(df_onto, paste0(" (", ontologies[[onto]], ")"))
    
    if (!is.null(p)) {
      filename_svg <- paste0("GO_DNA_bubble_", onto, ".svg")
      filename_pdf <- paste0("GO_DNA_bubble_", onto, ".pdf")
      ggsave(filename_svg, p, width = 18, height = 20, dpi = 300, bg = "white")
      ggsave(filename_pdf, p, width = 18, height = 20, dpi = 300, bg = "white")
      message("✓ Saved: ", filename_svg, " and .pdf")
    } else {
      message("⊗ Skipping ", onto, " — plotting failed")
    }
  } else {
    message("⊗ Skipping ", onto, " — no data")
  }
}

# =============================================================================
# 11. SUMMARY STATISTICS
# =============================================================================

message("\n=== Summary Statistics ===\n")

# Overall summary
message("Total terms plotted: ", nrow(df))
message("Unique GO terms: ", n_distinct(df$ID))
message("Unique categories: ", n_distinct(df$Root))
message("Comparisons with data: ", n_distinct(df$Comparison))

# Per-comparison summary
comp_summary <- df %>%
  group_by(Comparison, Regulation) %>%
  summarise(
    n_terms = n(),
    n_categories = n_distinct(Root),
    avg_count = mean(Count),
    avg_neg_log_p = mean(neg_log_p),
    .groups = "drop"
  ) %>%
  arrange(Comparison, Regulation)

write_csv(comp_summary, "GO_DNA_comparison_summary.csv")
message("\n✓ Saved comparison summary to: GO_DNA_comparison_summary.csv")

print(comp_summary)

# Per-category summary
cat_detail <- df %>%
  group_by(Root, Comparison, Regulation) %>%
  summarise(
    n_terms = n(),
    avg_count = mean(Count),
    avg_neg_log_p = mean(neg_log_p),
    .groups = "drop"
  ) %>%
  arrange(Root, Comparison, Regulation)

write_csv(cat_detail, "GO_DNA_category_detail.csv")
message("\n✓ Saved category details to: GO_DNA_category_detail.csv")

# =============================================================================
# FINAL MESSAGE
# =============================================================================

message("\n", rep("=", 70))
message("✅ All done! Files generated:")
message("   • GO_DNA_processed_for_plotting.csv (processed data)")
message("   • GO_DNA_bubble_ALL.svg/.pdf (all ontologies)")
message("   • GO_DNA_bubble_BP.svg/.pdf (Biological Process)")
message("   • GO_DNA_bubble_MF.svg/.pdf (Molecular Function)")
message("   • GO_DNA_bubble_CC.svg/.pdf (Cellular Component)")
message("   • GO_DNA_comparison_summary.csv (summary by comparison)")
message("   • GO_DNA_category_detail.csv (summary by category)")
message(rep("=", 70))
message("\nData loaded from ", length(csv_files), " original CSV files")
message("GO terms curated from: ", CURATED_FILE)

# =============================================================================
# Panel 3B — GO enrichment gene × GO-term heatmap
#
# This script expands the enrichment table into a long format where each gene
# is linked to each GO term it appears in. It then creates a heatmap showing
# gene overlap across enriched GO descriptions.
#
# Final workflow:
#   1) Run this script to generate the heatmap and overlap tables
#   2) Export plots as PDF/PNG
#   3) Assemble into the final figure panel in Illustrator
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# =============================================================================
# 1. LOAD DATA
# =============================================================================
df <- read.delim("Enriched_GOterms.tsv", stringsAsFactors = FALSE)

# =============================================================================
# 2. EXPAND GENE LISTS
# =============================================================================

# ── 2. Explode geneID column (/ separated) into one row per gene ──────────────
long <- df %>%
  select(Comparison_Description, Description, Category, Regulation, geneID) %>%
  separate_rows(geneID, sep = "/") %>%
  rename(SeqName = geneID) %>%
  filter(nchar(trimws(SeqName)) > 0) %>%
  distinct()                          # remove any exact duplicates

cat(sprintf("Long table: %d rows | %d unique genes | %d unique GO terms\n",
            nrow(long),
            n_distinct(long$SeqName),
            n_distinct(long$Description)))

# =============================================================================
# 3. FIND GENES PRESENT IN MULTIPLE GO TERMS
# =============================================================================

write.table(long, "GO_long_table.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
cat("Saved: GO_long_table.tsv\n")

# =============================================================================
# 4. BUILD HEATMAP MATRIX
# =============================================================================
gene_go_counts <- long %>%
  group_by(SeqName) %>%
  summarise(
    n_GO_terms      = n_distinct(Description),
    GO_terms        = paste(sort(unique(Description)), collapse = " | "),
    Comparisons     = paste(sort(unique(Comparison_Description)), collapse = " | "),
    .groups = "drop"
  ) %>%
  arrange(desc(n_GO_terms))

overlapping_genes <- gene_go_counts %>% filter(n_GO_terms > 1)

cat(sprintf("\nGenes appearing in >1 GO term: %d\n", nrow(overlapping_genes)))
if (nrow(overlapping_genes) > 0) {
  print(as.data.frame(overlapping_genes), row.names = FALSE)
}

write.table(gene_go_counts,     "GO_gene_goterm_counts.tsv",   sep = "\t", row.names = FALSE, quote = FALSE)
write.table(overlapping_genes,  "GO_gene_goterm_overlap.tsv",  sep = "\t", row.names = FALSE, quote = FALSE)
cat("Saved: GO_gene_goterm_counts.tsv\n")
cat("Saved: GO_gene_goterm_overlap.tsv\n")

# ── 5. Build heatmap matrix: unique genes × GO Descriptions ──────────────────
# Cell value: 1 = gene present in that GO term, 0 = absent
# Faceted by Comparison_Description so you can see context

# Use only unique SeqName × Description combinations
heatmap_mat <- long %>%
  select(SeqName, Description, Comparison_Description, Regulation) %>%
  distinct() %>%
  mutate(present = 1)

# Order genes: those in most GO terms first
gene_order <- gene_go_counts %>% arrange(desc(n_GO_terms)) %>% pull(SeqName)

# Order GO terms: by Category then Description
go_order <- long %>%
  select(Description, Category) %>%
  distinct() %>%
  arrange(Category, Description) %>%
  pull(Description) %>%
  unique()

heatmap_mat <- heatmap_mat %>%
  mutate(
    SeqName     = factor(SeqName,     levels = rev(gene_order)),
    Description = factor(Description, levels = go_order)
  )

# =============================================================================
# 5. PLOT HEATMAP
# =============================================================================

n_comparisons <- n_distinct(heatmap_mat$Comparison_Description)
n_genes       <- n_distinct(heatmap_mat$SeqName)
n_terms       <- n_distinct(heatmap_mat$Description)

# Color tiles by Regulation (UP / DOWN)
regulation_colors <- c("UP" = "#D55E00", "DOWN" = "#0072b2")

p_heatmap <- ggplot(heatmap_mat,
                    aes(x = Description, y = SeqName, fill = Regulation)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_manual(values = regulation_colors,
                    name   = "Regulation",
                    na.value = "grey90") +
  facet_wrap(~ Comparison_Description, ncol = 1, scales = "free_y") +
  labs(
    title = "Gene × GO Term Heatmap",
    x     = "GO Description",
    y     = "Gene (SeqName)"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y      = element_text(size = 6),
    strip.text       = element_text(size = 8, face = "bold"),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12),
    panel.grid       = element_blank(),
    legend.position  = "top"
  )

# Dynamic sizing based on number of genes / terms
plot_width  <- max(10, n_terms  * 0.35 + 4)
plot_height <- max(8,  n_genes  * 0.18 * n_comparisons + 3)

ggsave("Figure_GO_heatmap.png", p_heatmap,
       width = plot_width, height = plot_height, dpi = 300, limitsize = FALSE)
ggsave("Figure_GO_heatmap.pdf", p_heatmap,
       width = plot_width, height = plot_height, limitsize = FALSE)

cat(sprintf("\nSaved: Figure_GO_heatmap.png / .pdf  (%.1f x %.1f in)\n",
            plot_width, plot_height))

cat("\nDone. Output files:\n")
cat("  GO_long_table.tsv             (one row per gene per GO term)\n")
cat("  GO_gene_goterm_counts.tsv     (all genes: how many GO terms each appears in)\n")
cat("  GO_gene_goterm_overlap.tsv    (only genes appearing in >1 GO term)\n")
cat("  Figure_GO_heatmap.png/pdf     (gene × GO term heatmap, coloured by UP/DOWN)\n")