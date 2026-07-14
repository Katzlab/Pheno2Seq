# This is the code to generate the panels in Fig.1

#EGS + GR March 2026
library(tidyverse)
library(scales)

setwd('/Users/elinorsterner/Documents/Katz/figures/fig1')


# some parameters for filtering and sorting, which apply to all plots
not_to_count <- c("At_mu_Jv38", "At_mu_Ad51", "At_mu_Ad55", "At_un_Jv32",
                  "At_un_Ad59","At_un_Ad57","At_un_Jv49","At_un_Jv47",
                  "At_mu_Jv35")
`%nin%` <- negate(`%in%`)

# Convert 'stage' to a factor with the desired order
desired_order <- c("At_mu_Sz15", "At_mu_Sz52", "At_un_Sz19", "At_un_Sz50", 
                   "At_mu_Jv33", "At_mu_Jv35", "At_mu_Jv36", "At_mu_Jv43", 
                   "At_un_Jv31", "At_un_Jv34", "At_un_Jv44", "At_un_Jv45", 
                   "At_un_Jv48", "At_mu_Ad27", "At_mu_Ad37", 
                   "At_mu_Ad39", "At_mu_Ad46", "At_mu_Ad54", "At_un_Ad16", 
                   "At_un_Ad17", "At_un_Ad40", "At_un_Ad41", "At_un_Ad42", 
                   "At_zl_Ze53", "At_zl_Ze56", "At_zl_Ze58")


### 1  Plotting the coverages of read mapping to the reference for each cell for fig1 ##

# Input: rsem_expression_counts.tsv table output by RSEM
# Ouput: distribution of coverage in reference for each cell in study.

exp_counts <- read.table("rsem_expression_counts.tsv", header = TRUE, sep = "\t")

coverages<- exp_counts %>%
  summarise(across(where(is.numeric), \(x) sum(x, na.rm = TRUE)))

# reformatting for boxplots
data_long <- pivot_longer(exp_counts, cols = At_mu_Ad24:At_zl_Ze58,
                          names_to = "Cell", values_to = "Coverage")|>
  mutate(stage = paste(substr(Cell, 4, 8)))|>
  mutate(nc = paste(substr(Cell, 4, 5))) |>
  mutate(ls = paste(substr(Cell, 7, 8))) |> 
  mutate(code = paste(substr(Cell, 9, 10)))|>
  dplyr::filter(Cell %nin% not_to_count)|>
  group_by(Cell) |>
  mutate(cell_avg = mean(Coverage, na.rm = TRUE)) |>
  ungroup()



# reorder cells for boxplot (since cells are the Y axis the order must be reversed)
data_long$Cell <- factor(data_long$Cell, levels = rev(desired_order))

# Build y positions respecting rev(desired_order)
y_positions <- data_long %>%
  distinct(Cell, stage) %>%
  mutate(Cell = factor(Cell, levels = rev(desired_order))) %>%
  arrange(Cell) %>%
  mutate(
    stage_num = as.integer(factor(stage, levels = unique(stage))),
    y_pos = cumsum(c(1, diff(stage_num) * 2 + 1))
  ) %>%
  select(Cell, stage, y_pos)

# Join positions back
data_long_pos <- data_long %>%
  left_join(y_positions, by = c("Cell", "stage"))

# Plot using numeric y positions
box_by_cell <- ggplot(data_long_pos, aes(x = log10(Coverage), y = y_pos, 
                                         fill = stage, group = Cell)) +  # group = Cell is key
  geom_boxplot(color = "black", outlier.size = 0.25, linewidth = 0.25) +
  scale_fill_manual(values = c("#2196F3", "#90CAF9", "#0D47A1", "#4CAF50",
                               "#A8E6A3", "#1B5E20", "#c51b8a")) +
  scale_y_continuous(
    breaks = y_positions$y_pos,
    labels = as.character(y_positions$Cell)
  ) +
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

box_by_cell
box_by_cell

ggsave("box_by_cell.png", plot = box_by_cell, width = 3, height = 6, units = "in")



### 2 - plotting N reads sequenced in each cell, captured by EukPhylo hook ###
# Input: metadata of sequencing and EukPhylo part 1 stats by cell used in study 
#  "cell_in_study_meta.tsv"
# Output: plot of number of contigs per cell captured with EukPhylo hook
#


meta_data <- read.table("cell_in_study_meta.tsv", header = TRUE, sep = "\t")|>
  mutate(stage = paste(substr(Ten.digit.code.1, 4, 8)))|>
  dplyr::filter(Ten.digit.code.1 %nin% not_to_count)



meta_data$NSeqR2G <- as.numeric(meta_data$NSeqR2G)
meta_data$N.reads <- as.numeric(meta_data$N.reads)


# reorder the cells to match in the figure

x_positions <- meta_data %>%
  mutate(Ten.digit.code.1 = factor(Ten.digit.code.1, levels = desired_order)) %>%
  arrange(Ten.digit.code.1) %>%                          # respects desired_order
  group_by(stage) %>%
  mutate(within_group_rank = row_number()) %>%
  ungroup() %>%
  mutate(
    stage_num = as.integer(factor(stage, levels = unique(stage))),
    x_pos = cumsum(c(1, diff(stage_num) * 2 + 1))
  ) %>%
  select(Ten.digit.code.1, stage, x_pos)

meta_data_pos <- meta_data %>%
  left_join(x_positions, by = c("Ten.digit.code.1", "stage"))

avg_reads_total <- mean(meta_data_pos$N.reads)
avg_reads_total
nreads_by_cell <- ggplot(meta_data_pos, aes(x = x_pos, y = N.reads, fill = stage, color = stage)) +
  geom_col() +
  scale_y_continuous(labels = comma) +
  scale_x_continuous(
    breaks = x_positions$x_pos,
    labels = as.character(x_positions$Ten.digit.code.1)  # factor -> character for labels
  ) +
  scale_fill_manual(values = c("#2196F3", "#90CAF9", "#0D47A1", "#4CAF50",
                               "#A8E6A3", "#1B5E20", "#c51b8a")) +
  scale_color_manual(values = c("#2196F3", "#90CAF9", "#0D47A1", "#4CAF50",
                                "#A8E6A3", "#1B5E20", "#c51b8a")) +
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

nreads_by_cell

nreads_by_cell

nreads_by_cell <- ggplot(meta_data, aes(x = Ten.digit.code.1, y = N.reads, fill = stage, color = stage))+
  geom_col()+
  scale_y_continuous(labels = comma)+
  scale_fill_manual(values = c("#2196F3", "#90CAF9", "#0D47A1","#4CAF50",
                               "#A8E6A3", "#1B5E20", "#c51b8a"))+
   scale_color_manual(values = c("#2196F3", "#90CAF9", "#0D47A1","#4CAF50",
                               "#A8E6A3", "#1B5E20", "#c51b8a"))+
  theme_bw()+ theme(panel.border = element_blank(),
                    panel.grid.minor = element_blank())+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
nreads_by_cell

ggsave("nreads_by_cell.png", plot = nreads_by_cell, width = 9, height = 3, units = "in")


### 3. panel for sequences in the reference from each cell. ###
# input: list of sequences in the reference (n = 45,662) tab-separated like this:
# Cell	seqinfo	OG6	Ref
# At_mu_Ad24	0_Ct10023_L515_Cv36_E	OG6_100851	NA

# output: bar plot of the number of sequences from each cell in the reference

ref_seq_list <- read.table("full_reference.txt", header = TRUE, sep = "\t")

ref_seq_list_summary <- 
  ref_seq_list |> group_by(Cell)|> summarise(n=n())|>
  dplyr::filter(Cell %nin% not_to_count)|>
  mutate(stage = paste(substr(Cell, 4, 8)))|>
  mutate(nc = paste(substr(Cell, 4, 5))) |>
  mutate(ls = paste(substr(Cell, 7, 8))) |> 
  mutate(code = paste(substr(Cell, 9, 10)))

n_genes <- length(unique(ref_seq_list$OG6))

ref_seq_list_summary$Cell <- factor(ref_seq_list_summary$Cell, levels = desired_order)


ref_seq_by_cell <- ggplot(ref_seq_list_summary, aes(x = Cell, y = n, fill = stage, color = stage))+
  geom_col()+
  scale_fill_manual(values = c("#2196F3", "#90CAF9", "#0D47A1","#4CAF50",
                               "#A8E6A3", "#1B5E20", "#c51b8a"))+
  scale_color_manual(values = c("#2196F3", "#90CAF9", "#0D47A1","#4CAF50",
                                "#A8E6A3", "#1B5E20", "#c51b8a"))+
  theme_bw()+ theme(panel.border = element_blank(),
                    panel.grid.minor = element_blank())+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ref_seq_by_cell

ggsave("ref_seq_by_cell.png", plot = ref_seq_by_cell, width = 9, height = 3, units = "in")



# ==============================================================================
# VENN / UPSET PLOT for SeqName lists across 7 cell types
# ==============================================================================

library(ggplot2)
library(dplyr)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
install.packages(c("UpSetR"), repos = "https://cloud.r-project.org")
BiocManager::install("ggVennDiagram", ask = FALSE, update = FALSE)

library(UpSetR)
library(ggVennDiagram)

# Configuration ================================================================

file_list <- list(
  mu_sz  = "upset_plot/Pres_mu_sz_2of2.txt",
  mu_jv  = "upset_plot/Pres_mu_jv_2of3.txt",
  mu_ad  = "upset_plot/Pres_mu_ad_4of6.txt",
  un_sz  = "upset_plot/Pres_un_sz_2of2.txt",
  un_jv  = "upset_plot/Pres_un_jv_4of5.txt",
  un_ad  = "upset_plot/Pres_un_ad_4of5.txt",
  zl_Ze  = "upset_plot/Pres_zl_Ze_2of3.txt"
)

output_dir <- "SeqName_Overlaps"
dir.create(output_dir, showWarnings = FALSE)

# Colors matching lifecycle =================================================

set_colors <- c(
  mu_sz  = "#0D47A1",
  mu_jv  = "#90CAF9",
  mu_ad  = "#2196F3",
  un_sz  = "#1B5E20",
  un_jv  = "#A8E6A3",
  un_ad  = "#4CAF50",
  zl_Ze  = "#c51b8a"
)

# Load all lists ===============================================================

message("=== Loading SeqName lists ===")

seq_lists <- lapply(names(file_list), function(name) {
  f <- file_list[[name]]
  if (!file.exists(f)) {
    warning("File not found: ", f, " — skipping")
    return(NULL)
  }
  d    <- read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  seqs <- unique(trimws(d$SeqName))
  message("  ", name, ": ", length(seqs), " sequences")
  seqs
})
names(seq_lists) <- names(file_list)

seq_lists  <- seq_lists[!sapply(seq_lists, is.null)]
set_colors <- set_colors[names(seq_lists)]
message("Sets loaded: ", length(seq_lists))

# Summary table ================================================================

all_seqs   <- unique(unlist(seq_lists))
member_mat <- sapply(seq_lists, function(s) as.integer(all_seqs %in% s))
rownames(member_mat) <- all_seqs

cat("\nSet sizes:\n")
print(sapply(seq_lists, length))
cat("\nTotal unique sequences across all sets: ", length(all_seqs), "\n")

write.table(
  data.frame(SeqName = all_seqs, member_mat, check.names = FALSE),
  file.path(output_dir, "membership_matrix.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# UpSet plot ===================================================================

message("\n=== Creating UpSet plot ===")

upset_input <- as.data.frame(member_mat)

pdf(file.path(output_dir, "upset_plot.pdf"), width = 14, height = 8)
upset(
  upset_input,
  sets            = names(seq_lists),
  sets.bar.color  = set_colors[names(seq_lists)],
  order.by        = "freq",
  decreasing      = TRUE,
  mb.ratio        = c(0.55, 0.45),
  number.angles   = 0,
  point.size      = 3.5,
  line.size       = 1.5,
  mainbar.y.label = "Intersection size",
  sets.x.label    = "Set size",
  text.scale      = c(1.5, 1.3, 1.2, 1.2, 1.5, 1.3),
  main.bar.color  = "#555555",
  matrix.color    = "#555555"
)
dev.off()
message("✓ UpSet plot saved")

# Venn diagram =================================================================

message("\n=== Creating Venn diagrams ===")

n_sets <- length(seq_lists)

# Helper to make a clean Venn for a given subset of seq_lists
make_venn <- function(slist, scolors, title, outfile, w = 12, h = 10) {
  p <- ggVennDiagram(
    slist,
    label_alpha = 0,
    label       = "count",
    edge_size   = 0.8
  ) +
    scale_fill_gradient(low = "#f7fbff", high = "#bbbbbb", name = "Count") +
    scale_color_manual(values = scolors[names(slist)]) +
    theme(legend.position = "right",
          plot.title = element_text(face = "bold", size = 14)) +
    labs(title = title)
  ggsave(outfile, plot = p, width = w, height = h)
  message("✓ Saved: ", outfile)
}

if (n_sets <= 5) {
  
  make_venn(
    slist   = seq_lists,
    scolors = set_colors,
    title   = sprintf("SeqName overlap across %d cell types", n_sets),
    outfile = file.path(output_dir, "venn_diagram.pdf")
  )
  
} else {
  
  message("  ", n_sets, " sets — saving full Venn + mu and un/zl subsets")
  
  # Full Venn
  make_venn(
    slist   = seq_lists,
    scolors = set_colors,
    title   = "SeqName overlap — all 7 cell types",
    outfile = file.path(output_dir, "venn_diagram_all7.pdf"),
    w = 14, h = 12
  )
  
  # mu subset
  mu_sets <- seq_lists[grep("^mu", names(seq_lists))]
  if (length(mu_sets) >= 2) {
    make_venn(
      slist   = mu_sets,
      scolors = set_colors,
      title   = "SeqName overlap — mu cell types",
      outfile = file.path(output_dir, "venn_diagram_mu.pdf"),
      w = 10, h = 8
    )
  }
  
  # un + zl subset
  un_zl_sets <- seq_lists[grep("^(un|zl)", names(seq_lists))]
  if (length(un_zl_sets) >= 2) {
    make_venn(
      slist   = un_zl_sets,
      scolors = set_colors,
      title   = "SeqName overlap — un + zl cell types",
      outfile = file.path(output_dir, "venn_diagram_un_zl.pdf"),
      w = 10, h = 8
    )
  }
}

# Pairwise overlap table =======================================================

message("\n=== Computing pairwise overlaps ===")

set_names  <- names(seq_lists)
pair_table <- expand.grid(A = set_names, B = set_names, stringsAsFactors = FALSE)

pair_table$Overlap <- mapply(function(a, b) {
  length(intersect(seq_lists[[a]], seq_lists[[b]]))
}, pair_table$A, pair_table$B)

pair_table$Jaccard <- mapply(function(a, b) {
  i <- length(intersect(seq_lists[[a]], seq_lists[[b]]))
  u <- length(union(seq_lists[[a]], seq_lists[[b]]))
  if (u == 0) 0 else round(i / u, 4)
}, pair_table$A, pair_table$B)

# Wide matrices
overlap_wide <- reshape(pair_table[, c("A", "B", "Overlap")],
                        idvar = "A", timevar = "B", direction = "wide")
rownames(overlap_wide) <- overlap_wide$A
overlap_wide$A <- NULL
colnames(overlap_wide) <- gsub("Overlap\\.", "", colnames(overlap_wide))

jaccard_wide <- reshape(pair_table[, c("A", "B", "Jaccard")],
                        idvar = "A", timevar = "B", direction = "wide")
rownames(jaccard_wide) <- jaccard_wide$A
jaccard_wide$A <- NULL
colnames(jaccard_wide) <- gsub("Jaccard\\.", "", colnames(jaccard_wide))

cat("\nPairwise overlap counts:\n")
print(overlap_wide)
cat("\nPairwise Jaccard similarity:\n")
print(jaccard_wide)

write.table(overlap_wide,
            file.path(output_dir, "pairwise_overlap_counts.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)
write.table(jaccard_wide,
            file.path(output_dir, "pairwise_jaccard.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# Pairwise heatmap
pair_table$A <- factor(pair_table$A, levels = set_names)
pair_table$B <- factor(pair_table$B, levels = rev(set_names))

p_heat <- ggplot(pair_table, aes(x = A, y = B, fill = Jaccard)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = Overlap), size = 4) +
  scale_fill_gradient(low = "#f7fbff", high = "#0D47A1",
                      limits = c(0, 1), name = "Jaccard") +
  scale_x_discrete(limits = set_names) +
  scale_y_discrete(limits = rev(set_names)) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, face = "bold",
                                color = set_colors[set_names]),
    axis.text.y  = element_text(face = "bold",
                                color = set_colors[rev(set_names)]),
    plot.title   = element_text(face = "bold", size = 14)
  ) +
  labs(title = "Pairwise overlap (count) colored by Jaccard similarity",
       x = NULL, y = NULL)

ggsave(file.path(output_dir, "pairwise_overlap_heatmap.pdf"),
       plot = p_heat, width = 9, height = 8)
message("✓ Pairwise overlap heatmap saved")

# Intersection membership table ================================================

message("\n=== Computing all intersections ===")

# For every SeqName, record which sets it belongs to
intersection_df <- data.frame(
  SeqName      = all_seqs,
  Sets_present = apply(member_mat, 1, function(x) {
    paste(names(x)[x == 1], collapse = "|")
  }),
  N_sets       = rowSums(member_mat),
  stringsAsFactors = FALSE
)

# Add one column per set for easy filtering
for (s in names(seq_lists)) {
  intersection_df[[s]] <- member_mat[, s]
}

intersection_df <- intersection_df[order(-intersection_df$N_sets,
                                         intersection_df$Sets_present), ]

write.table(intersection_df,
            file.path(output_dir, "seqname_intersections.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nIntersection summary:\n")
print(sort(table(intersection_df$Sets_present), decreasing = TRUE))

message("✓ Intersection table saved: seqname_intersections.tsv")

# Summary ======================================================================

message("\n", paste(rep("=", 60), collapse = ""))
message("DONE!")
message(paste(rep("=", 60), collapse = ""))
cat("\nOutput files:\n")
cat("  - membership_matrix.tsv\n")
cat("  - upset_plot.pdf\n")
cat("  - venn_diagram*.pdf\n")
cat("  - pairwise_overlap_counts.tsv\n")
cat("  - pairwise_jaccard.tsv\n")
cat("  - pairwise_overlap_heatmap.pdf\n")
cat("\nOutput directory: ", output_dir, "\n")

#!/usr/bin/env Rscript
# ============================================================================
# GO FUNCTIONAL CATEGORIES — Constitutive / DE / Rare gene sets
# v2: merged categories + plots split by GO ontology namespace
# ============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)

# Set working directory
setwd('/Users/elinorsterner/Documents/Katz/figures/fig1')

# ── Input files ──────────────────────────────────────────────────────────────
gene_set_files <- list(
  "Constitutive" = "Goterms_plot/Constitutive.txt",
  "DE"           = "Goterms_plot/DE.txt",
  "Rare"         = "Goterms_plot/rare.txt"
)

go_annotation_file <- "Goterms_plot/B2GoAnnot_Filt_GOsplit_curated.tsv"

# ============================================================================
# STEP 1 — DOWNLOAD AND PARSE go-basic.obo
# ============================================================================

download_obo <- function(dest = "go-basic.obo") {
  if (file.exists(dest)) {
    cat("go-basic.obo already present, skipping download.\n")
    return(dest)
  }
  url <- "https://purl.obolibrary.org/obo/go/go-basic.obo"
  cat("Downloading go-basic.obo from", url, "...\n")
  tryCatch(
    download.file(url, destfile = dest, mode = "wb", quiet = FALSE),
    error = function(e) stop(
      "Download failed: ", e$message,
      "\nPlease download manually from https://geneontology.org/docs/download-ontology/"
    )
  )
  cat("Download complete.\n")
  dest
}

parse_obo <- function(obo_file) {
  cat("Parsing GO ontology...\n")
  lines <- readLines(obo_file, warn = FALSE)
  
  go_names   <- character()
  go_parents <- list()
  
  in_term <- FALSE
  cur_id  <- NULL; cur_name <- NULL
  cur_parents <- character(); cur_obsolete <- FALSE
  
  flush_term <- function() {
    if (!is.null(cur_id) && !cur_obsolete) {
      go_names[cur_id]     <<- cur_name
      go_parents[[cur_id]] <<- cur_parents
    }
  }
  
  for (line in lines) {
    if (line == "[Term]") {
      flush_term()
      in_term <- TRUE; cur_id <- NULL; cur_name <- NULL
      cur_parents <- character(); cur_obsolete <- FALSE
      next
    }
    if (line == "" || startsWith(line, "[")) {
      if (in_term) flush_term()
      in_term <- FALSE; next
    }
    if (!in_term) next
    
    if      (startsWith(line, "id: "))              cur_id   <- sub("^id: ", "", line)
    else if (startsWith(line, "name: "))            cur_name <- sub("^name: ", "", line)
    else if (startsWith(line, "is_obsolete: true")) cur_obsolete <- TRUE
    else if (startsWith(line, "is_a: "))
      cur_parents <- c(cur_parents, sub("^is_a: (GO:[0-9]+).*", "\\1", line))
  }
  flush_term()
  
  cat(sprintf("  Parsed %d non-obsolete GO terms\n", length(go_names)))
  list(names = go_names, parents = go_parents)
}

# ============================================================================
# STEP 2 — ORGANISM-SPECIFIC KEYWORD DETECTION
# ============================================================================

animal_keywords <- c(
  "nervous system", "neuron", "synap", "axon", "dendrit",
  "muscle", "skeletal", "cardiac", "blood", "platelet",
  "erythrocyte", "leukocyte", "immune", "antibody",
  "T cell", "B cell", "hormone", "insulin", "glucagon",
  "bone", "cartilage", "tooth", "eye", "retina", "photoreceptor",
  "heart", "kidney", "liver", "brain", "epithelial",
  "epidermis", "skin", "gastrulation", "neural tube", "somite",
  "sperm", "egg", "fertilization", "mammary", "lactation",
  "progesterone", "estradiol", "testosterone", "sorocarp",
  "alveolar", "myoblast", "androgen", "defecation", "pinceau", "sleep"
)

plant_keywords <- c(
  "photosynthesis", "chloroplast", "thylakoid", "stoma", "stomatal",
  "root", "shoot", "leaf", "flower", "pollen", "seed",
  "xylem", "phloem", "meristem", "lignin", "cellulose",
  "auxin", "gibberellin", "cytokinin", "abscisic acid", "ethylene"
)

is_organism_specific <- function(go_name) {
  go_name_lower <- tolower(go_name)
  for (kw in animal_keywords) if (grepl(kw, go_name_lower, fixed = FALSE)) return(TRUE)
  for (kw in plant_keywords)  if (grepl(kw, go_name_lower, fixed = FALSE)) return(TRUE)
  FALSE
}

# ============================================================================
# STEP 3 — HIERARCHY WALKER
# ============================================================================

MAX_CLIMB_STEPS <- 25

find_non_specific_ancestor <- function(go_id, go_ont) {
  visited     <- character()
  current_ids <- go_id
  step        <- 0
  
  while (step < MAX_CLIMB_STEPS) {
    step <- step + 1
    
    parent_ids <- unique(unlist(lapply(current_ids, function(id) go_ont$parents[[id]])))
    parent_ids <- setdiff(parent_ids, visited)
    
    if (length(parent_ids) == 0) {
      fallback_id   <- current_ids[1]
      fallback_name <- go_ont$names[fallback_id]
      if (is.na(fallback_name)) fallback_name <- fallback_id
      return(list(ancestor_id = fallback_id, ancestor_name = fallback_name, steps_climbed = step))
    }
    
    for (pid in parent_ids) {
      pname <- go_ont$names[pid]
      if (!is.na(pname) && !is_organism_specific(pname))
        return(list(ancestor_id = pid, ancestor_name = pname, steps_climbed = step))
    }
    
    visited     <- c(visited, current_ids)
    current_ids <- parent_ids
  }
  
  fallback_id   <- current_ids[1]
  fallback_name <- go_ont$names[fallback_id]
  if (is.na(fallback_name)) fallback_name <- fallback_id
  list(ancestor_id = fallback_id, ancestor_name = fallback_name, steps_climbed = step)
}

# ============================================================================
# STEP 4 — GO CATEGORIZATION (6 merged, biologically coherent categories)
# ============================================================================
#
# Merged categories (vs. old 10-category scheme):
#
#  NEW                             OLD (merged from)
#  ─────────────────────────────── ─────────────────────────────────────────
#  Cell Cycle & Structure          Cell Cycle & Division
#                                  Cell Structure & Organization
#  Gene Expression & Chromatin     Chromatin & DNA Organization
#                                  Transcription & RNA Processing
#                                  DNA Replication & Repair
#  Protein Metabolism              Translation & Protein Synthesis
#                                  Protein Homeostasis
#  Transport & Localization        (unchanged)
#  Metabolism & Catalytic Activity (unchanged)
#  Signaling & Response            (unchanged)
#  Other                           (unchanged)
#
# NOTE: DNA Replication & Repair is placed inside Gene Expression & Chromatin
# because it concerns DNA/chromatin integrity, which fits that nuclear theme
# and avoids creating a tiny standalone category.
# ============================================================================

categorize_go_term <- function(go_name, go_category) {
  go_name_lower <- tolower(go_name)
  
  # Priority order mirrors v1 exactly — only category NAMES are merged.
  # Moving cytoskeleton/cell structure keywords to the top (as v2 did) caused
  # them to preempt Metabolism, Transport etc. and massively inflate that category.
  
  # ── 1. Cell Cycle (division-specific terms only) ──────────────────────────
  if (grepl("cell cycle|mitotic|meiotic|cell division|spindle|chromosome segregation|cytokinesis",
            go_name_lower)) return("Cell Cycle & Structure")
  
  # ── 2. Gene Expression & Chromatin ───────────────────────────────────────
  # chromatin + transcription + RNA processing + DNA repair (all nuclear/epigenetic)
  if (grepl(paste0("chromosome|chromatin|nucleosome|histone|dna packaging|dna condensation|",
                   "cohesion|chromosome organization|transcription|rna polymerase|gene expression|",
                   "rna processing|mrna|trna|rrna|splicing|rna modification|",
                   "dna repair|dna replication|dna recombination|dna damage|dna synthesis|",
                   "base excision|nucleotide excision|mismatch repair"),
            go_name_lower)) return("Gene Expression & Chromatin")
  
  # ── 3. Protein Metabolism ─────────────────────────────────────────────────
  # folding, PTMs, degradation, translation, ribosome biogenesis
  if (grepl(paste0("protein folding|protein modification|ubiquitin|proteasome|proteolysis|",
                   "glycosylation|sumoylation|autophagy|protein quality|chaperone|",
                   "phosphorylation|acetylation|methylation|translation|ribosome biogenesis|",
                   "ribosom|peptide synthesis|amino acid activation"),
            go_name_lower)) return("Protein Metabolism")
  
  # ── 4. Transport & Localization ───────────────────────────────────────────
  if (grepl("transport|localization|secretion|endocytosis|exocytosis|import|export|trafficking|vesicle|cargo",
            go_name_lower)) return("Transport & Localization")
  
  # ── 5. Metabolism & Catalytic Activity ────────────────────────────────────
  if (grepl("metabolic|biosynthetic|catabolic|metabolism|glycolysis|oxidation|biosynthesis|mitochondrial|atp synthesis|respiration",
            go_name_lower)) return("Metabolism & Catalytic Activity")
  
  # Molecular Function: enzymatic / binding → Metabolism & Catalytic Activity
  if (go_category == "Molecular Function") {
    if (grepl("binding$|binding activity", go_name_lower))
      return("Metabolism & Catalytic Activity")
    if (grepl("kinase|phosphatase|transferase|hydrolase|ligase|lyase|oxidoreductase|isomerase|catalytic",
              go_name_lower)) return("Metabolism & Catalytic Activity")
    if (grepl("transporter|channel|porter|transmembrane transporter",
              go_name_lower)) return("Metabolism & Catalytic Activity")
  }
  
  # ── 6. Signaling & Response ───────────────────────────────────────────────
  if (grepl("signal|signaling|signal transduction|receptor activity|kinase activity|phosphorylation cascade",
            go_name_lower)) return("Signaling & Response")
  if (grepl("stress response|defense response|oxidative stress|heat shock|response to",
            go_name_lower)) return("Signaling & Response")
  if (grepl("apoptosis|apoptotic|cell death|programmed cell death|necrosis",
            go_name_lower)) return("Signaling & Response")
  
  # ── 7. Cell Cycle & Structure (cytoskeletal / structural terms) ───────────
  # Kept AFTER Metabolism & Signaling to preserve v1 priority
  if (grepl("cytoskeleton|microtubule|actin|intermediate filament|centrosome|cell shape|cell polarity",
            go_name_lower)) return("Cell Cycle & Structure")
  if (grepl("cell adhesion|cell migration|cell motility|cell junction|chemotaxis|extracellular matrix",
            go_name_lower)) return("Cell Cycle & Structure")
  if (go_category == "Cellular component") {
    if (grepl(paste0("nucleus|nuclear|nucleoplasm|nucleolus|cytoplasm|cytosol|cytoplasmic|mitochondri|",
                     "endoplasmic reticulum|golgi|lysosome|endosome|peroxisome|vacuole|",
                     "plasma membrane|cell surface|cell cortex|membrane|vesicle|extracellular|complex"),
              go_name_lower)) return("Cell Cycle & Structure")
  }
  
  # ── 8. Regulation-of terms ────────────────────────────────────────────────
  if (grepl("regulation of|regulatory|negative regulation|positive regulation", go_name_lower)) {
    if (grepl("cell cycle|mitosis|chromosome segregation",     go_name_lower)) return("Cell Cycle & Structure")
    if (grepl("chromatin|histone|nucleosome",                 go_name_lower)) return("Gene Expression & Chromatin")
    if (grepl("dna repair|dna replication|dna damage",        go_name_lower)) return("Gene Expression & Chromatin")
    if (grepl("transcription|rna polymerase|gene expression", go_name_lower)) return("Gene Expression & Chromatin")
    if (grepl("translation|ribosome",                         go_name_lower)) return("Protein Metabolism")
    if (grepl("protein|ubiquitin|proteasome",                 go_name_lower)) return("Protein Metabolism")
    if (grepl("transport|localization|secretion",             go_name_lower)) return("Transport & Localization")
    if (grepl("metabolic|biosynthetic|catabolic",             go_name_lower)) return("Metabolism & Catalytic Activity")
    if (grepl("signal|response|apoptosis|defense|stress",     go_name_lower)) return("Signaling & Response")
    if (grepl("cytoskeleton|cell adhesion|cell migration",    go_name_lower)) return("Cell Cycle & Structure")
    return("Signaling & Response")
  }
  
  return("Other")
}

# ============================================================================
# STEP 5 — WRAPPER: categorize with hierarchy fallback
# ============================================================================

categorize_with_hierarchy <- function(go_id, go_name, go_category, go_ont) {
  if (!is_organism_specific(go_name)) {
    return(list(category      = categorize_go_term(go_name, go_category),
                was_remapped  = FALSE,
                ancestor_id   = NA_character_,
                ancestor_name = NA_character_,
                steps_climbed = 0L))
  }
  if (is.null(go_ont) || !go_id %in% names(go_ont$parents)) {
    warning(sprintf("GO ID %s not found in ontology; categorizing original name.", go_id))
    return(list(category      = categorize_go_term(go_name, go_category),
                was_remapped  = FALSE,
                ancestor_id   = NA_character_,
                ancestor_name = NA_character_,
                steps_climbed = 0L))
  }
  ancestor <- find_non_specific_ancestor(go_id, go_ont)
  list(category      = categorize_go_term(ancestor$ancestor_name, go_category),
       was_remapped  = TRUE,
       ancestor_id   = ancestor$ancestor_id,
       ancestor_name = ancestor$ancestor_name,
       steps_climbed = ancestor$steps_climbed)
}

# ============================================================================
# GENE-LEVEL CATEGORIZATION — majority vote, strict "Other" avoidance
# ============================================================================

assign_gene_to_category <- function(categories) {
  cat_table   <- table(categories)
  max_count   <- max(cat_table)
  cats_at_max <- names(cat_table)[cat_table == max_count]
  
  if ("Other" %in% cats_at_max && length(cats_at_max) > 1) {
    specific <- sort(cats_at_max[cats_at_max != "Other"])
    return(list(category = specific[1], is_tie = TRUE,
                tied_categories = paste(sort(cats_at_max), collapse = " | "),
                tie_count = max_count, other_avoided = TRUE))
  }
  if (length(cats_at_max) > 1) {
    return(list(category = sort(cats_at_max)[1], is_tie = TRUE,
                tied_categories = paste(sort(cats_at_max), collapse = " | "),
                tie_count = max_count, other_avoided = FALSE))
  }
  list(category = cats_at_max, is_tie = FALSE,
       tied_categories = NA, tie_count = max_count, other_avoided = FALSE)
}

# ============================================================================
# MAIN ANALYSIS
# ============================================================================

# 1. Download and parse GO ontology
obo_file <- download_obo("go-basic.obo")
go_ont   <- parse_obo(obo_file)

# 2. Read GO annotations
cat("\nReading GO annotations...\n")
go_annotations <- tryCatch(
  read.delim(go_annotation_file, stringsAsFactors = FALSE, header = TRUE),
  error = function(e) stop("ERROR reading ", go_annotation_file, ": ", e$message)
)
cat(sprintf("Loaded %d annotation rows | %d genes | %d unique GO terms\n",
            nrow(go_annotations),
            length(unique(go_annotations$GeneID)),
            length(unique(go_annotations$GO_ID))))

# 3. Categorize all GO terms
cat("\nCategorizing GO terms (climbing hierarchy for organism-specific terms)...\n")

results <- mapply(
  FUN         = categorize_with_hierarchy,
  go_id       = go_annotations$GO_ID,
  go_name     = go_annotations$GO_name,
  go_category = go_annotations$GO_category,
  MoreArgs    = list(go_ont = go_ont),
  SIMPLIFY    = FALSE
)

go_annotations$Functional_Category <- sapply(results, `[[`, "category")
go_annotations$Was_Remapped        <- sapply(results, `[[`, "was_remapped")
go_annotations$Ancestor_GO_ID      <- sapply(results, `[[`, "ancestor_id")
go_annotations$Ancestor_GO_Name    <- sapply(results, `[[`, "ancestor_name")
go_annotations$Steps_Climbed       <- sapply(results, `[[`, "steps_climbed")

n_remapped <- sum(go_annotations$Was_Remapped)
cat(sprintf("  Organism-specific terms remapped via hierarchy : %d\n", n_remapped))
cat(sprintf("  Terms categorized directly                     : %d\n\n",
            nrow(go_annotations) - n_remapped))

# Save remapped audit trail
if (n_remapped > 0) {
  go_annotations %>%
    filter(Was_Remapped) %>%
    select(GO_ID, GO_name, GO_category,
           Ancestor_GO_ID, Ancestor_GO_Name, Steps_Climbed, Functional_Category) %>%
    distinct() %>%
    arrange(Steps_Climbed, GO_category, GO_name) %>%
    write.table("organism_specific_terms_remapped_via_hierarchy.tsv",
                sep = "\t", row.names = FALSE, quote = FALSE)
  cat("Saved: organism_specific_terms_remapped_via_hierarchy.tsv\n\n")
}

# 4. Assign each gene to its dominant category
cat("Assigning genes to dominant functional categories...\n")

gene_categories <- go_annotations %>%
  group_by(GeneID) %>%
  summarise(
    assignment_result = list(assign_gene_to_category(Functional_Category)),
    N_GO_terms        = n(),
    N_Categories      = n_distinct(Functional_Category),
    .groups = "drop"
  ) %>%
  mutate(
    Dominant_Category = sapply(assignment_result, `[[`, "category"),
    Is_Tie            = sapply(assignment_result, `[[`, "is_tie"),
    Other_Avoided     = sapply(assignment_result, `[[`, "other_avoided")
  ) %>%
  select(-assignment_result)

cat(sprintf("  Genes with dominant category assigned: %d\n\n", nrow(gene_categories)))

write.csv(gene_categories, "gene_category_assignments_final.csv", row.names = FALSE)
cat("Saved: gene_category_assignments_final.csv\n\n")

# ============================================================================
# STEP 5 — READ GENE SET FILES AND TALLY CATEGORIES
# ============================================================================

# Canonical order and colours for the 6 merged categories
main_categories <- c(
  "Cell Cycle & Structure",
  "Gene Expression & Chromatin",
  "Protein Metabolism",
  "Transport & Localization",
  "Metabolism & Catalytic Activity",
  "Signaling & Response"
)

# Colorblind-friendly palette (Okabe-Ito / Paul Tol)
# Avoids: deep blues (#90CAF9, #2196F3, #0D47A1), greens (#A8E6A3, #4CAF50, #1B5E20),
#         magenta (#c51b8a), black (#000000), dark grey (#595959), brown (#783f04)
# Each category is in a distinct hue region to maximise separation:
#   orange | yellow | purple | sky-blue | teal | rose | grey
color_palette <- c(
  "Cell Cycle & Structure"          = "#b35806",   # orange       (Okabe-Ito)
  "Gene Expression & Chromatin"     = "#f1a340",   # deep indigo  (Paul Tol)
  "Protein Metabolism"              = "#fee0b6",   # purple       (Paul Tol muted indigo)
  "Transport & Localization"        = "#d8daeb",   # sky blue     (Okabe-Ito)
  "Metabolism & Catalytic Activity" = "#998ec3",   # teal         (Paul Tol muted)
  "Signaling & Response"            = "#542788",   # rose         (Paul Tol muted)
  "Other"                           = "#BBBBBB"    # light grey
)

cat("Reading gene set files...\n")

gene_sets <- lapply(names(gene_set_files), function(set_name) {
  fpath <- gene_set_files[[set_name]]
  if (!file.exists(fpath)) stop("File not found: ", fpath)
  ids <- readLines(fpath, warn = FALSE)
  ids <- trimws(ids[nchar(trimws(ids)) > 0])
  cat(sprintf("  %-15s : %d genes  ", set_name, length(ids)))
  matched <- gene_categories %>% filter(GeneID %in% ids)
  cat(sprintf("(%d with GO annotations, %.1f%%)\n",
              nrow(matched), 100 * nrow(matched) / length(ids)))
  list(ids = ids, matched = matched)
})
names(gene_sets) <- names(gene_set_files)

# Also keep GO annotations linked to each gene set (for per-namespace plots)
# We need GeneID → GO_category link
gene_go_cat <- go_annotations %>%
  select(GeneID, GO_category, Functional_Category) %>%
  distinct()

# ── Helper: build plot_data for a given GO namespace filter ──────────────────
# go_ns_filter: NULL = all; character vector e.g. c("Biological Process")
# Returns an empty data.frame (with correct columns) if no data match the filter.
build_plot_data <- function(gene_sets, go_annotations, go_ns_filter = NULL) {
  
  empty_df <- data.frame(Gene_Set  = character(),
                         Category  = character(),
                         Count     = integer(),
                         stringsAsFactors = FALSE)
  
  rows <- lapply(names(gene_sets), function(set_name) {
    ids <- gene_sets[[set_name]]$ids
    
    # Filter annotations to this gene set
    ann <- go_annotations %>% filter(GeneID %in% ids)
    
    # Apply namespace filter if requested
    if (!is.null(go_ns_filter)) {
      ann <- ann %>% filter(GO_category %in% go_ns_filter)
    }
    
    if (nrow(ann) == 0) return(empty_df)
    
    # For each gene, take majority-vote category within this namespace
    gene_cat_ns <- ann %>%
      group_by(GeneID) %>%
      summarise(
        res = list(assign_gene_to_category(Functional_Category)),
        .groups = "drop"
      ) %>%
      mutate(Category = sapply(res, `[[`, "category")) %>%
      select(-res)
    
    tbl <- table(gene_cat_ns$Category)
    data.frame(
      Gene_Set  = set_name,
      Category  = names(tbl),
      Count     = as.integer(tbl),
      stringsAsFactors = FALSE
    )
  })
  
  bind_rows(rows)
}

# ── Build per-set totals for axis labels ─────────────────────────────────────
set_totals <- sapply(names(gene_sets), function(s) length(gene_sets[[s]]$ids))

make_axis_labels <- function(set_totals) {
  lbs <- sprintf("%s\n(n=%d)", names(set_totals), set_totals)
  names(lbs) <- names(set_totals)
  lbs
}

set_labels    <- make_axis_labels(set_totals)
set_order     <- names(gene_set_files)
set_label_order <- set_labels[set_order]

finalize_plot_data <- function(pd, set_labels, set_label_order) {
  if (nrow(pd) == 0) {
    pd$Gene_Set_Label <- factor(character(0), levels = rev(set_label_order))
    pd$Category       <- factor(character(0), levels = c(main_categories, "Other"))
    return(pd)
  }
  pd %>%
    mutate(
      Gene_Set_Label = factor(set_labels[Gene_Set], levels = rev(set_label_order)),
      Category       = factor(Category, levels = c(main_categories, "Other"))
    )
}

# ── Make the actual ggplot ────────────────────────────────────────────────────
make_stacked_bar <- function(pd, title_str, show_pct = FALSE) {
  if (nrow(pd) == 0) {
    message("No data for: ", title_str, " - returning empty plot.")
    return(ggplot() +
             labs(title = paste(title_str, "(no data)")) +
             theme_minimal(base_size = 13) +
             theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14)))
  }
  if (show_pct) {
    pd <- pd %>%
      group_by(Gene_Set_Label) %>%
      mutate(y_val = Count / sum(Count) * 100) %>%
      ungroup()
    y_label <- "Percentage of annotated genes"
    y_scale  <- scale_y_continuous(labels = function(x) paste0(x, "%"))
  } else {
    pd <- pd %>% mutate(y_val = Count)
    y_label <- "Number of genes with GO annotation"
    y_scale  <- scale_y_continuous()
  }
  
  ggplot(pd, aes(x = Gene_Set_Label, y = y_val, fill = Category)) +
    geom_col(position = "stack", width = 0.6, color = "black", linewidth = 0.2) +
    scale_fill_manual(values = color_palette,
                      name   = "Functional\nCategory",
                      breaks = c(main_categories, "Other")) +
    y_scale +
    coord_flip() +
    labs(title = title_str, x = NULL, y = y_label) +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      axis.text.y        = element_text(size = 12),
      plot.title         = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position    = "right",
      legend.text        = element_text(size = 9),
      legend.title       = element_text(size = 10, face = "bold")
    )
}

# ============================================================================
# 6. BUILD AND SAVE ALL PLOTS
# ============================================================================

# ── A. All GO categories combined ────────────────────────────────────────────
pd_all <- build_plot_data(gene_sets, go_annotations, go_ns_filter = NULL) %>%
  finalize_plot_data(set_labels, set_label_order)

p_all_counts <- make_stacked_bar(pd_all, "GO Functional Categories — All namespaces (counts)")
p_all_pct    <- make_stacked_bar(pd_all, "GO Functional Categories — All namespaces (%)", show_pct = TRUE)

ggsave("Figure_GO_all_counts.pdf",       p_all_counts, width = 12, height = 4)
ggsave("Figure_GO_all_counts.png",       p_all_counts, width = 12, height = 4, dpi = 300)
ggsave("Figure_GO_all_proportional.pdf", p_all_pct,    width = 12, height = 4)
ggsave("Figure_GO_all_proportional.png", p_all_pct,    width = 12, height = 4, dpi = 300)
cat("Saved: Figure_GO_all_counts / proportional\n")

# ── B. Biological Process only ───────────────────────────────────────────────
pd_bp <- build_plot_data(gene_sets, go_annotations,
                         go_ns_filter = "Biological Process") %>%
  finalize_plot_data(set_labels, set_label_order)

p_bp_counts <- make_stacked_bar(pd_bp, "GO Functional Categories — Biological Process (counts)")
p_bp_pct    <- make_stacked_bar(pd_bp, "GO Functional Categories — Biological Process (%)", show_pct = TRUE)

ggsave("Figure_GO_BP_counts.pdf",       p_bp_counts, width = 12, height = 4)
ggsave("Figure_GO_BP_counts.png",       p_bp_counts, width = 12, height = 4, dpi = 300)
ggsave("Figure_GO_BP_proportional.pdf", p_bp_pct,    width = 12, height = 4)
ggsave("Figure_GO_BP_proportional.png", p_bp_pct,    width = 12, height = 4, dpi = 300)
cat("Saved: Figure_GO_BP_counts / proportional\n")

# ── C. Molecular Function only ───────────────────────────────────────────────
pd_mf <- build_plot_data(gene_sets, go_annotations,
                         go_ns_filter = "Molecular Function") %>%
  finalize_plot_data(set_labels, set_label_order)

p_mf_counts <- make_stacked_bar(pd_mf, "GO Functional Categories — Molecular Function (counts)")
p_mf_pct    <- make_stacked_bar(pd_mf, "GO Functional Categories — Molecular Function (%)", show_pct = TRUE)

ggsave("Figure_GO_MF_counts.pdf",       p_mf_counts, width = 12, height = 4)
ggsave("Figure_GO_MF_counts.png",       p_mf_counts, width = 12, height = 4, dpi = 300)
ggsave("Figure_GO_MF_proportional.pdf", p_mf_pct,    width = 12, height = 4)
ggsave("Figure_GO_MF_proportional.png", p_mf_pct,    width = 12, height = 4, dpi = 300)
cat("Saved: Figure_GO_MF_counts / proportional\n")

# ── D. Cellular component only ───────────────────────────────────────────────
pd_cc <- build_plot_data(gene_sets, go_annotations,
                         go_ns_filter = "Cellular component") %>%
  finalize_plot_data(set_labels, set_label_order)

p_cc_counts <- make_stacked_bar(pd_cc, "GO Functional Categories — Cellular component (counts)")
p_cc_pct    <- make_stacked_bar(pd_cc, "GO Functional Categories — Cellular component (%)", show_pct = TRUE)

ggsave("Figure_GO_CC_counts.pdf",       p_cc_counts, width = 12, height = 4)
ggsave("Figure_GO_CC_counts.png",       p_cc_counts, width = 12, height = 4, dpi = 300)
ggsave("Figure_GO_CC_proportional.pdf", p_cc_pct,    width = 12, height = 4)
ggsave("Figure_GO_CC_proportional.png", p_cc_pct,    width = 12, height = 4, dpi = 300)
cat("Saved: Figure_GO_CC_counts / proportional\n")

# ── E. Save summary CSV (all namespaces combined) ─────────────────────────────
pd_all %>%
  select(Gene_Set, Category, Count) %>%
  pivot_wider(names_from = Category, values_from = Count, values_fill = 0) %>%
  write.csv("geneset_category_summary_v2.csv", row.names = FALSE)
cat("Saved: geneset_category_summary_v2.csv\n")

# ── F. Optional: 4-panel combined figure (all + BP + MF + CC, counts) ────────
library(patchwork)   # install if needed: install.packages("patchwork")

p_panel <- (p_all_counts + labs(title = "All namespaces")) /
  (p_bp_counts  + labs(title = "Biological Process")) /
  (p_mf_counts  + labs(title = "Molecular Function")) /
  (p_cc_counts  + labs(title = "Cellular component")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave("Figure_GO_4panel_counts.pdf", p_panel, width = 14, height = 14)
ggsave("Figure_GO_4panel_counts.png", p_panel, width = 14, height = 14, dpi = 300)
cat("Saved: Figure_GO_4panel_counts\n")

cat("\nANALYSIS COMPLETE\n")
cat("Output files:\n")
cat("  go-basic.obo                                        (downloaded once, reused)\n")
cat("  organism_specific_terms_remapped_via_hierarchy.tsv  (audit trail)\n")
cat("  gene_category_assignments_final.csv                 (all annotated genes)\n")
cat("  geneset_category_summary_v2.csv                     (counts per set × category)\n")
cat("  Figure_GO_all_*                                     (all namespaces combined)\n")
cat("  Figure_GO_BP_*                                      (Biological Process only)\n")
cat("  Figure_GO_MF_*                                      (Molecular Function only)\n")
cat("  Figure_GO_CC_*                                      (Cellular component only)\n")
cat("  Figure_GO_4panel_counts.*                           (4-panel combined figure)\n")



