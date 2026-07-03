############################################################
# Disease_Control_16S - General 16S Disease vs Control Analysis Script
# QIIME2 exported files -> phyloseq -> diversity -> DA -> plots
#
# CORRECTIONS vs original script:
#   1. DESeq2 now runs on tax_glom(Genus) not raw ASV table
#   2. deseq2_sig defined before use (order fixed)
#   3. ALDEx2 fully implemented
#   4. Unified FDR thresholds via named constants
#   5. betadisper added after PERMANOVA
#   6. Covariates handled cleanly (NULL = no covariates)
#   7. MaAsLin2 threshold corrected to 0.05 in consensus
#   8. aes_string() replaced with aes(.data[[]])
#   9. benchdamic removed (unused)
#  10. Consensus table script merged and corrected
############################################################


# ==========================================================
# 0) STUDY-LEVEL PARAMETERS  <- only section to edit per study
# ==========================================================

study_id      <- Sys.getenv("STUDY_ID", unset = "Disease_Control_16S")
project_dir   <- normalizePath(Sys.getenv("PROJECT_DIR", unset = "."), mustWork = FALSE)
export_dir    <- Sys.getenv("EXPORT_DIR", unset = file.path(project_dir, "data", "qiime2_export"))
out_dir       <- Sys.getenv("OUT_DIR", unset = file.path(project_dir, "results"))

# Main biological comparison
group_col     <- Sys.getenv("GROUP_COL", unset = "group")
case_level    <- Sys.getenv("CASE_LEVEL", unset = "Disease")
control_level <- Sys.getenv("CONTROL_LEVEL", unset = "Control")

# Covariates:
#   Set to NULL when no covariates are available.
#   To add later: covariates <- c("age", "sex", "BMI")
#   The script will automatically include them in all models.
covariates    <- NULL

# DA thresholds (applied uniformly across ALL methods)
PADJ_THRESH   <- 0.05
LFC_THRESH    <- 1.0     # absolute log2FC threshold for DESeq2 labelling only

# Input files
feature_file  <- file.path(export_dir, "feature_table", "feature_table.tsv")
tax_file      <- file.path(export_dir, "taxonomy", "taxonomy.tsv")
tree_file     <- file.path(export_dir, "tree",     "rooted_tree.nwk")
meta_file     <- file.path(export_dir, "metadata", "metadata.tsv")


# ==========================================================
# 1) OUTPUT DIRECTORIES
# ==========================================================

for (d in c("figures", "tables", "rds")) {
  dir.create(file.path(out_dir, d), showWarnings = FALSE, recursive = TRUE)
}
tables_dir <- file.path(out_dir, "tables")
figs_dir   <- file.path(out_dir, "figures")
rds_dir    <- file.path(out_dir, "rds")


# ==========================================================
# 2) PACKAGES
# ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
  library(ape)
  library(vegan)
  library(DESeq2)
  library(ANCOMBC)
  library(Maaslin2)
  library(ALDEx2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})



#   dplyr -   select/filter/mutate
library(conflicted)
conflicts_prefer(dplyr::select)
conflicts_prefer(dplyr::filter)
conflicts_prefer(dplyr::mutate)
conflicts_prefer(dplyr::rename)
conflicts_prefer(base::intersect)



# ==========================================================
# 3) HELPER FUNCTIONS
# ==========================================================

# Strip QIIME2 / SILVA taxonomy prefixes (k__, p__, d__1__, etc.)
clean_tax_name <- function(x) {
  x <- gsub("^[a-z]__", "", x)
  x <- gsub("^D_[0-9]__", "", x)
  x <- trimws(x)
  x[x == "" | is.na(x)] <- "Unclassified"
  x
}

# Parse semicolon-delimited QIIME2 taxonomy string into 7-rank matrix
parse_qiime_taxonomy <- function(taxonomy_df) {
  taxonomy_df  <- as.data.frame(taxonomy_df)
  colnames(taxonomy_df)[1] <- "FeatureID"
  colnames(taxonomy_df)[2] <- "Taxon"
  ranks     <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  tax_split <- stringr::str_split_fixed(taxonomy_df$Taxon, ";", 7)
  tax_split <- as.data.frame(tax_split, stringsAsFactors = FALSE)
  colnames(tax_split) <- ranks
  tax_split[]   <- lapply(tax_split, clean_tax_name)
  rownames(tax_split) <- taxonomy_df$FeatureID
  return(tax_split)
}

# Read QIIME2-exported TSV feature table (handles BIOM comment line)
read_feature_table <- function(file) {
  lines <- readLines(file)
  lines <- lines[!grepl("^# Constructed", lines)]
  x <- read.delim(
    text        = paste(lines, collapse = "\n"),
    sep         = "\t",
    header      = TRUE,
    row.names   = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  colnames(x) <- trimws(colnames(x))
  rownames(x) <- trimws(rownames(x))
  mat <- as.matrix(x)
  storage.mode(mat) <- "numeric"
  return(mat)
}

# Build design formula from group_col + optional covariates
# Usage: build_formula(group_col, covariates)
build_formula <- function(group, covs = NULL) {
  rhs <- if (is.null(covs) || length(covs) == 0) {
    group
  } else {
    paste(c(covs, group), collapse = " + ")
  }
  as.formula(paste("~", rhs))
}

# Clean genus label: fall back to Family then ASV if Genus is missing
#    section 3
genus_label <- function(genus_vec, family_vec, id_vec) {
  dplyr::case_when(
    # Genus   unclassified  uncultured
    !is.na(genus_vec) & 
      genus_vec != "" & 
      genus_vec != "Unclassified" & 
      genus_vec != "uncultured" ~ genus_vec,
    
    # uncultured:  Family   unique
    !is.na(genus_vec) & 
      genus_vec == "uncultured" & 
      !is.na(family_vec) & 
      family_vec != "Unclassified" ~ paste0("uncultured_", family_vec),
    
    # Unclassified  Family 
    !is.na(family_vec) & 
      family_vec != "" & 
      family_vec != "Unclassified" ~ paste0("Unclassified_", family_vec),
    
    # fallback:  TaxonID
    TRUE ~ id_vec
  )
}

# ==========================================================
# 4) READ INPUT FILES
# ==========================================================

cat("==> Reading feature table ...\n")
otu_mat <- read_feature_table(feature_file)

cat("==> Reading taxonomy ...\n")
tax_raw <- read.delim(tax_file, header = TRUE, sep = "\t",
                      check.names = FALSE, stringsAsFactors = FALSE)
tax_mat <- parse_qiime_taxonomy(tax_raw)

cat("==> Reading metadata ...\n")
metadata <- read.delim(meta_file, header = TRUE, sep = "\t",
                       check.names = FALSE, stringsAsFactors = FALSE,
                       comment.char = "")

# Flexible sample-ID detection
sid_col <- base::intersect(c("sample-id", "SampleID", "sample_name"), colnames(metadata))[1]
if (is.na(sid_col)) sid_col <- colnames(metadata)[1]
rownames(metadata) <- trimws(metadata[[sid_col]])
metadata$StudyID  <- study_id

cat("==> Reading tree ...\n")
tree <- ape::read.tree(tree_file)


# ==========================================================
# 5) MATCH SAMPLE / TAXA IDS AND BUILD PHYLOSEQ OBJECT
# ==========================================================

colnames(otu_mat)  <- trimws(colnames(otu_mat))
rownames(otu_mat)  <- trimws(rownames(otu_mat))
rownames(tax_mat)  <- trimws(rownames(tax_mat))
rownames(metadata) <- trimws(rownames(metadata))

common_samples <- base::intersect(colnames(otu_mat), rownames(metadata))
common_taxa    <- base::intersect(rownames(otu_mat),  rownames(tax_mat))

cat("Common samples:", length(common_samples), "\n")
cat("Common taxa:  ",  length(common_taxa),    "\n")

otu_mat  <- otu_mat[common_taxa,   common_samples, drop = FALSE]
tax_mat  <- tax_mat[common_taxa, , drop = FALSE]
metadata <- metadata[common_samples, , drop = FALSE]

# Relevel group factor: control = reference
metadata[[group_col]] <- factor(metadata[[group_col]])
metadata[[group_col]] <- relevel(metadata[[group_col]], ref = control_level)

ps <- phyloseq(
  otu_table(otu_mat, taxa_are_rows = TRUE),
  tax_table(as.matrix(tax_mat)),
  sample_data(metadata),
  phy_tree(tree)
)

saveRDS(ps, file.path(rds_dir, "ps_filtered.rds"))
cat("Phyloseq object built successfully\n")
print(ps)


# ==========================================================
# 6) BASIC QC TABLES
# ==========================================================

sample_depth <- data.frame(
  SampleID   = sample_names(ps),
  TotalReads = sample_sums(ps),
  as.data.frame(sample_data(ps))
)
write.csv(sample_depth,
          file.path(tables_dir, "sample_depth_table.csv"),
          row.names = FALSE)

taxa_summary <- data.frame(
  ASV        = taxa_names(ps),
  TotalCount = taxa_sums(ps),
  as.data.frame(tax_table(ps))
) %>% arrange(desc(TotalCount))
write.csv(taxa_summary,
          file.path(tables_dir, "taxa_total_abundance_table.csv"),
          row.names = FALSE)


# ==========================================================
# 7) NORMALIZATION OBJECTS
# ==========================================================

# TSS (relative abundance) - used for ordination and barplots
ps_tss <- transform_sample_counts(ps, function(x) x / sum(x))
saveRDS(ps_tss, file.path(rds_dir, "ps_tss.rds"))

# CLR - used for Wilcoxon screen (pseudocount +1 on raw counts)
ps_pseudo  <- transform_sample_counts(ps, function(x) x + 1)
otu_pseudo <- as.matrix(otu_table(ps_pseudo))
if (!taxa_are_rows(ps_pseudo)) otu_pseudo <- t(otu_pseudo)

clr_mat <- apply(otu_pseudo, 2, function(x) log(x) - mean(log(x)))
saveRDS(clr_mat, file.path(rds_dir, "clr_matrix.rds"))


# ==========================================================
# 8) ALPHA DIVERSITY
# ==========================================================

alpha_df <- estimate_richness(ps, measures = c("Observed", "Shannon", "Simpson"))
alpha_df$SampleID <- rownames(alpha_df)

meta_df        <- as.data.frame(sample_data(ps))
meta_df$SampleID <- rownames(meta_df)
alpha_df       <- left_join(alpha_df, meta_df, by = "SampleID")

write.csv(alpha_df, file.path(tables_dir, "alpha_diversity.csv"), row.names = FALSE)

# --- Shannon violin + boxplot ---
p_alpha_shannon <- ggplot(alpha_df,
                          aes(x = .data[[group_col]], y = Shannon,
                              fill = .data[[group_col]])) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.9) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.8) +
  theme_classic(base_size = 13) +
  labs(title = paste(study_id, "- Shannon diversity"),
       x = group_col, y = "Shannon diversity index")

ggsave(file.path(figs_dir, "alpha_shannon_violin_boxplot.png"),
       p_alpha_shannon, width = 7, height = 5, dpi = 300)
ggsave(file.path(figs_dir, "alpha_shannon_violin_boxplot.pdf"),
       p_alpha_shannon, width = 7, height = 5)

# --- Simpson violin + boxplot ---
p_alpha_simpson <- ggplot(alpha_df,
                          aes(x = .data[[group_col]], y = Simpson,
                              fill = .data[[group_col]])) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.9) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.8) +
  theme_classic(base_size = 13) +
  labs(title = paste(study_id, "- Simpson diversity"),
       x = group_col, y = "Simpson diversity index")

ggsave(file.path(figs_dir, "alpha_simpson_violin_boxplot.png"),
       p_alpha_simpson, width = 7, height = 5, dpi = 300)
ggsave(file.path(figs_dir, "alpha_simpson_violin_boxplot.pdf"),
       p_alpha_simpson, width = 7, height = 5)

# --- Wilcoxon tests ---
shannon_test <- wilcox.test(Shannon ~ get(group_col), data = alpha_df)
simpson_test <- wilcox.test(Simpson ~ get(group_col), data = alpha_df)

sink(file.path(tables_dir, "alpha_wilcoxon_tests.txt"))
cat("=== Shannon Wilcoxon ===\n"); print(shannon_test)
cat("\n=== Simpson Wilcoxon ===\n"); print(simpson_test)
sink()


# ==========================================================
# 9) BETA DIVERSITY: Bray-Curtis PCoA + PERMANOVA + betadisper
# ==========================================================

bray_dist <- phyloseq::distance(ps_tss, method = "bray")
ord       <- ordinate(ps_tss, method = "PCoA", distance = bray_dist)

p_pcoa <- plot_ordination(ps_tss, ord, color = group_col) +
  geom_point(size = 3, alpha = 0.9) +
  stat_ellipse(aes(group = .data[[group_col]]), linetype = 2) +  # fixed: no aes_string
  theme_classic(base_size = 13) +
  labs(title = paste(study_id, "- PCoA Bray-Curtis"), color = group_col)

ggsave(file.path(figs_dir, "pcoa_bray_diagnosis.png"),
       p_pcoa, width = 7, height = 5, dpi = 300)
ggsave(file.path(figs_dir, "pcoa_bray_diagnosis.pdf"),
       p_pcoa, width = 7, height = 5)

# --- PERMANOVA ---
permanova_df  <- data.frame(sample_data(ps_tss))
perm_formula  <- build_formula(group_col, covariates)  # respects covariates if added
permanova_res <- vegan::adonis2(
  formula      = update(perm_formula, bray_dist ~ .),
  data         = permanova_df,
  permutations = 999
)
write.csv(as.data.frame(permanova_res),
          file.path(tables_dir, "permanova_bray.csv"))

# --- betadisper: REQUIRED to validate PERMANOVA interpretation ---
# If p < 0.05 here, the PERMANOVA result may reflect dispersion differences,
# not centroid differences. Report both in methods.
bd      <- vegan::betadisper(bray_dist, permanova_df[[group_col]])
bd_test <- vegan::permutest(bd, permutations = 999)

sink(file.path(tables_dir, "betadisper_result.txt"))
cat("=== betadisper (homogeneity of dispersion) ===\n")
print(bd_test)
sink()


# ==========================================================
# 10) TAXONOMIC BARPLOTS
# NOTE: slice() removed entirely - replaced with head() on arranged data
#       or dplyr::filter after rank() to avoid Rle compatibility issues.
#       flatten_psmelt() handles all S4/Rle column types from psmelt().
# ==========================================================

#    -    Rle  
flatten_psmelt <- function(ps_obj) {
  df <- psmelt(ps_obj)
  for (col in colnames(df)) {
    x <- df[[col]]
    #  Rle   
    if (is(x, "Rle") || is(x, "list")) {
      df[[col]] <- as.vector(x)
    }
  }
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  #     taxonomy  character
  tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  for (col in base::intersect(tax_cols, colnames(df))) {
    df[[col]] <- as.character(df[[col]])
  }
  df$Abundance <- as.numeric(df$Abundance)
  return(df)
}


# ==========================================================
# --- Phylum barplot ---
# ==========================================================

ps_phylum <- tax_glom(ps_tss, taxrank = "Phylum")
phylum_df <- flatten_psmelt(ps_phylum)

# top 10 phyla - head()  slice()
phylum_totals <- phylum_df %>%
  group_by(Phylum) %>%
  summarise(Total = sum(Abundance), .groups = "drop") %>%
  arrange(desc(Total))

top_phyla <- head(phylum_totals, 10) %>% pull(Phylum)

phylum_df <- phylum_df %>%
  mutate(Phylum_plot = ifelse(Phylum %in% top_phyla, Phylum, "Other"))

p_phylum <- ggplot(phylum_df, aes(x = Sample, y = Abundance, fill = Phylum_plot)) +
  geom_bar(stat = "identity", width = 0.95) +
  facet_grid(as.formula(paste("~", group_col)), scales = "free_x", space = "free_x") +
  theme_classic(base_size = 12) +
  labs(title = paste(study_id, "- Top phyla"),
       x = "Sample", y = "Relative abundance", fill = "Phylum") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

ggsave(file.path(figs_dir, "taxonomic_barplot_phylum.png"),
       p_phylum, width = 12, height = 6, dpi = 300)
ggsave(file.path(figs_dir, "taxonomic_barplot_phylum.pdf"),
       p_phylum, width = 12, height = 6)


# ==========================================================
# --- Genus barplot ---
# ==========================================================

ps_genus_tss <- tax_glom(ps_tss, taxrank = "Genus")
genus_df     <- flatten_psmelt(ps_genus_tss)

genus_df$Genus_clean <- genus_label(genus_df$Genus, genus_df$Family, genus_df$OTU)

# top 20 genera - head()  slice()
genera_totals <- genus_df %>%
  group_by(Genus_clean) %>%
  summarise(Total = sum(Abundance), .groups = "drop") %>%
  arrange(desc(Total))

top_genera <- head(genera_totals, 20) %>% pull(Genus_clean)

genus_df <- genus_df %>%
  mutate(Genus_plot = ifelse(Genus_clean %in% top_genera, Genus_clean, "Other"))

p_genus <- ggplot(genus_df, aes(x = Sample, y = Abundance, fill = Genus_plot)) +
  geom_bar(stat = "identity", width = 0.95) +
  facet_grid(as.formula(paste("~", group_col)), scales = "free_x", space = "free_x") +
  theme_classic(base_size = 12) +
  labs(title = paste(study_id, "- Top 20 genera"),
       x = "Sample", y = "Relative abundance", fill = "Genus") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

ggsave(file.path(figs_dir, "taxonomic_barplot_genus.png"),
       p_genus, width = 14, height = 7, dpi = 300)
ggsave(file.path(figs_dir, "taxonomic_barplot_genus.pdf"),
       p_genus, width = 14, height = 7)


# ==========================================================
# 11) GENUS HEATMAP (top 20 genera by mean relative abundance)
# ==========================================================

genus_mat_df <- genus_df %>%
  group_by(Sample, Genus_clean) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  filter(Genus_clean %in% top_genera)

heat_df <- genus_mat_df %>%
  pivot_wider(names_from = Sample, values_from = Abundance, values_fill = 0)

heat_mat           <- as.matrix(heat_df[, -1])
rownames(heat_mat) <- heat_df$Genus_clean

# Z-score per genus (row), capped at +/-3
heat_scaled                     <- t(scale(t(heat_mat)))
heat_scaled[is.na(heat_scaled)] <- 0
heat_scaled                     <- pmax(pmin(heat_scaled, 3), -3)

# Order columns by group
#     section 11
meta_heat <- as.data.frame(as.matrix(sample_data(ps)))  # <-  

sample_order <- meta_heat %>%
  tibble::rownames_to_column("Sample") %>%
  arrange(.data[[group_col]], Sample) %>%
  pull(Sample)


sample_order <- base::intersect(sample_order, colnames(heat_scaled))
heat_scaled  <- heat_scaled[, sample_order, drop = FALSE]

ann_col           <- data.frame(Group = meta_heat[sample_order, group_col])
rownames(ann_col) <- sample_order

png(file.path(figs_dir, "heatmap_top20_genera.png"),
    width = 1400, height = 1000, res = 150)
pheatmap(
  heat_scaled,
  color          = colorRampPalette(c("#2166AC", "white", "#D6604D"))(100),
  breaks         = seq(-3, 3, length.out = 101),
  annotation_col = ann_col,
  cluster_rows   = TRUE,
  cluster_cols   = FALSE,
  border_color   = NA,
  fontsize_row   = 8,
  show_colnames  = FALSE,
  main           = paste(study_id, "- Top 20 genera heatmap (z-score)")
)
dev.off()

pdf(file.path(figs_dir, "heatmap_top20_genera.pdf"), width = 9.33, height = 6.67)
pheatmap(
  heat_scaled,
  color          = colorRampPalette(c("#2166AC", "white", "#D6604D"))(100),
  breaks         = seq(-3, 3, length.out = 101),
  annotation_col = ann_col,
  cluster_rows   = TRUE,
  cluster_cols   = FALSE,
  border_color   = NA,
  fontsize_row   = 8,
  show_colnames  = FALSE,
  main           = paste(study_id, "- Top 20 genera heatmap (z-score)")
)
dev.off()


# ==========================================================
# 12) DA METHOD 1: DESeq2
# Runs on tax_glom(Genus) - NOT raw ASV ps object.
# ==========================================================


# ===================================================
#     DA methods
#    genera   >= 30%  
# ===================================================

ps_genus_counts <- tax_glom(ps, taxrank = "Genus")
ps_genus_counts_mat <- as(otu_table(ps_genus_counts), "matrix")
if (!taxa_are_rows(ps_genus_counts)) ps_genus_counts_mat <- t(ps_genus_counts_mat)
design_formula  <- build_formula(group_col, covariates)

PREVALENCE_THRESH <- 0.30   #   0.20    

#  prevalence  genus
prevalence_df <- data.frame(
  TaxonID    = rownames(ps_genus_counts_mat),
  prevalence = rowMeans(ps_genus_counts_mat > 0),
  mean_count = rowMeans(ps_genus_counts_mat),
  zero_pct   = rowMeans(ps_genus_counts_mat == 0) * 100
)

taxa_keep <- prevalence_df$TaxonID[prevalence_df$prevalence >= PREVALENCE_THRESH]

cat("Genera before filter:", ntaxa(ps_genus_counts), "\n")
cat("Genera after filter (>=30% prevalence):", length(taxa_keep), "\n")

#      phyloseq objects
ps_genus_counts <- prune_taxa(taxa_keep, ps_genus_counts)
ps_genus_tss    <- prune_taxa(taxa_keep, ps_genus_tss)

#    zeros  
ps_genus_filtered_mat <- as(otu_table(ps_genus_counts), "matrix")
cat("\nAfter filtering - Zero % distribution:\n")
print(quantile(rowMeans(ps_genus_filtered_mat == 0) * 100,
               probs = c(0, 0.25, 0.5, 0.75, 1.0)))





cat("==> Running DESeq2 ...\n")



#  minimum count  independent filtering
dds <- phyloseq_to_deseq2(ps_genus_counts, design_formula)
dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- DESeq(dds,
             fitType  = "local",    #   sparse data  "parametric"
             quiet    = TRUE)

res_deseq2 <- results(
  dds,
  contrast             = c(group_col, case_level, control_level),
  alpha                = PADJ_THRESH,
  independentFiltering = TRUE,
  cooksCutoff          = TRUE       #  outliers 
)

#   log2FC  
summary(res_deseq2$log2FoldChange, na.rm = TRUE)



res_df         <- as.data.frame(res_deseq2)
res_df$TaxonID <- rownames(res_df)

tax_genus_df         <- as.data.frame(tax_table(ps_genus_counts))
tax_genus_df$TaxonID <- rownames(tax_genus_df)

res_df <- left_join(res_df, tax_genus_df, by = "TaxonID")

res_df <- res_df %>%
  mutate(
    Taxon        = genus_label(Genus, Family, TaxonID),
    Direction    = case_when(
      log2FoldChange > 0 ~ paste("Higher in", case_level),
      log2FoldChange < 0 ~ paste("Higher in", control_level),
      TRUE               ~ NA_character_
    ),
    Significant  = ifelse(!is.na(padj) & padj < PADJ_THRESH &
                            abs(log2FoldChange) > LFC_THRESH, "Yes", "No"),
    neglog10padj = -log10(padj),
    log2FC_plot  = pmax(pmin(log2FoldChange, 10), -10)
  )

write.csv(res_df,
          file.path(tables_dir, "deseq2_all_results.csv"),
          row.names = FALSE)

# Significant subset - filter + arrange, no slice()
deseq2_sig <- res_df %>%
  filter(!is.na(padj), padj < PADJ_THRESH, abs(log2FoldChange) > LFC_THRESH) %>%
  arrange(padj)

write.csv(deseq2_sig,
          file.path(tables_dir, "deseq2_significant.csv"),
          row.names = FALSE)

cat("DESeq2 significant genera:", nrow(deseq2_sig), "\n")

# --- Volcano plot: top 15 labels via head() ---
label_df <- head(arrange(deseq2_sig, padj), 15)

p_volcano <- ggplot(res_df, aes(x = log2FC_plot, y = neglog10padj)) +
  geom_point(aes(color = Significant), alpha = 0.5, size = 1.7) +
  geom_vline(xintercept = c(-LFC_THRESH, LFC_THRESH), linetype = 2, color = "grey40") +
  geom_hline(yintercept = -log10(PADJ_THRESH), linetype = 2, color = "grey40") +
  ggrepel::geom_text_repel(data = label_df, aes(label = Taxon),
                           size = 3, max.overlaps = 30) +
  scale_color_manual(values = c("No" = "grey70", "Yes" = "#D6604D")) +
  theme_classic(base_size = 13) +
  labs(title = paste(study_id, "- DESeq2 volcano"),
       x     = paste0("log2FC (capped +/-10): ", case_level, " vs ", control_level),
       y     = paste0("-log10(padj), threshold = ", PADJ_THRESH))

ggsave(file.path(figs_dir, "volcano_deseq2.png"),
       p_volcano, width = 8, height = 6, dpi = 300)
ggsave(file.path(figs_dir, "volcano_deseq2.pdf"),
       p_volcano, width = 8, height = 6)


# ==========================================================
# 13) DA METHOD 2: ANCOM-BC2
# ==========================================================

cat("==> Running ANCOM-BC2 ...\n")

ancom_formula <- if (is.null(covariates)) {
  group_col
} else {
  paste(c(covariates, group_col), collapse = " + ")
}

ancom_res <- ancombc2(
  data         = ps,
  tax_level    = "Genus",
  fix_formula  = ancom_formula,
  rand_formula = NULL,
  p_adj_method = "BH",
  prv_cut      = 0.10,
  lib_cut      = 1000,
  group        = group_col,
  struc_zero   = FALSE,    #TRUE
  neg_lb       = FALSE,   #TRUE
  alpha        = PADJ_THRESH,
  n_cl         = 1,
  verbose      = FALSE,
  global       = FALSE,
  pairwise     = FALSE,
  dunnet       = FALSE,
  trend        = FALSE
)


saveRDS(ancom_res, file.path(rds_dir, "ancombc2_results.rds"))

ancom_df <- ancom_res$res
write.csv(ancom_df, file.path(tables_dir, "ancombc2_results.csv"), row.names = FALSE)

cat("ANCOM-BC2 done. Columns:", paste(colnames(ancom_df), collapse = ", "), "\n")


# ==========================================================
# 14) DA METHOD 3: MaAsLin2
# ==========================================================

cat("==> Running MaAsLin2 ...\n")

maaslin_abund <- as.data.frame(otu_table(ps_genus_counts))
if (taxa_are_rows(ps_genus_counts)) maaslin_abund <- t(maaslin_abund)
maaslin_abund <- as.data.frame(maaslin_abund)

# Verify raw counts - not proportions
if (any(maaslin_abund > 0 & maaslin_abund < 1, na.rm = TRUE)) {
  stop("MaAsLin2 input appears to be proportions, not raw counts. Check phyloseq object.")
}

tax_maaslin           <- as.data.frame(tax_table(ps_genus_counts))
genus_names           <- genus_label(tax_maaslin$Genus, tax_maaslin$Family, rownames(tax_maaslin))
colnames(maaslin_abund) <- make.unique(genus_names)

meta_maaslin <- data.frame(sample_data(ps_genus_counts),
                           check.names = FALSE, stringsAsFactors = FALSE)

common_s      <- base::intersect(rownames(meta_maaslin), rownames(maaslin_abund))
maaslin_abund <- maaslin_abund[common_s, , drop = FALSE]
meta_maaslin  <- meta_maaslin[common_s,  , drop = FALSE]

maaslin_dir <- file.path(out_dir, "maaslin2_output")
dir.create(maaslin_dir, showWarnings = FALSE)

fixed_effs <- if (is.null(covariates)) group_col else c(covariates, group_col)

fit_maaslin <- Maaslin2(
  input_data      = maaslin_abund,
  input_metadata  = meta_maaslin,
  output          = maaslin_dir,
  fixed_effects   = fixed_effs,
  normalization   = "TSS",
  transform       = "LOG",
  analysis_method = "LM",
  correction      = "BH",
  standardize     = FALSE,
  plot_heatmap    = TRUE,
  plot_scatter    = TRUE,
  min_prevalence  = 0.10
)

maaslin_all <- read.delim(file.path(maaslin_dir, "all_results.tsv"),
                          check.names = FALSE)
write.csv(maaslin_all,
          file.path(tables_dir, "maaslin2_all_results.csv"),
          row.names = FALSE)


# ==========================================================
# 15) DA METHOD 4: ALDEx2
# ==========================================================

cat("==> Running ALDEx2 ...\n")

aldex_counts <- as(otu_table(ps_genus_counts), "matrix")
if (!taxa_are_rows(ps_genus_counts)) aldex_counts <- t(aldex_counts)

aldex_conds <- as.character(sample_data(ps_genus_counts)[[group_col]])

set.seed(42)
aldex_res <- ALDEx2::aldex(
  reads      = aldex_counts,
  conditions = aldex_conds,
  mc.samples = 500,    #128
  test       = "t",
  effect     = TRUE,
  denom      = "iqlr",
  verbose    = FALSE
)

aldex_res$TaxonID <- rownames(aldex_res)
aldex_res$Taxon   <- genus_label(
  tax_genus_df$Genus[match(rownames(aldex_res),  tax_genus_df$TaxonID)],
  tax_genus_df$Family[match(rownames(aldex_res), tax_genus_df$TaxonID)],
  rownames(aldex_res)
)

aldex_res$Direction <- case_when(
  aldex_res$effect > 0 ~ paste("Higher in", levels(metadata[[group_col]])[2]),
  aldex_res$effect < 0 ~ paste("Higher in", control_level),
  TRUE                 ~ NA_character_
)

write.csv(aldex_res,
          file.path(tables_dir, "aldex2_all_results.csv"),
          row.names = FALSE)

# Significant subset - filter + arrange, no slice()
aldex_sig <- aldex_res %>%
  filter(wi.eBH < PADJ_THRESH) %>%
  arrange(wi.eBH)

write.csv(aldex_sig,
          file.path(tables_dir, "aldex2_significant.csv"),
          row.names = FALSE)

cat("ALDEx2 significant genera:", nrow(aldex_sig), "\n")


# ==========================================================
# 16) CLR + WILCOXON EXPLORATORY SCREEN (genus level)
# Exploratory only - NOT primary DA evidence.
# ==========================================================

cat("==> Running CLR + Wilcoxon screen ...\n")

genus_counts_mat <- as(otu_table(ps_genus_counts), "matrix")
if (!taxa_are_rows(ps_genus_counts)) genus_counts_mat <- t(genus_counts_mat)
genus_counts_mat <- genus_counts_mat + 1

clr_genus <- apply(genus_counts_mat, 2, function(x) log(x) - mean(log(x)))

genus_clr_df          <- as.data.frame(t(clr_genus))
genus_clr_df$SampleID <- rownames(genus_clr_df)

meta_simple           <- as.data.frame(sample_data(ps))
meta_simple$SampleID  <- rownames(meta_simple)

genus_long <- genus_clr_df %>%
  pivot_longer(cols = -SampleID, names_to = "TaxonID", values_to = "CLR") %>%
  left_join(meta_simple, by = "SampleID")

tax_for_wilcox          <- as.data.frame(tax_table(ps_genus_counts))
tax_for_wilcox$TaxonID  <- rownames(tax_for_wilcox)
tax_for_wilcox$Taxon    <- genus_label(tax_for_wilcox$Genus,
                                       tax_for_wilcox$Family,
                                       tax_for_wilcox$TaxonID)

genus_wilcox <- genus_long %>%
  group_by(TaxonID) %>%
  summarise(
    p_value      = tryCatch(wilcox.test(CLR ~ .data[[group_col]])$p.value,
                            error = function(e) NA_real_),
    mean_control = mean(CLR[.data[[group_col]] == control_level], na.rm = TRUE),
    mean_case    = mean(CLR[.data[[group_col]] == case_level],    na.rm = TRUE),
    clr_diff     = mean_case - mean_control,
    .groups      = "drop"
  ) %>%
  mutate(padj = p.adjust(p_value, method = "BH")) %>%
  left_join(tax_for_wilcox, by = "TaxonID") %>%
  arrange(padj)

write.csv(genus_wilcox,
          file.path(tables_dir, "genus_clr_wilcoxon_screen.csv"),
          row.names = FALSE)


# ==========================================================
# 17) MULTI-METHOD DA CONSENSUS TABLE
# ==========================================================

cat("==> Building consensus DA table ...\n")

#      taxa
clean_taxon_name <- function(x) {
  x <- gsub("\\.", "-", x)          # UCG.009 -> UCG-009
  x <- gsub("^X\\.", "",  x)        # X.Eubacterium. -> Eubacterium.
  x <- gsub("^X([0-9a-f]{32})", "\\1", x)  # XhashID -> hashID
  x <- gsub("\\.$", "",  x)         # trailing dot
  x <- trimws(x)
  return(x)
}


# ---------- DESeq2 ----------

deseq2_clean <- res_df %>%
  select(
    Taxon,
    Phylum, Class, Family, Genus,
    `DESeq2 log2FC`    = log2FoldChange,
    `DESeq2 padj`      = padj,
    `DESeq2 Direction` = Direction
  )
deseq2_clean$Taxon <- clean_taxon_name(deseq2_clean$Taxon)

# ---------- MaAsLin2 ----------
maaslin_grp <- maaslin_all %>%
  filter(metadata == group_col) %>%
  mutate(
    Taxon = feature,
    `MaAsLin2 Direction` = case_when(
      coef > 0 ~ paste("Higher in", case_level),
      coef < 0 ~ paste("Higher in", control_level),
      TRUE     ~ NA_character_
    )
  ) %>%
  select(
    Taxon,
    `MaAsLin2 Coefficient` = coef,
    `MaAsLin2 q-value`     = qval,
    `MaAsLin2 Direction`
  )
maaslin_grp$Taxon <- clean_taxon_name(maaslin_grp$Taxon)

# ---------- ANCOM-BC2: auto-detect columns ----------
ancom_w_col   <- grep(paste0("^W_.*",   group_col), colnames(ancom_df), value = TRUE)[1]
ancom_q_col   <- grep(paste0("^q_.*",   group_col), colnames(ancom_df), value = TRUE)[1]
ancom_lfc_col <- grep(paste0("^lfc_.*", group_col), colnames(ancom_df), value = TRUE)[1]

if (any(is.na(c(ancom_w_col, ancom_q_col, ancom_lfc_col)))) {
  cat("WARNING: Could not auto-detect ANCOM-BC2 columns. Available:\n")
  print(colnames(ancom_df))
}

ancom_clean <- ancom_df %>%
  mutate(
    Taxon = if ("taxon" %in% colnames(ancom_df)) taxon else Taxon,
    `ANCOM-BC2 Direction` = case_when(
      .data[[ancom_lfc_col]] > 0 ~ paste("Higher in", case_level),
      .data[[ancom_lfc_col]] < 0 ~ paste("Higher in", control_level),
      TRUE                       ~ NA_character_
    )
  ) %>%
  select(
    Taxon,
    `ANCOM-BC2 W-stat`    = all_of(ancom_w_col),
    `ANCOM-BC2 FDR`       = all_of(ancom_q_col),
    `ANCOM-BC2 Direction`
  )
ancom_clean$Taxon <- clean_taxon_name(ancom_clean$Taxon)

# ---------- ALDEx2 ----------

aldex_clean <- aldex_res %>%
  select(
    Taxon,
    `ALDEx2 Effect`    = effect,
    `ALDEx2 FDR`       = wi.eBH,
    `ALDEx2 Direction` = Direction
  )
aldex_clean$Taxon <- clean_taxon_name(aldex_clean$Taxon)

# ---------- Merge & score ----------
consensus_table <- deseq2_clean %>%
  full_join(maaslin_grp, by = "Taxon") %>%
  full_join(ancom_clean, by = "Taxon") %>%
  full_join(aldex_clean, by = "Taxon") %>%
  mutate(
    DESeq2_sig   = as.integer(!is.na(`DESeq2 padj`)      & `DESeq2 padj`      < PADJ_THRESH &
                                abs(`DESeq2 log2FC`)      > LFC_THRESH),
    MaAsLin2_sig = as.integer(!is.na(`MaAsLin2 q-value`) & `MaAsLin2 q-value` < PADJ_THRESH),
    ANCOMBC2_sig = as.integer(!is.na(`ANCOM-BC2 FDR`)    & `ANCOM-BC2 FDR`    < PADJ_THRESH),
    ALDEx2_sig   = as.integer(!is.na(`ALDEx2 FDR`)       & `ALDEx2 FDR`       < PADJ_THRESH),
    
    `Methods Agreeing` = DESeq2_sig + MaAsLin2_sig + ANCOMBC2_sig + ALDEx2_sig,
    
    # Directional concordance among significant methods only
    `Direction Concordant` = {
      dirs <- data.frame(
        d1 = ifelse(DESeq2_sig   == 1, `DESeq2 Direction`,    NA_character_),
        d2 = ifelse(MaAsLin2_sig == 1, `MaAsLin2 Direction`,  NA_character_),
        d3 = ifelse(ANCOMBC2_sig == 1, `ANCOM-BC2 Direction`, NA_character_),
        d4 = ifelse(ALDEx2_sig   == 1, `ALDEx2 Direction`,    NA_character_),
        stringsAsFactors = FALSE
      )
      apply(dirs, 1, function(r) {
        r_valid <- na.omit(r)
        if (length(r_valid) <= 1) return(NA_character_)
        if (length(unique(r_valid)) == 1) "Yes" else "No"
      })
    },
    
    # Score = 0 if directions conflict
    `Concordance Score` = ifelse(
      is.na(`Direction Concordant`) | `Direction Concordant` == "Yes",
      `Methods Agreeing`,
      0L
    )
  ) %>%
  select(
    `Taxon (lowest level)` = Taxon,
    Phylum, Class, Family, Genus,
    `ANCOM-BC2 W-stat`, `ANCOM-BC2 FDR`, `ANCOM-BC2 Direction`,
    `MaAsLin2 Coefficient`, `MaAsLin2 q-value`, `MaAsLin2 Direction`,
    `DESeq2 log2FC`, `DESeq2 padj`, `DESeq2 Direction`,
    `ALDEx2 Effect`, `ALDEx2 FDR`, `ALDEx2 Direction`,
    `Methods Agreeing`, `Direction Concordant`, `Concordance Score`
  ) %>%
  arrange(desc(`Concordance Score`), `DESeq2 padj`)

write.csv(consensus_table,
          file.path(tables_dir, "multi_method_DA_consensus_table.csv"),
          row.names = FALSE)

write.table(consensus_table,
            file.path(tables_dir, "multi_method_DA_consensus_table.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Summary
cat("\n=== CONSENSUS TABLE SUMMARY ===\n")
cat("Taxa with Concordance Score >= 2:\n")
high_concordance <- consensus_table[
  !is.na(consensus_table$`Concordance Score`) &
    consensus_table$`Concordance Score` >= 2, ]
print(high_concordance[, c("Taxon (lowest level)", "Methods Agreeing",
                           "Direction Concordant", "Concordance Score",
                           "DESeq2 Direction")])


# ==========================================================
# 18) SESSION INFO
# ==========================================================

sink(file.path(out_dir, "session_info.txt"))
sessionInfo()
sink()

cat("\n=== DONE: Disease vs control 16S analysis complete ===\n")
cat("Outputs saved in:", out_dir, "\n")






###################-----------------------END SESSION ---------------------------###########################################


# ==========================================================
# 19) SMALL SAMPLE SIZE - EXPLORATORY DA ANALYSIS
#
# Context: This section is designed for studies with small
# sample sizes (n < 20 per group) where standard FDR-corrected
# DA methods lack statistical power.
#
# Strategy:
#   - Relaxed FDR threshold (0.20) across all 4 methods
#   - Effect size prioritization over p-value significance
#   - Nominal p-value (0.05) concordance as secondary criterion
#   - All results explicitly labelled as exploratory/hypothesis-generating
#
# Publication note:
#   Report these findings as pilot/exploratory results.
#   Suggested methods statement:
#   "Due to the limited sample size (n = X per group), differential
#    abundance analyses were conducted at a relaxed FDR threshold
#    of 0.20 and results are considered hypothesis-generating,
#    requiring validation in larger independent cohorts."
# ==========================================================

cat("==> Section 19: Small-sample exploratory DA analysis ...\n")
cat("    Sample sizes:\n")
print(table(as.data.frame(sample_data(ps_genus_counts))[[group_col]]))

# ----------------------------------------------------------
# THRESHOLDS FOR SMALL SAMPLE ANALYSIS
# ----------------------------------------------------------

EXPLOR_FDR_THRESH    <- 0.20   # relaxed FDR - all 4 methods
EXPLOR_NOMINAL_THRESH <- 0.05  # nominal p-value - secondary screen
EXPLOR_LFC_THRESH    <- 1.0    # log2FC minimum (DESeq2)
EXPLOR_EFFECT_THRESH <- 0.5    # ALDEx2 effect size minimum (medium effect)

# output subdirectory
explor_dir <- file.path(out_dir, "exploratory_small_n")
dir.create(explor_dir, showWarnings = FALSE)


# ----------------------------------------------------------
# 19A) DESeq2 - relaxed threshold + nominal p filter
# ----------------------------------------------------------

deseq2_explor <- res_df %>%
  dplyr::mutate(
    # significance tiers
    DESeq2_FDR20     = !is.na(padj)   & padj   < EXPLOR_FDR_THRESH &
      abs(log2FoldChange) > EXPLOR_LFC_THRESH,
    DESeq2_nominal05 = !is.na(pvalue) & pvalue < EXPLOR_NOMINAL_THRESH &
      abs(log2FoldChange) > EXPLOR_LFC_THRESH,
    Tier = dplyr::case_when(
      !is.na(padj) & padj < 0.05                          ~ "FDR < 0.05",
      !is.na(padj) & padj < EXPLOR_FDR_THRESH             ~ "FDR < 0.20",
      !is.na(pvalue) & pvalue < EXPLOR_NOMINAL_THRESH     ~ "nominal p < 0.05",
      TRUE                                                  ~ "ns"
    )
  ) %>%
  dplyr::filter(DESeq2_nominal05 | DESeq2_FDR20) %>%
  dplyr::arrange(pvalue)

write.csv(
  deseq2_explor,
  file.path(explor_dir, "DESeq2_exploratory_smalln.csv"),
  row.names = FALSE
)
cat("    DESeq2 exploratory candidates:", nrow(deseq2_explor), "\n")


# ----------------------------------------------------------
# 19B) ALDEx2 - effect size prioritization
# ----------------------------------------------------------

aldex_explor <- aldex_res %>%
  dplyr::mutate(
    ALDEx2_FDR20     = !is.na(wi.eBH) & wi.eBH < EXPLOR_FDR_THRESH,
    ALDEx2_effect_med = abs(effect)   >= EXPLOR_EFFECT_THRESH,
    Tier = dplyr::case_when(
      !is.na(wi.eBH) & wi.eBH < 0.05                      ~ "FDR < 0.05",
      !is.na(wi.eBH) & wi.eBH < EXPLOR_FDR_THRESH         ~ "FDR < 0.20",
      abs(effect)    >= 1.0                                ~ "effect >= 1.0",
      abs(effect)    >= EXPLOR_EFFECT_THRESH               ~ "effect >= 0.5",
      TRUE                                                  ~ "ns"
    )
  ) %>%
  dplyr::filter(ALDEx2_FDR20 | ALDEx2_effect_med) %>%
  dplyr::arrange(desc(abs(effect)))

write.csv(
  aldex_explor,
  file.path(explor_dir, "ALDEx2_exploratory_smalln.csv"),
  row.names = FALSE
)
cat("    ALDEx2 exploratory candidates:", nrow(aldex_explor), "\n")


# ----------------------------------------------------------
# 19C) ANCOM-BC2 - relaxed FDR
# ----------------------------------------------------------

ancom_explor <- ancom_df %>%
  dplyr::mutate(
    Taxon = if ("taxon" %in% colnames(ancom_df)) taxon else Taxon,
    ANCOMBC2_FDR20 = !is.na(.data[[ancom_q_col]]) &
      .data[[ancom_q_col]] < EXPLOR_FDR_THRESH,
    Tier = dplyr::case_when(
      !is.na(.data[[ancom_q_col]]) & .data[[ancom_q_col]] < 0.05  ~ "FDR < 0.05",
      !is.na(.data[[ancom_q_col]]) & .data[[ancom_q_col]] < 0.20  ~ "FDR < 0.20",
      TRUE                                                          ~ "ns"
    )
  ) %>%
  dplyr::filter(ANCOMBC2_FDR20) %>%
  dplyr::arrange(.data[[ancom_q_col]])

write.csv(
  ancom_explor,
  file.path(explor_dir, "ANCOMBC2_exploratory_smalln.csv"),
  row.names = FALSE
)
cat("    ANCOM-BC2 exploratory candidates:", nrow(ancom_explor), "\n")


# ----------------------------------------------------------
# 19D) MaAsLin2 - relaxed FDR
# ----------------------------------------------------------

maaslin_explor <- maaslin_all %>%
  dplyr::filter(metadata == group_col) %>%
  dplyr::mutate(
    MaAsLin2_FDR20     = !is.na(qval) & qval  < EXPLOR_FDR_THRESH,
    MaAsLin2_nominal05 = !is.na(pval) & pval  < EXPLOR_NOMINAL_THRESH,
    Taxon = feature,
    Direction = dplyr::case_when(
      coef > 0 ~ paste("Higher in", case_level),
      coef < 0 ~ paste("Higher in", control_level),
      TRUE     ~ NA_character_
    ),
    Tier = dplyr::case_when(
      !is.na(qval) & qval < 0.05                          ~ "FDR < 0.05",
      !is.na(qval) & qval < EXPLOR_FDR_THRESH             ~ "FDR < 0.20",
      !is.na(pval) & pval < EXPLOR_NOMINAL_THRESH         ~ "nominal p < 0.05",
      TRUE                                                  ~ "ns"
    )
  ) %>%
  dplyr::filter(MaAsLin2_FDR20 | MaAsLin2_nominal05) %>%
  dplyr::arrange(pval)

write.csv(
  maaslin_explor,
  file.path(explor_dir, "MaAsLin2_exploratory_smalln.csv"),
  row.names = FALSE
)
cat("    MaAsLin2 exploratory candidates:", nrow(maaslin_explor), "\n")


# ----------------------------------------------------------
# 19E) EXPLORATORY CONSENSUS TABLE
#      Significance = FDR < 0.20 OR (nominal p < 0.05 + effect)
# ----------------------------------------------------------

cat("==> Building exploratory consensus table ...\n")

# name-cleaning function - fixes MaAsLin2 vs DESeq2 naming mismatches
clean_taxon_name <- function(x) {
  x <- gsub("\\.",    "-", x)          # UCG.009  -> UCG-009
  x <- gsub("^X\\.", "",  x)           # X.Eubacterium. -> Eubacterium.
  x <- gsub("^X([0-9a-f]{32})", "\\1", x)  # Xhash -> hash
  x <- gsub("-$",     "",  x)          # trailing dash
  x <- trimws(x)
  return(x)
}

# ---------- DESeq2 ----------
deseq2_explor_clean <- res_df %>%
  dplyr::mutate(Taxon = clean_taxon_name(Taxon)) %>%
  dplyr::select(
    Taxon, TaxonID,
    Phylum, Class, Family, Genus,
    `DESeq2 log2FC`      = log2FoldChange,
    `DESeq2 pvalue`      = pvalue,
    `DESeq2 padj`        = padj,
    `DESeq2 Direction`   = Direction
  )

# ---------- MaAsLin2 ----------
maaslin_explor_clean <- maaslin_all %>%
  dplyr::filter(metadata == group_col) %>%
  dplyr::mutate(
    Taxon = clean_taxon_name(feature),
    `MaAsLin2 Direction` = dplyr::case_when(
      coef > 0 ~ paste("Higher in", case_level),
      coef < 0 ~ paste("Higher in", control_level),
      TRUE     ~ NA_character_
    )
  ) %>%
  dplyr::group_by(Taxon) %>%
  dplyr::slice_min(qval, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    Taxon,
    `MaAsLin2 Coefficient`  = coef,
    `MaAsLin2 pvalue`       = pval,
    `MaAsLin2 q-value`      = qval,
    `MaAsLin2 Direction`
  )

# ---------- ANCOM-BC2 ----------
ancom_explor_clean <- ancom_df %>%
  dplyr::mutate(
    Taxon = clean_taxon_name(
      if ("taxon" %in% colnames(ancom_df)) taxon else Taxon
    ),
    `ANCOM-BC2 Direction` = dplyr::case_when(
      .data[[ancom_lfc_col]] > 0 ~ paste("Higher in", case_level),
      .data[[ancom_lfc_col]] < 0 ~ paste("Higher in", control_level),
      TRUE                       ~ NA_character_
    )
  ) %>%
  dplyr::group_by(Taxon) %>%
  dplyr::slice_min(.data[[ancom_q_col]], n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    Taxon,
    `ANCOM-BC2 W-stat`    = all_of(ancom_w_col),
    `ANCOM-BC2 FDR`       = all_of(ancom_q_col),
    `ANCOM-BC2 Direction`
  )

# ---------- ALDEx2 ----------
aldex_explor_clean <- aldex_res %>%
  dplyr::mutate(Taxon = clean_taxon_name(Taxon)) %>%
  dplyr::group_by(Taxon) %>%
  dplyr::slice_min(wi.eBH, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    Taxon,
    `ALDEx2 Effect`     = effect,
    `ALDEx2 FDR`        = wi.eBH,
    `ALDEx2 Direction`  = Direction
  )

# ---------- Merge ----------
explor_consensus <- deseq2_explor_clean %>%
  full_join(maaslin_explor_clean, by = "Taxon") %>%
  full_join(ancom_explor_clean,   by = "Taxon") %>%
  full_join(aldex_explor_clean,   by = "Taxon") %>%
  dplyr::mutate(
    
    # ---- significance flags: FDR < 0.20 OR nominal p < 0.05 ----
    DESeq2_sig = as.integer(
      (!is.na(`DESeq2 padj`)   & `DESeq2 padj`   < EXPLOR_FDR_THRESH &
         abs(`DESeq2 log2FC`)  > EXPLOR_LFC_THRESH) |
        (!is.na(`DESeq2 pvalue`) & `DESeq2 pvalue` < EXPLOR_NOMINAL_THRESH &
           abs(`DESeq2 log2FC`)  > EXPLOR_LFC_THRESH)
    ),
    MaAsLin2_sig = as.integer(
      (!is.na(`MaAsLin2 q-value`) & `MaAsLin2 q-value` < EXPLOR_FDR_THRESH) |
        (!is.na(`MaAsLin2 pvalue`)  & `MaAsLin2 pvalue`  < EXPLOR_NOMINAL_THRESH)
    ),
    ANCOMBC2_sig = as.integer(
      !is.na(`ANCOM-BC2 FDR`) & `ANCOM-BC2 FDR` < EXPLOR_FDR_THRESH
    ),
    ALDEx2_sig = as.integer(
      (!is.na(`ALDEx2 FDR`)    & `ALDEx2 FDR`    < EXPLOR_FDR_THRESH) |
        (!is.na(`ALDEx2 Effect`) & abs(`ALDEx2 Effect`) >= EXPLOR_EFFECT_THRESH)
    ),
    
    # ---- concordance count ----
    `Methods Agreeing` = DESeq2_sig + MaAsLin2_sig + ANCOMBC2_sig + ALDEx2_sig,
    
    # ---- directional concordance among significant methods ----
    `Direction Concordant` = {
      dirs <- data.frame(
        d1 = ifelse(DESeq2_sig   == 1, `DESeq2 Direction`,    NA_character_),
        d2 = ifelse(MaAsLin2_sig == 1, `MaAsLin2 Direction`,  NA_character_),
        d3 = ifelse(ANCOMBC2_sig == 1, `ANCOM-BC2 Direction`, NA_character_),
        d4 = ifelse(ALDEx2_sig   == 1, `ALDEx2 Direction`,    NA_character_),
        stringsAsFactors = FALSE
      )
      apply(dirs, 1, function(r) {
        r_valid <- na.omit(r)
        if (length(r_valid) <= 1) return(NA_character_)
        if (length(unique(r_valid)) == 1) "Yes" else "No"
      })
    },
    
    # ---- concordance score: 0 if directions conflict ----
    `Concordance Score` = ifelse(
      is.na(`Direction Concordant`) | `Direction Concordant` == "Yes",
      `Methods Agreeing`,
      0L
    ),
    
    # ---- publication tier for each taxon ----
    `Evidence Tier` = dplyr::case_when(
      `Concordance Score` >= 3                              ~ "Strong (>=3 methods)",
      `Concordance Score` == 2                              ~ "Moderate (2 methods)",
      `Concordance Score` == 1 & DESeq2_sig   == 1         ~ "Weak (DESeq2 only)",
      `Concordance Score` == 1 & ANCOMBC2_sig == 1         ~ "Weak (ANCOM-BC2 only)",
      `Concordance Score` == 1 & ALDEx2_sig   == 1         ~ "Weak (ALDEx2 only)",
      `Concordance Score` == 1 & MaAsLin2_sig == 1         ~ "Weak (MaAsLin2 only)",
      TRUE                                                   ~ "Not significant"
    ),
    
    # ---- recommended placement in paper ----
    `Paper Placement` = dplyr::case_when(
      `Concordance Score` >= 2 & `Direction Concordant` == "Yes" ~ "Main Table",
      `Concordance Score` == 1                                    ~ "Supplementary",
      TRUE                                                         ~ "Not reported"
    )
  ) %>%
  dplyr::select(
    `Taxon (lowest level)` = Taxon,
    TaxonID,
    Phylum, Class, Family, Genus,
    `ANCOM-BC2 W-stat`, `ANCOM-BC2 FDR`, `ANCOM-BC2 Direction`,
    `MaAsLin2 Coefficient`, `MaAsLin2 pvalue`, `MaAsLin2 q-value`, `MaAsLin2 Direction`,
    `DESeq2 log2FC`, `DESeq2 pvalue`, `DESeq2 padj`, `DESeq2 Direction`,
    `ALDEx2 Effect`, `ALDEx2 FDR`, `ALDEx2 Direction`,
    `Methods Agreeing`, `Direction Concordant`,
    `Concordance Score`, `Evidence Tier`, `Paper Placement`
  ) %>%
  dplyr::arrange(desc(`Concordance Score`), `DESeq2 pvalue`)

# save
write.csv(
  explor_consensus,
  file.path(explor_dir, "exploratory_DA_consensus_smalln.csv"),
  row.names = FALSE
)

write.table(
  explor_consensus,
  file.path(explor_dir, "exploratory_DA_consensus_smalln.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)


# ----------------------------------------------------------
# 19F) SUMMARY PRINT
# ----------------------------------------------------------

cat("\n=== EXPLORATORY CONSENSUS SUMMARY (small n) ===\n")
cat("Thresholds used: FDR <", EXPLOR_FDR_THRESH,
    "| nominal p <", EXPLOR_NOMINAL_THRESH,
    "| ALDEx2 effect >=", EXPLOR_EFFECT_THRESH, "\n\n")

# taxa by tier
tier_summary <- explor_consensus %>%
  dplyr::count(`Evidence Tier`) %>%
  dplyr::arrange(desc(n))
print(tier_summary)

cat("\n--- Main Table candidates (Concordance >= 2, concordant direction) ---\n")
main_taxa <- explor_consensus[
  !is.na(explor_consensus$`Concordance Score`) &
    explor_consensus$`Concordance Score` >= 2 &
    !is.na(explor_consensus$`Direction Concordant`) &
    explor_consensus$`Direction Concordant` == "Yes", ]

if (nrow(main_taxa) > 0) {
  print(main_taxa[, c("Taxon (lowest level)", "Phylum",
                      "Methods Agreeing", "Concordance Score",
                      "Evidence Tier", "DESeq2 Direction",
                      "DESeq2 log2FC", "ALDEx2 Effect")])
} else {
  cat("No taxa reached Concordance Score >= 2.\n")
  cat("Consider reporting top candidates by individual method (Supplementary).\n")
}

cat("\n--- Supplementary candidates (Concordance = 1) ---\n")
supp_taxa <- explor_consensus[
  !is.na(explor_consensus$`Concordance Score`) &
    explor_consensus$`Concordance Score` == 1, ]
cat("Total:", nrow(supp_taxa), "taxa\n")

# top 10 by DESeq2 pvalue
if (nrow(supp_taxa) > 0) {
  supp_top <- head(supp_taxa[order(supp_taxa$`DESeq2 pvalue`, na.last = TRUE), ], 10)
  print(supp_top[, c("Taxon (lowest level)", "Evidence Tier",
                     "DESeq2 log2FC", "DESeq2 pvalue",
                     "ALDEx2 Effect", "ANCOM-BC2 FDR")])
}


# ----------------------------------------------------------
# 19G) EFFECT SIZE PLOT - ALDEx2 (most reliable with small n)
# ----------------------------------------------------------

aldex_plot_df <- aldex_res %>%
  dplyr::mutate(
    Taxon     = clean_taxon_name(Taxon),
    Highlight = dplyr::case_when(
      wi.eBH < 0.05                              ~ "FDR < 0.05",
      wi.eBH < EXPLOR_FDR_THRESH                 ~ "FDR < 0.20",
      abs(effect) >= 1.0                         ~ "Effect >= 1.0",
      abs(effect) >= EXPLOR_EFFECT_THRESH        ~ "Effect >= 0.5",
      TRUE                                        ~ "ns"
    ),
    Highlight = factor(Highlight,
                       levels = c("FDR < 0.05", "FDR < 0.20",
                                  "Effect >= 1.0", "Effect >= 0.5", "ns"))
  ) %>%
  dplyr::arrange(Highlight)

label_aldex <- aldex_plot_df %>%
  dplyr::filter(Highlight != "ns") %>%
  dplyr::arrange(desc(abs(effect))) %>%
  head(15)

p_aldex_effect <- ggplot(
  aldex_plot_df,
  aes(x = diff.btw, y = effect, color = Highlight)
) +
  geom_point(alpha = 0.6, size = 2) +
  geom_hline(yintercept = c(-EXPLOR_EFFECT_THRESH, EXPLOR_EFFECT_THRESH),
             linetype = 2, color = "grey40") +
  geom_hline(yintercept = c(-1, 1),
             linetype = 3, color = "firebrick", alpha = 0.6) +
  ggrepel::geom_text_repel(
    data = label_aldex,
    aes(label = Taxon),
    size = 2.8, max.overlaps = 25
  ) +
  scale_color_manual(values = c(
    "FDR < 0.05"  = "#D6604D",
    "FDR < 0.20"  = "#F4A582",
    "Effect >= 1.0" = "#4393C3",
    "Effect >= 0.5" = "#92C5DE",
    "ns"           = "grey75"
  )) +
  theme_classic(base_size = 13) +
  labs(
    title    = paste(study_id, "- ALDEx2 effect size plot (small n)"),
    subtitle = paste0("Dashed = effect +/-", EXPLOR_EFFECT_THRESH,
                      " | Dotted = effect +/-1.0"),
    x        = "Difference between group means (CLR)",
    y        = "Effect size",
    color    = "Significance"
  )

ggsave(
  file.path(explor_dir, "ALDEx2_effect_size_plot_smalln.png"),
  p_aldex_effect, width = 9, height = 6, dpi = 300
)
ggsave(
  file.path(explor_dir, "ALDEx2_effect_size_plot_smalln.pdf"),
  p_aldex_effect, width = 9, height = 6
)


# ----------------------------------------------------------
# 19H) DESeq2 VOLCANO - nominal p threshold
# ----------------------------------------------------------

res_df_plot <- res_df %>%
  dplyr::mutate(
    Taxon = clean_taxon_name(Taxon),
    Highlight = dplyr::case_when(
      !is.na(padj)   & padj   < 0.05 & abs(log2FoldChange) > EXPLOR_LFC_THRESH ~ "FDR < 0.05",
      !is.na(padj)   & padj   < 0.20 & abs(log2FoldChange) > EXPLOR_LFC_THRESH ~ "FDR < 0.20",
      !is.na(pvalue) & pvalue < 0.05 & abs(log2FoldChange) > EXPLOR_LFC_THRESH ~ "nominal p < 0.05",
      TRUE                                                                        ~ "ns"
    ),
    Highlight = factor(Highlight,
                       levels = c("FDR < 0.05", "FDR < 0.20",
                                  "nominal p < 0.05", "ns")),
    neglog10p = -log10(pvalue)
  )

label_volcano <- res_df_plot %>%
  dplyr::filter(Highlight != "ns") %>%
  dplyr::arrange(pvalue) %>%
  head(15)

p_volcano_explor <- ggplot(
  res_df_plot,
  aes(x = log2FC_plot, y = neglog10p)
) +
  geom_point(aes(color = Highlight), alpha = 0.55, size = 1.8) +
  geom_vline(xintercept = c(-EXPLOR_LFC_THRESH, EXPLOR_LFC_THRESH),
             linetype = 2, color = "grey40") +
  geom_hline(yintercept = -log10(EXPLOR_NOMINAL_THRESH),
             linetype = 2, color = "grey40") +
  ggrepel::geom_text_repel(
    data = label_volcano,
    aes(label = Taxon),
    size = 2.8, max.overlaps = 25
  ) +
  scale_color_manual(values = c(
    "FDR < 0.05"       = "#D6604D",
    "FDR < 0.20"       = "#F4A582",
    "nominal p < 0.05" = "#92C5DE",
    "ns"                = "grey75"
  )) +
  theme_classic(base_size = 13) +
  labs(
    title    = paste(study_id, "- DESeq2 volcano (small n, nominal p)"),
    subtitle = paste0("log2FC capped +/-10 | vertical lines = +/-",
                      EXPLOR_LFC_THRESH),
    x        = paste0("log2FC: ", case_level, " vs ", control_level),
    y        = "-log10(nominal p-value)",
    color    = "Significance"
  )

ggsave(
  file.path(explor_dir, "DESeq2_volcano_smalln.png"),
  p_volcano_explor, width = 9, height = 6, dpi = 300
)
ggsave(
  file.path(explor_dir, "DESeq2_volcano_smalln.pdf"),
  p_volcano_explor, width = 9, height = 6
)


# ----------------------------------------------------------
# 19I) CLR BOXPLOTS for top concordant taxa
# ----------------------------------------------------------

if (nrow(main_taxa) > 0) {
  
  top_taxa_plot <- head(main_taxa$`Taxon (lowest level)`, 12)
  
  # build CLR long format
  clr_long_plot <- as.data.frame(t(clr_genus)) %>%
    tibble::rownames_to_column("SampleID") %>%
    tidyr::pivot_longer(-SampleID, names_to = "TaxonID", values_to = "CLR") %>%
    dplyr::left_join(
      data.frame(
        TaxonID = rownames(as.data.frame(tax_table(ps_genus_counts))),
        Taxon   = clean_taxon_name(
          genus_label(
            as.data.frame(tax_table(ps_genus_counts))$Genus,
            as.data.frame(tax_table(ps_genus_counts))$Family,
            rownames(as.data.frame(tax_table(ps_genus_counts)))
          )
        )
      ),
      by = "TaxonID"
    ) %>%
    dplyr::filter(Taxon %in% top_taxa_plot) %>%
    dplyr::left_join(
      data.frame(
        SampleID = rownames(as.data.frame(as.matrix(sample_data(ps_genus_counts)))),
        Group    = as.character(
          as.data.frame(as.matrix(sample_data(ps_genus_counts)))[[group_col]]
        )
      ),
      by = "SampleID"
    )
  
  p_clr_box <- ggplot(
    clr_long_plot,
    aes(x = Group, y = CLR, fill = Group)
  ) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_jitter(width = 0.15, size = 2, alpha = 0.8) +
    facet_wrap(~ Taxon, scales = "free_y", ncol = 4) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          strip.text = element_text(size = 8, face = "italic")) +
    labs(
      title    = paste(study_id, "- CLR abundance: concordant taxa (small n)"),
      subtitle = "CLR = centered log-ratio (pseudocount +1)",
      x        = NULL,
      y        = "CLR abundance"
    )
  
  ggsave(
    file.path(explor_dir, "CLR_boxplots_concordant_taxa_smalln.png"),
    p_clr_box,
    width  = min(4 * 4, 16),
    height = ceiling(length(top_taxa_plot) / 4) * 3.5,
    dpi    = 300
  )
  ggsave(
    file.path(explor_dir, "CLR_boxplots_concordant_taxa_smalln.pdf"),
    p_clr_box,
    width  = min(4 * 4, 16),
    height = ceiling(length(top_taxa_plot) / 4) * 3.5
  )
} else {
  cat("No concordant taxa available for CLR boxplots; skipping CLR boxplot output.\n")
}

# ----------------------------------------------------------
# summary of output files
# ----------------------------------------------------------

cat("\n=== Section 19 outputs saved in:", explor_dir, "===\n")
cat("  DESeq2_exploratory_smalln.csv\n")
cat("  ALDEx2_exploratory_smalln.csv\n")
cat("  ANCOMBC2_exploratory_smalln.csv\n")
cat("  MaAsLin2_exploratory_smalln.csv\n")
cat("  exploratory_DA_consensus_smalln.csv   <- main consensus table\n")
cat("  exploratory_DA_consensus_smalln.tsv\n")
cat("  ALDEx2_effect_size_plot_smalln.png/pdf\n")
cat("  DESeq2_volcano_smalln.png/pdf\n")
if (nrow(main_taxa) > 0)
  cat("  CLR_boxplots_concordant_taxa_smalln.png\n")










# ==========================================================
# 20) SEX-ADJUSTED SENSITIVITY ANALYSIS
# ==========================================================

cat("\n==> Running sex-adjusted sensitivity analysis ...\n")

sex_covariate <- "sex"
sex_dir <- file.path(out_dir, "sex_adjusted")
sex_tables_dir <- file.path(sex_dir, "tables")
sex_figs_dir <- file.path(sex_dir, "figures")
sex_rds_dir <- file.path(sex_dir, "rds")
for (d in c(sex_tables_dir, sex_figs_dir, sex_rds_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

sex_meta <- as.data.frame(sample_data(ps), check.names = FALSE)
sex_available <- sex_covariate %in% colnames(sex_meta)

if (!sex_available) {
  cat("Sex-adjusted analysis skipped: metadata column 'sex' was not found.\n")
} else {
  is_valid_metadata_value <- function(x) {
    z <- trimws(as.character(x))
    !is.na(z) & nzchar(z) & !(toupper(z) %in% c("NA", "N/A", "UNKNOWN", "NULL"))
  }

  valid_sex <- is_valid_metadata_value(sex_meta[[sex_covariate]])
  valid_group <- is_valid_metadata_value(sex_meta[[group_col]])
  sex_keep_samples <- rownames(sex_meta)[valid_sex & valid_group]
  sex_values_kept <- trimws(as.character(sex_meta[[sex_covariate]][match(sex_keep_samples, rownames(sex_meta))]))

  cat("Sex-adjusted candidate samples:", length(sex_keep_samples), "\n")
  cat("Sex levels among candidate samples:", paste(names(table(sex_values_kept)), as.integer(table(sex_values_kept)), collapse = "; "), "\n")
  cat("Group x sex among candidate samples:\n")
  print(table(
    group = sex_meta[[group_col]][match(sex_keep_samples, rownames(sex_meta))],
    sex = sex_values_kept,
    useNA = "ifany"
  ))

  if (length(sex_keep_samples) < 6 || length(unique(sex_values_kept)) < 2) {
    cat("Sex-adjusted analysis skipped: not enough samples with both group and sex, or sex has <2 levels.\n")
  } else {
    ps_sex <- prune_samples(sex_keep_samples, ps)
    ps_sex <- prune_taxa(taxa_sums(ps_sex) > 0, ps_sex)

    sample_data(ps_sex)[[group_col]] <- factor(sample_data(ps_sex)[[group_col]])
    sample_data(ps_sex)[[group_col]] <- relevel(sample_data(ps_sex)[[group_col]], ref = control_level)
    sample_data(ps_sex)[[sex_covariate]] <- factor(sample_data(ps_sex)[[sex_covariate]])

    sex_model_formula <- build_formula(group_col, sex_covariate)

    sex_model_info <- data.frame(
      study_id = study_id,
      comparison = paste(case_level, "vs", control_level),
      covariate = sex_covariate,
      n_samples = nsamples(ps_sex),
      n_taxa = ntaxa(ps_sex),
      group_counts = paste(names(table(sample_data(ps_sex)[[group_col]])), as.integer(table(sample_data(ps_sex)[[group_col]])), collapse = "; "),
      sex_counts = paste(names(table(sample_data(ps_sex)[[sex_covariate]])), as.integer(table(sample_data(ps_sex)[[sex_covariate]])), collapse = "; "),
      design_formula = paste(deparse(sex_model_formula), collapse = " "),
      stringsAsFactors = FALSE
    )
    write.csv(sex_model_info, file.path(sex_tables_dir, "sex_adjusted_model_info.csv"), row.names = FALSE)

    # Alpha diversity adjusted for sex: Shannon/Simpson linear models.
    alpha_sex_df <- estimate_richness(ps_sex, measures = c("Shannon", "Simpson"))
    alpha_sex_df$SampleID <- rownames(alpha_sex_df)
    sex_meta_df <- as.data.frame(sample_data(ps_sex), check.names = FALSE)
    sex_meta_df$SampleID <- rownames(sex_meta_df)
    alpha_sex_df <- left_join(alpha_sex_df, sex_meta_df, by = "SampleID")

    shannon_lm <- lm(as.formula(paste("Shannon ~", paste(c(group_col, sex_covariate), collapse = " + "))), data = alpha_sex_df)
    simpson_lm <- lm(as.formula(paste("Simpson ~", paste(c(group_col, sex_covariate), collapse = " + "))), data = alpha_sex_df)

    sink(file.path(sex_tables_dir, "alpha_diversity_sex_adjusted_lm.txt"))
    cat("=== Shannon adjusted for sex ===\n")
    print(summary(shannon_lm))
    cat("\n=== Simpson adjusted for sex ===\n")
    print(summary(simpson_lm))
    sink()

    # Beta diversity adjusted for sex: PERMANOVA.
    ps_sex_tss <- transform_sample_counts(ps_sex, function(x) x / sum(x))
    sex_bray_dist <- phyloseq::distance(ps_sex_tss, method = "bray")
    sex_permanova_df <- data.frame(sample_data(ps_sex_tss), check.names = FALSE)
    sex_permanova_res <- vegan::adonis2(
      formula = update(sex_model_formula, sex_bray_dist ~ .),
      data = sex_permanova_df,
      permutations = 999,
      by = "margin"
    )
    write.csv(as.data.frame(sex_permanova_res),
              file.path(sex_tables_dir, "permanova_bray_sex_adjusted.csv"))

    sink(file.path(sex_tables_dir, "permanova_bray_sex_adjusted.txt"))
    print(sex_permanova_res)
    sink()

    # DESeq2 adjusted for sex at genus level.
    ps_genus_counts_sex <- tax_glom(ps_sex, taxrank = "Genus")
    ps_genus_counts_sex <- prune_taxa(taxa_sums(ps_genus_counts_sex) > 0, ps_genus_counts_sex)

    dds_sex <- phyloseq_to_deseq2(ps_genus_counts_sex, sex_model_formula)
    dds_sex <- estimateSizeFactors(dds_sex, type = "poscounts")
    dds_sex <- DESeq(dds_sex, fitType = "local", quiet = TRUE)

    res_deseq2_sex <- results(
      dds_sex,
      contrast = c(group_col, case_level, control_level),
      alpha = PADJ_THRESH,
      independentFiltering = TRUE,
      cooksCutoff = TRUE
    )

    res_sex_df <- as.data.frame(res_deseq2_sex)
    res_sex_df$TaxonID <- rownames(res_sex_df)
    tax_genus_sex_df <- as.data.frame(tax_table(ps_genus_counts_sex))
    tax_genus_sex_df$TaxonID <- rownames(tax_genus_sex_df)

    res_sex_df <- left_join(res_sex_df, tax_genus_sex_df, by = "TaxonID") %>%
      mutate(
        Taxon = genus_label(Genus, Family, TaxonID),
        Direction = case_when(
          log2FoldChange > 0 ~ paste("Higher in", case_level),
          log2FoldChange < 0 ~ paste("Higher in", control_level),
          TRUE ~ NA_character_
        ),
        Significant = ifelse(!is.na(padj) & padj < PADJ_THRESH & abs(log2FoldChange) > LFC_THRESH, "Yes", "No"),
        neglog10padj = -log10(padj),
        log2FC_plot = pmax(pmin(log2FoldChange, 10), -10)
      )

    write.csv(res_sex_df,
              file.path(sex_tables_dir, "deseq2_sex_adjusted_all_results.csv"),
              row.names = FALSE)

    deseq2_sex_sig <- res_sex_df %>%
      filter(!is.na(padj), padj < PADJ_THRESH, abs(log2FoldChange) > LFC_THRESH) %>%
      arrange(padj)
    write.csv(deseq2_sex_sig,
              file.path(sex_tables_dir, "deseq2_sex_adjusted_significant.csv"),
              row.names = FALSE)

    label_sex_df <- head(arrange(deseq2_sex_sig, padj), 15)
    p_volcano_sex <- ggplot(res_sex_df, aes(x = log2FC_plot, y = neglog10padj)) +
      geom_point(aes(color = Significant), alpha = 0.5, size = 1.7) +
      geom_vline(xintercept = c(-LFC_THRESH, LFC_THRESH), linetype = 2, color = "grey40") +
      geom_hline(yintercept = -log10(PADJ_THRESH), linetype = 2, color = "grey40") +
      ggrepel::geom_text_repel(data = label_sex_df, aes(label = Taxon), size = 3, max.overlaps = 30) +
      scale_color_manual(values = c("No" = "grey70", "Yes" = "#D6604D")) +
      theme_classic(base_size = 13) +
      labs(title = paste(study_id, "- DESeq2 volcano adjusted for sex"),
           x = paste0("log2FC (capped +/-10): ", case_level, " vs ", control_level),
           y = paste0("-log10(padj), threshold = ", PADJ_THRESH))

    ggsave(file.path(sex_figs_dir, "volcano_deseq2_sex_adjusted.png"),
           p_volcano_sex, width = 8, height = 6, dpi = 300)
    ggsave(file.path(sex_figs_dir, "volcano_deseq2_sex_adjusted.pdf"),
           p_volcano_sex, width = 8, height = 6)

    saveRDS(dds_sex, file.path(sex_rds_dir, "deseq2_sex_adjusted_dds.rds"))

    # MaAsLin2 adjusted for sex.
    maaslin_abund_sex <- as.data.frame(otu_table(ps_genus_counts_sex))
    if (taxa_are_rows(ps_genus_counts_sex)) maaslin_abund_sex <- t(maaslin_abund_sex)
    maaslin_abund_sex <- as.data.frame(maaslin_abund_sex)

    tax_maaslin_sex <- as.data.frame(tax_table(ps_genus_counts_sex))
    genus_names_sex <- genus_label(tax_maaslin_sex$Genus, tax_maaslin_sex$Family, rownames(tax_maaslin_sex))
    colnames(maaslin_abund_sex) <- make.unique(genus_names_sex)

    meta_maaslin_sex <- data.frame(sample_data(ps_genus_counts_sex), check.names = FALSE, stringsAsFactors = FALSE)
    common_s_sex <- base::intersect(rownames(meta_maaslin_sex), rownames(maaslin_abund_sex))
    maaslin_abund_sex <- maaslin_abund_sex[common_s_sex, , drop = FALSE]
    meta_maaslin_sex <- meta_maaslin_sex[common_s_sex, , drop = FALSE]

    maaslin_sex_dir <- file.path(sex_dir, "maaslin2_output_sex_adjusted")
    dir.create(maaslin_sex_dir, showWarnings = FALSE, recursive = TRUE)

    fit_maaslin_sex <- Maaslin2(
      input_data = maaslin_abund_sex,
      input_metadata = meta_maaslin_sex,
      output = maaslin_sex_dir,
      fixed_effects = c(sex_covariate, group_col),
      normalization = "TSS",
      transform = "LOG",
      analysis_method = "LM",
      correction = "BH",
      standardize = FALSE,
      plot_heatmap = TRUE,
      plot_scatter = TRUE,
      min_prevalence = 0.10
    )

    maaslin_sex_all <- read.delim(file.path(maaslin_sex_dir, "all_results.tsv"), check.names = FALSE)
    write.csv(maaslin_sex_all,
              file.path(sex_tables_dir, "maaslin2_sex_adjusted_all_results.csv"),
              row.names = FALSE)

    maaslin_sex_group <- maaslin_sex_all %>%
      filter(metadata == group_col) %>%
      arrange(qval, pval)
    write.csv(maaslin_sex_group,
              file.path(sex_tables_dir, "maaslin2_sex_adjusted_group_results.csv"),
              row.names = FALSE)

    # Sex-adjusted multi-method consensus table.
    # This table intentionally uses only methods run with sex in the model.
    deseq2_sex_clean <- res_sex_df %>%
      select(
        Taxon,
        Phylum, Class, Family, Genus,
        `DESeq2 sex-adjusted log2FC` = log2FoldChange,
        `DESeq2 sex-adjusted pvalue` = pvalue,
        `DESeq2 sex-adjusted padj` = padj,
        `DESeq2 sex-adjusted Direction` = Direction
      )
    deseq2_sex_clean$Taxon <- clean_taxon_name(deseq2_sex_clean$Taxon)

    maaslin_sex_clean <- maaslin_sex_group %>%
      mutate(
        Taxon = feature,
        `MaAsLin2 sex-adjusted Direction` = case_when(
          coef > 0 ~ paste("Higher in", case_level),
          coef < 0 ~ paste("Higher in", control_level),
          TRUE ~ NA_character_
        )
      ) %>%
      select(
        Taxon,
        `MaAsLin2 sex-adjusted Coefficient` = coef,
        `MaAsLin2 sex-adjusted pvalue` = pval,
        `MaAsLin2 sex-adjusted q-value` = qval,
        `MaAsLin2 sex-adjusted Direction`
      )
    maaslin_sex_clean$Taxon <- clean_taxon_name(maaslin_sex_clean$Taxon)

    sex_adjusted_consensus_table <- deseq2_sex_clean %>%
      full_join(maaslin_sex_clean, by = "Taxon") %>%
      mutate(
        DESeq2_sex_adjusted_sig = as.integer(
          !is.na(`DESeq2 sex-adjusted padj`) &
            `DESeq2 sex-adjusted padj` < PADJ_THRESH &
            abs(`DESeq2 sex-adjusted log2FC`) > LFC_THRESH
        ),
        MaAsLin2_sex_adjusted_sig = as.integer(
          !is.na(`MaAsLin2 sex-adjusted q-value`) &
            `MaAsLin2 sex-adjusted q-value` < PADJ_THRESH
        ),
        `Methods Agreeing` = DESeq2_sex_adjusted_sig + MaAsLin2_sex_adjusted_sig,
        `Direction Concordant` = case_when(
          `Methods Agreeing` < 2 ~ NA_character_,
          `DESeq2 sex-adjusted Direction` == `MaAsLin2 sex-adjusted Direction` ~ "Yes",
          TRUE ~ "No"
        ),
        `Concordance Score` = ifelse(
          is.na(`Direction Concordant`) | `Direction Concordant` == "Yes",
          `Methods Agreeing`,
          0L
        ),
        `Model Covariate` = sex_covariate,
        `Consensus Type` = "Sex-adjusted sensitivity; DESeq2 + MaAsLin2 only"
      ) %>%
      select(
        `Taxon (lowest level)` = Taxon,
        Phylum, Class, Family, Genus,
        `Model Covariate`, `Consensus Type`,
        `DESeq2 sex-adjusted log2FC`, `DESeq2 sex-adjusted pvalue`,
        `DESeq2 sex-adjusted padj`, `DESeq2 sex-adjusted Direction`,
        `MaAsLin2 sex-adjusted Coefficient`, `MaAsLin2 sex-adjusted pvalue`,
        `MaAsLin2 sex-adjusted q-value`, `MaAsLin2 sex-adjusted Direction`,
        DESeq2_sex_adjusted_sig, MaAsLin2_sex_adjusted_sig,
        `Methods Agreeing`, `Direction Concordant`, `Concordance Score`
      ) %>%
      arrange(desc(`Concordance Score`), `DESeq2 sex-adjusted padj`, `MaAsLin2 sex-adjusted q-value`)

    write.csv(
      sex_adjusted_consensus_table,
      file.path(sex_tables_dir, "sex_adjusted_multi_method_DA_consensus_table.csv"),
      row.names = FALSE
    )
    write.table(
      sex_adjusted_consensus_table,
      file.path(sex_tables_dir, "sex_adjusted_multi_method_DA_consensus_table.tsv"),
      sep = "\t", row.names = FALSE, quote = FALSE
    )

    cat("Sex-adjusted consensus taxa with score >= 2:",
        sum(sex_adjusted_consensus_table$`Concordance Score` >= 2, na.rm = TRUE), "\n")

    cat("Sex-adjusted analysis complete. Outputs saved in:", sex_dir, "\n")
    cat("  sex_adjusted_model_info.csv\n")
    cat("  alpha_diversity_sex_adjusted_lm.txt\n")
    cat("  permanova_bray_sex_adjusted.csv/txt\n")
    cat("  deseq2_sex_adjusted_all_results.csv\n")
    cat("  maaslin2_sex_adjusted_group_results.csv\n")
  }
}


