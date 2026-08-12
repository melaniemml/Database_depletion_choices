# =============================================================================
# METAGENOMIC-OHMCS analysis from Sadie's greenhouse work
# =============================================================================
# Goal: Evaluate how pipeline decisions affect results from the SAME metagenome
#
# Design:
#   METHOD | Host        | Database       | Question
#   -------|-------------|----------------|---------------------------
#   NPS    | Non-potato  | CBDB (targeted)| baseline targeted
#   PS     | Potato      | CBDB (targeted)| host effect in targeted DB
#   NPK    | Non-potato  | Kraken (full)  | baseline comprehensive
#   PK     | Potato      | Kraken (full)  | host effect in comprehensive DB
#
#   Treatment: Healthy | Pectobacterium | Verticillium
#   13 samples × 4 methods = 52 samples total
#   CBDB = targeted database (Pectobacterium + Verticillium only)
#   Kraken = comprehensive database (bacteria, fungi, protozoa)
# =============================================================================


# ── 0. PACKAGES ───────────────────────────────────────────────────────────────

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
for (pkg in c("phyloseq", "microbiome", "DESeq2"))
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg)
for (pkg in c("ggplot2", "vegan", "dplyr", "tidyr", "tibble",
              "patchwork", "ggpubr", "RColorBrewer"))
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)


# ── 1. LIBRARIES ──────────────────────────────────────────────────────────────

library(phyloseq)
library(ggplot2)
library(vegan)
library(dplyr)
library(tidyr)
library(tibble)
library(patchwork)
library(microbiome)
library(ggpubr)
library(RColorBrewer)
library(DESeq2)

set.seed(42)

setwd("/Users/mankanwalgoraya/Documents/OHMC")


# ── 2. LOAD FILES ─────────────────────────────────────────────────────────────

otu_NPS  <- read.csv("OTU_NPS.csv",    row.names = 1, check.names = FALSE)
otu_PS   <- read.csv("OTU_PS.csv",     row.names = 1, check.names = FALSE)
otu_PK   <- read.csv("OTU_PK.csv",     row.names = 1, check.names = FALSE)
otu_NPK  <- read.csv("OTU_NPK.csv",    row.names = 1, check.names = FALSE)

tax_NPS  <- read.csv("Taxa_NPS.csv",   row.names = 1, check.names = FALSE)
tax_PS   <- read.csv("Taxa_PS.csv",    row.names = 1, check.names = FALSE)
tax_PK   <- read.csv("Taxa_PK.csv",    row.names = 1, check.names = FALSE)
tax_NPK  <- read.csv("Taxa_NPK.csv",   row.names = 1, check.names = FALSE)

meta_NPS <- read.csv("Sample_NPS.csv", row.names = 1, check.names = FALSE)
meta_PS  <- read.csv("Sample_PS.csv",  row.names = 1, check.names = FALSE)
meta_PK  <- read.csv("Sample_PK.csv",  row.names = 1, check.names = FALSE)
meta_NPK <- read.csv("Sample_NPK.csv", row.names = 1, check.names = FALSE)


# ── 3. PREPARE EACH METHOD ────────────────────────────────────────────────────
# Problems fixed here:
# (1) OTU IDs (OTU1, OTU2) reused across methods → prefix with method name
# (2) Sample IDs identical across methods → prefix with method name
# (3) Taxa_PK and Taxa_NPK have trailing empty columns → keep only 7 ranks
# (4) "Pectobacterium " has trailing whitespace → trimws()

tax_cols <- c("Domain", "Phylum", "Class", "Order",
              "Family", "Genus", "Species")

prepare_method <- function(otu, tax, meta, prefix) {
  rownames(otu) <- paste0(prefix, "_", rownames(otu))
  rownames(tax) <- paste0(prefix, "_", rownames(tax))
  tax           <- tax[, intersect(tax_cols, colnames(tax)), drop = FALSE]
  colnames(otu) <- paste0(prefix, "_", colnames(otu))
  rownames(meta) <- paste0(prefix, "_", rownames(meta))
  meta[] <- lapply(meta, function(x) if (is.character(x)) trimws(x) else x)
  list(otu = otu, tax = tax, meta = meta)
}

d_NPS <- prepare_method(otu_NPS, tax_NPS, meta_NPS, "NPS")
d_PS  <- prepare_method(otu_PS,  tax_PS,  meta_PS,  "PS")
d_PK  <- prepare_method(otu_PK,  tax_PK,  meta_PK,  "PK")
d_NPK <- prepare_method(otu_NPK, tax_NPK, meta_NPK, "NPK")


# ── 4. MERGE INTO ONE PHYLOSEQ OBJECT ─────────────────────────────────────────

all_taxa    <- unique(c(rownames(d_NPS$otu), rownames(d_PS$otu),
                        rownames(d_PK$otu),  rownames(d_NPK$otu)))
all_samples <- c(colnames(d_NPS$otu), colnames(d_PS$otu),
                 colnames(d_PK$otu),  colnames(d_NPK$otu))

otu_merged <- matrix(0, nrow = length(all_taxa), ncol = length(all_samples),
                     dimnames = list(all_taxa, all_samples))
for (d in list(d_NPS, d_PS, d_PK, d_NPK))
  otu_merged[rownames(d$otu), colnames(d$otu)] <- as.matrix(d$otu)

tax_merged  <- do.call(rbind, list(d_NPS$tax, d_PS$tax,
                                   d_PK$tax,  d_NPK$tax))
meta_merged <- do.call(rbind, list(d_NPS$meta, d_PS$meta,
                                   d_PK$meta,  d_NPK$meta))

meta_merged$Treatment <- factor(trimws(meta_merged$Treatment),
                                levels = c("Healthy","Pectobacterium","Verticillium"))
meta_merged$Method    <- factor(meta_merged$Method,
                                levels = c("NPS","PS","NPK","PK"))
meta_merged$Host      <- factor(meta_merged$Host,
                                levels = c("Non-potato","Potato"))
meta_merged$Database  <- factor(meta_merged$Database,
                                levels = c("CBDB","Kraken Pluspf"))
meta_merged$Method_Treatment <- interaction(meta_merged$Method,
                                            meta_merged$Treatment, sep = " | ")

ps <- phyloseq(
  otu_table(as.matrix(otu_merged), taxa_are_rows = TRUE),
  tax_table(as.matrix(tax_merged)),
  sample_data(meta_merged)
)

cat("=== Combined phyloseq object ===\n"); print(ps)
cat("\nMethod x Treatment:\n")
print(table(meta_merged$Method, meta_merged$Treatment))


# ── 5. FILTER & NORMALISE ─────────────────────────────────────────────────────

ps <- prune_taxa(taxa_sums(ps) > 0, ps)
prevalence <- rowSums(otu_table(ps) > 0) / nsamples(ps)
ps <- prune_taxa(prevalence >= 0.05, ps)
cat("\nAfter filtering:", ntaxa(ps), "taxa,", nsamples(ps), "samples\n")
cat("Read depth summary:\n")
print(summary(sample_sums(ps)))

# Rarefy — note: min is very low due to NPS Healthy (biologically correct)
ps_rare <- rarefy_even_depth(ps, rngseed = 42,
                             sample.size = min(sample_sums(ps)),
                             verbose = FALSE)

# CLR transform for beta diversity (handles uneven library sizes correctly)
ps_clr <- microbiome::transform(ps, "clr")

# Relative abundance for bar plots
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))


# ── 6. SPLIT INTO DATABASE-SPECIFIC OBJECTS ───────────────────────────────────
# CBDB and Kraken answer DIFFERENT questions — do NOT compare directly

ps_CBDB   <- prune_samples(sample_data(ps)$Database == "CBDB", ps)
ps_CBDB   <- prune_taxa(taxa_sums(ps_CBDB) > 0, ps_CBDB)

ps_Kraken <- prune_samples(sample_data(ps)$Database == "Kraken Pluspf", ps)
ps_Kraken <- prune_taxa(taxa_sums(ps_Kraken) > 0, ps_Kraken)

# Per-method objects (for benchmarking — aligned sample names)
get_method <- function(ps_obj, method_name) {
  meta  <- as(sample_data(ps_obj), "data.frame")
  keep  <- meta$Method == method_name
  ps_m  <- prune_samples(keep, ps_obj)
  ps_m  <- prune_taxa(taxa_sums(ps_m) > 0, ps_m)
  sample_names(ps_m) <- sub("^[A-Z]+_", "", sample_names(ps_m))
  return(ps_m)
}

ps_NPS <- get_method(ps, "NPS")
ps_PS  <- get_method(ps, "PS")
ps_NPK <- get_method(ps, "NPK")
ps_PK  <- get_method(ps, "PK")


# ── 7. COLOUR PALETTES ────────────────────────────────────────────────────────

col_treatment <- c(Healthy        = "#2ecc71",
                   Pectobacterium = "#e67e22",
                   Verticillium   = "#e74c3c")
col_method    <- c(NPS = "#3498db", PS  = "#9b59b6",
                   NPK = "#f39c12", PK  = "#e74c3c")
col_database  <- c(CBDB           = "#2980b9",
                   "Kraken Pluspf" = "#c0392b")
col_host      <- c("Non-potato"   = "#7f8c8d",
                   Potato         = "#27ae60")


# =============================================================================
# ANALYSIS A — CLASSIFICATION RATES
# What it tells you: How much of the metagenome each pipeline classifies
# Key finding: NPS Healthy near-zero = targeted DB only sees pathogens
#              when they are present (biologically correct)
# =============================================================================
rate_df <- data.frame(
  Sample    = names(sample_sums(ps)),
  Reads     = sample_sums(ps),
  Method    = as.character(sample_data(ps)$Method),
  Treatment = as.character(sample_data(ps)$Treatment),
  Database  = as.character(sample_data(ps)$Database),
  Host      = as.character(sample_data(ps)$Host)
)
rate_df$log10_Reads <- log10(rate_df$Reads)
rate_df$Treatment <- factor(rate_df$Treatment,
                            levels = c("Healthy","Pectobacterium","Verticillium"))
# Step 1 — calculate p values manually
pval_df <- rate_df %>%
  group_by(Method) %>%
  summarise(
    p_val = kruskal.test(log10_Reads ~ Treatment)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_label = paste0("p = ", round(p_val, 3)),
    y_pos   = max(rate_df$log10_Reads, na.rm = TRUE) + 0.3
  )

# Step 2 — build plot with manual p value labels
p_A <- ggplot(rate_df, aes(x = Treatment, y = log10_Reads, fill = Method)) +
  geom_boxplot(outlier.shape = 21, alpha = 0.85) +
  geom_jitter(aes(colour = Method), width = 0.15, size = 2.5, alpha = 0.7) +
  facet_wrap(~ Method, nrow = 1,
             labeller = labeller(Method = c(
               NPS = "NPS\n(CBDB, No Potato)",
               PS  = "PS\n(CBDB, Potato)",
               NPK = "NPK\n(Kraken, No Potato)",
               PK  = "PK\n(Kraken, Potato)"))) +
  geom_text(data      = pval_df,
            aes(x = 2, y = y_pos, label = p_label),
            inherit.aes = FALSE,
            size = 5, fontface = "bold", colour = "black") +
  scale_fill_manual(values   = col_method) +
  scale_colour_manual(values = col_method) +
  labs(title    = "A. Classification Rates — Same Samples, 4 Pipelines",
      
       x = "Treatments", y = "Classified Reads (log10)") +
  theme_bw(base_size = 16) +
  theme(legend.position  = "none",
        strip.background = element_rect(fill = "#2c3e50"),
        strip.text       = element_text(colour = "white", face = "bold", size = 14),
        axis.text.x      = element_text(angle = 30, hjust = 1, size = 14),
        axis.text.y      = element_text(size = 14),
        axis.title       = element_text(size = 16, face = "bold"),
        plot.title       = element_text(face = "bold", size = 18))

ggsave("A5_classification_rates.pdf", p_A, width = 14, height = 7)
cat("Saved: A5_classification_rates.pdf\n")
# =============================================================================
# ANALYSIS B — TAXA DETECTION
# What it tells you: How many genera each pipeline finds from the same DNA
# Key finding: CBDB = 35 taxa, Kraken = thousands — completely different scope
# =============================================================================

get_genera <- function(ps_obj) unique(na.omit(as.data.frame(tax_table(ps_obj))$Genus))

taxa_NPS <- get_genera(ps_NPS)
taxa_PS  <- get_genera(ps_PS)
taxa_NPK <- get_genera(ps_NPK)
taxa_PK  <- get_genera(ps_PK)

taxa_counts <- data.frame(
  Method   = factor(c("NPS","PS","NPK","PK"), levels = c("NPS","PS","NPK","PK")),
  Database = c("CBDB","CBDB","Kraken","Kraken"),
  Host     = c("No Potato","Potato","No Potato","Potato"),
  Total    = c(length(taxa_NPS), length(taxa_PS),
               length(taxa_NPK), length(taxa_PK))
)

cat("\nTaxa detected per method:\n"); print(taxa_counts)
cat("\nGenus overlap:\n")
cat("NPS vs PS  (host, CBDB):   ", length(intersect(taxa_NPS, taxa_PS)),  "\n")
cat("NPK vs PK  (host, Kraken): ", length(intersect(taxa_NPK, taxa_PK)),  "\n")
cat("NPS vs NPK (database):     ", length(intersect(taxa_NPS, taxa_NPK)), "\n")
cat("PS  vs PK  (database):     ", length(intersect(taxa_PS,  taxa_PK)),  "\n")
cat("All 4 shared:              ", length(Reduce(intersect,
                                   list(taxa_NPS, taxa_PS,
                                        taxa_NPK, taxa_PK))), "\n")

p_B <- ggplot(taxa_counts, aes(x = Method, y = Total, fill = Database)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = scales::comma(Total)),
            vjust = -0.5, size = 4.5, fontface = "bold") +
  scale_fill_manual(values = c(CBDB = "#2980b9", Kraken = "#c0392b")) +
  scale_y_continuous(labels = scales::comma,
                     expand = expansion(mult = c(0, 0.15))) +
  labs(title    = "B. Total Genera Detected per Pipeline",
       subtitle = "Kraken detects orders of magnitude more taxa than CBDB from identical DNA",
       x = NULL, y = "Number of Genera") +
  theme_bw(base_size = 16) +
  theme(legend.position = "right",
        plot.title      = element_text(face = "bold"))

ggsave("B_taxa_detection.pdf", p_B, width = 8, height = 6)
cat("Saved: B_taxa_detection.pdf\n")

# Taxa overlap bar chart for poster
overlap_plot_df <- data.frame(
  Comparison = c("NPS vs PS\n(Host effect, CBDB)",
                 "NPK vs PK\n(Host effect, Kraken)",
                 "NPS vs NPK\n(Database effect, no potato)",
                 "PS vs PK\n(Database effect, potato)"),
  Shared     = c(length(intersect(taxa_NPS, taxa_PS)),
                 length(intersect(taxa_NPK, taxa_PK)),
                 length(intersect(taxa_NPS, taxa_NPK)),
                 length(intersect(taxa_PS,  taxa_PK))),
  Method_A   = c("NPS", "NPK", "NPS", "PS"),
  Method_B   = c("PS",  "PK",  "NPK", "PK")
)

# Use Method_A color for each bar
overlap_plot_df$fill <- col_method[overlap_plot_df$Method_A]

p_overlap <- ggplot(overlap_plot_df,
                    aes(x = reorder(Comparison, Shared),
                        y = Shared, fill = fill)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = Shared), hjust = -0.2, size = 5, fontface = "bold") +
  coord_flip() +
  scale_fill_identity(guide = "legend",
                      labels = overlap_plot_df$Comparison,
                      breaks = overlap_plot_df$fill) +
  scale_y_continuous(limits = c(0, max(overlap_plot_df$Shared) * 1.2)) +
  labs(title    = "Shared Genera Between Pipeline Pairs",
       subtitle = "Same 13 metagenome samples — only pipeline decisions differ",
       x = NULL, y = "Number of Shared Genera") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none",
        plot.title      = element_text(face = "bold"))

ggsave("B8_taxa_overlap.pdf", p_overlap, width = 10, height = 6)
cat("Saved: B8_taxa_overlap.pdf\n")


# =============================================================================
# ANALYSIS C — PROCRUSTES ANALYSIS
# What it tells you: Do same samples cluster in same relative positions?
# Key finding: r=0.908 NPS vs NPK — biological signal survives database switch
#              r=0.521 NPK vs PK  — adding potato to Kraken is most disruptive
# =============================================================================

clr_NPS <- microbiome::transform(ps_NPS, "clr")
clr_PS  <- microbiome::transform(ps_PS,  "clr")
clr_NPK <- microbiome::transform(ps_NPK, "clr")
clr_PK  <- microbiome::transform(ps_PK,  "clr")

ord_NPS <- ordinate(clr_NPS, method = "PCoA", distance = "euclidean")
ord_PS  <- ordinate(clr_PS,  method = "PCoA", distance = "euclidean")
ord_NPK <- ordinate(clr_NPK, method = "PCoA", distance = "euclidean")
ord_PK  <- ordinate(clr_PK,  method = "PCoA", distance = "euclidean")

run_procrustes <- function(ord_a, ord_b, label_a, label_b, ps_a) {
  scores_a <- ord_a$vectors[, 1:2]
  scores_b <- ord_b$vectors[, 1:2]
  shared   <- intersect(rownames(scores_a), rownames(scores_b))
  prot     <- protest(scores_a[shared, ], scores_b[shared, ],
                      permutations = 999)
  corr  <- round(sqrt(1 - prot$ss), 3)
  p_val <- prot$signif
  cat("\n", label_a, "vs", label_b,
      "| r =", corr, "| p =", p_val, "\n")

  meta <- as(sample_data(ps_a), "data.frame")
  df   <- data.frame(
    x_from   = prot$X[, 1],    y_from = prot$X[, 2],
    x_to     = prot$Yrot[, 1], y_to   = prot$Yrot[, 2],
    SampleID = shared
  )
  df <- left_join(df,
                  data.frame(SampleID  = rownames(meta),
                             Treatment = as.character(meta$Treatment)),
                  by = "SampleID")

  return(list(df = df, corr = corr, p_val = p_val,
              label_a = label_a, label_b = label_b))
}

# Run all four comparisons and collect data
proc1 <- run_procrustes(ord_NPS, ord_PS,  "NPS", "PS",  ps_NPS)
proc2 <- run_procrustes(ord_NPK, ord_PK,  "NPK", "PK",  ps_NPK)
proc3 <- run_procrustes(ord_NPS, ord_NPK, "NPS", "NPK", ps_NPS)
proc4 <- run_procrustes(ord_PS,  ord_PK,  "PS",  "PK",  ps_PS)

# Fixed axis limits — manually set same for ALL four panels
x_lim <- c(-0.4, 0.4)
y_lim <- c(-0.2, 0.3)

# Function to build plot with fixed axis limits
make_proc_plot <- function(proc_result) {
  df    <- proc_result$df
  corr  <- proc_result$corr
  p_val <- proc_result$p_val
  la    <- proc_result$label_a
  lb    <- proc_result$label_b

  ggplot(df) +
    geom_segment(aes(x = x_from, y = y_from,
                     xend = x_to, yend = y_to,
                     colour = Treatment),
                 arrow     = arrow(length = unit(0.2, "cm")),
                 linewidth = 0.7, alpha = 0.8) +
    geom_point(aes(x = x_from, y = y_from, colour = Treatment),
               size = 3) +
    geom_point(aes(x = x_to, y = y_to, colour = Treatment),
               size = 3, shape = 17) +
    scale_colour_manual(values = col_treatment) +
    # Fixed axis limits — same for all panels
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    annotate("text", x = x_lim[2], y = y_lim[2],
             label    = paste0("r = ", corr, "\np = ", p_val),
             hjust    = 1.1, vjust = 1.5,
             size     = 4.5, fontface = "bold") +
    labs(title    = paste0("Procrustes: ", la, " vs ", lb),
         subtitle = "Arrows = displacement of same sample between pipelines",
         x = "PC1", y = "PC2") +
    theme_bw(base_size = 16) +
    theme(legend.position = "right")
}

p_proc1 <- make_proc_plot(proc1)
p_proc2 <- make_proc_plot(proc2)
p_proc3 <- make_proc_plot(proc3)
p_proc4 <- make_proc_plot(proc4)

p_C <- (p_proc1 | p_proc2) / (p_proc3 | p_proc4) +
  plot_annotation(
    title    = "C. Procrustes Analysis — Same Samples, Different Pipelines",
    subtitle = "Short arrows = pipelines agree | Long arrows = pipeline changes conclusions",
    theme    = theme(plot.title    = element_text(size = 15, face = "bold"),
                     plot.subtitle = element_text(size = 11))
  )

ggsave("C2_procrustes.pdf", p_C, width = 14, height = 12)
cat("Saved: C2_procrustes.pdf\n")



###############################################################################
library(patchwork)

# Create a dummy legend plot showing method colours
legend_df <- data.frame(
  Method = factor(c("NPS", "PS", "NPK", "PK"),
                  levels = c("NPS", "PS", "NPK", "PK")),
  x = 1:4,
  y = 1
)

p_legend <- ggplot(legend_df, aes(x = Method, y = y, fill = Method)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = Method), vjust = -0.5,
            fontface = "bold", size = 6) +
  scale_fill_manual(values = col_method) +
  annotate("text", x = 1,   y = 0.5, label = "CBDB\nNo Potato",
           size = 4.5, colour = "white", fontface = "italic") +
  annotate("text", x = 2,   y = 0.5, label = "CBDB\nPotato",
           size = 4.5, colour = "white", fontface = "italic") +
  annotate("text", x = 3,   y = 0.5, label = "Kraken\nNo Potato",
           size = 4.5, colour = "white", fontface = "italic") +
  annotate("text", x = 4,   y = 0.5, label = "Kraken\nPotato",
           size = 4.5, colour = "white", fontface = "italic") +
  scale_y_continuous(limits = c(0, 1.5)) +
  labs(title = "Pipeline Colour Code") +
  theme_void(base_size = 14) +
  theme(legend.position  = "none",
        plot.title       = element_text(face = "bold", size = 14,
                                        hjust = 0.5),
        plot.background  = element_rect(fill = "#f8f9fa",
                                        colour = "#dee2e6"))

# Add colour code strip to the bottom of procrustes plot
p_C_final <- (p_proc1 | p_proc2) /
  (p_proc3 | p_proc4) /
  p_legend +
  plot_layout(heights = c(5, 5, 1.5)) +
  plot_annotation(
    title    = "C. Procrustes Analysis — Same Samples, Different Pipelines",
    subtitle = "Short arrows = pipelines agree | Long arrows = pipeline changes conclusions",
    theme    = theme(plot.title    = element_text(size = 15, face = "bold"),
                     plot.subtitle = element_text(size = 11))
  )

ggsave("C4_procrustes.pdf", p_C_final, width = 14, height = 14)
cat("Saved: C4_procrustes.pdf\n")

# =============================================================================
# ANALYSIS D — MANTEL TEST
# What it tells you: Correlation of inter-sample distances between pipelines
# Key finding: r=0.177 NPS vs NPK = least consistent (database effect)
#              r=0.744 NPS vs PS  = most consistent (host effect in CBDB)
# =============================================================================

dist_NPS <- phyloseq::distance(clr_NPS, method = "euclidean")
dist_PS  <- phyloseq::distance(clr_PS,  method = "euclidean")
dist_NPK <- phyloseq::distance(clr_NPK, method = "euclidean")
dist_PK  <- phyloseq::distance(clr_PK,  method = "euclidean")

run_mantel <- function(d1, d2, label) {
  m <- mantel(d1, d2, method = "pearson", permutations = 999)
  cat(label, "| r =", round(m$statistic, 3), "| p =", m$signif, "\n")
  data.frame(Comparison  = label,
             Mantel_r    = round(m$statistic, 3),
             p_value     = m$signif,
             Significant = m$signif < 0.05)
}

cat("\n=== MANTEL TEST RESULTS ===\n")
mantel_results <- bind_rows(
  run_mantel(dist_NPS, dist_PS,  "NPS vs PS  (Host effect, CBDB)"),
  run_mantel(dist_NPK, dist_PK,  "NPK vs PK  (Host effect, Kraken)"),
  run_mantel(dist_NPS, dist_NPK, "NPS vs NPK (Database effect, no potato)"),
  run_mantel(dist_PS,  dist_PK,  "PS  vs PK  (Database effect, potato)")
)
write.csv(mantel_results, "D_mantel_results.csv", row.names = FALSE)

p_D <- ggplot(mantel_results,
              aes(x = reorder(Comparison, Mantel_r),
                  y = Mantel_r, fill = Mantel_r)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = paste0("r=", Mantel_r,
                               ifelse(Significant, "*", ""))),
            hjust = -0.1, size = 4.5) +
  geom_hline(yintercept = 0.7, linetype = "dashed", colour = "grey40") +
  annotate("text", x = 0.6, y = 0.72,
           label = "Strong agreement threshold",
           size = 3.5, colour = "grey40", hjust = 0) +
  coord_flip() +
  scale_fill_gradient(low = "#e74c3c", high = "#2ecc71",
                      limits = c(0, 1), name = "Mantel r") +
  scale_y_continuous(limits = c(0, 1.15)) +
  labs(title    = "D. Mantel Test — Inter-sample Distance Correlation",
       subtitle = "r = 1: pipelines fully agree | r = 0: pipelines fully disagree",
       x = NULL, y = "Mantel r (Pearson)") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none",
        plot.title      = element_text(face = "bold"))

ggsave("D_mantel_test.pdf", p_D, width = 11, height = 6)
cat("Saved: D_mantel_test.pdf\n")


# =============================================================================
# ANALYSIS E — DESEQ2 AGREEMENT
# What it tells you: Do pipelines agree on which taxa are disease-associated?
# Key finding: Very few taxa are significant across all pipelines
#              Only those significant in 3-4 pipelines are trustworthy
# =============================================================================

run_deseq <- function(ps_obj, numerator, denominator = "Healthy") {
  meta   <- as(sample_data(ps_obj), "data.frame")
  keep   <- meta$Treatment %in% c(numerator, denominator)
  ps_sub <- prune_samples(keep, ps_obj)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

  if (nsamples(ps_sub) < 4) return(NULL)

  sample_data(ps_sub)$Treatment <- factor(
    as.character(sample_data(ps_sub)$Treatment),
    levels = c(denominator, numerator))

  dds <- phyloseq_to_deseq2(ps_sub, ~ Treatment)
  suppressMessages(
    dds <- DESeq(dds, test = "Wald", sfType = "poscounts",
                 fitType = "parametric", quiet = TRUE)
  )
  res <- results(dds, contrast = c("Treatment", numerator, denominator),
                 alpha = 0.05)

  res_df <- as.data.frame(res) %>%
    rownames_to_column("OTU") %>%
    filter(!is.na(padj)) %>%
    mutate(
      Significant = padj < 0.05,
      Direction   = case_when(
        padj < 0.05 & log2FoldChange > 0 ~ paste0("Up in ", numerator),
        padj < 0.05 & log2FoldChange < 0 ~ paste0("Up in ", denominator),
        TRUE ~ "Not significant"
      ),
      Comparison  = paste(numerator, "vs", denominator)
    )

  tax_df <- as.data.frame(tax_table(ps_sub)) %>% rownames_to_column("OTU")
  left_join(res_df, tax_df, by = "OTU")
}

ps_list <- list(NPS = ps_NPS, PS = ps_PS, NPK = ps_NPK, PK = ps_PK)

comparisons_deseq <- list(
  c("Verticillium",   "Healthy"),
  c("Pectobacterium", "Healthy"),
  c("Verticillium",   "Pectobacterium")
)

all_deseq <- bind_rows(lapply(names(ps_list), function(m) {
  bind_rows(lapply(comparisons_deseq, function(comp) {
    res <- run_deseq(ps_list[[m]], comp[1], comp[2])
    if (!is.null(res)) res$Method <- m
    res
  }))
}))

write.csv(all_deseq %>% filter(Significant),
          "E_deseq2_significant.csv", row.names = FALSE)

# Agreement heatmap
if (any(all_deseq$Significant, na.rm = TRUE)) {
  sig_df <- all_deseq %>%
    filter(Significant) %>%
    mutate(Genus = ifelse(is.na(Genus) | Genus == "", "Unknown", Genus))

  p_E <- ggplot(sig_df, aes(x = Method, y = Genus, fill = Direction)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    facet_wrap(~ Comparison, scales = "free_y") +
    scale_fill_manual(values = c("#e74c3c", "#2ecc71", "#bdc3c7")) +
    labs(title    = "E. DESeq2 Agreement Across Pipelines",
         subtitle = "Coloured = significant (padj < 0.05) | White = not significant",
         x = "Pipeline", y = "Genus", fill = "Direction") +
    theme_bw(base_size = 16) +
    theme(axis.text.y      = element_text(face = "italic", size = 8),
          strip.background = element_rect(fill = "#2c3e50"),
          strip.text       = element_text(colour = "white", face = "bold", size = 14),
          legend.position  = "bottom")

  ggsave("E_deseq2_agreement.pdf", p_E, width = 14, height = 10)
  cat("Saved: E_deseq2_agreement.pdf\n")
}


# =============================================================================
# ANALYSIS F — REPRODUCIBILITY SCORE
# What it tells you: Combined score of how much pipeline decisions change results
# Key finding: Host decisions safer than database decisions
# =============================================================================

reproducibility <- data.frame(
  Comparison     = c("NPS vs PS", "NPK vs PK",
                     "NPS vs NPK", "PS vs PK"),
  Decision       = c("Host (CBDB)", "Host (Kraken)",
                     "Database (no potato)", "Database (potato)"),
  Shared_Genera  = c(length(intersect(taxa_NPS, taxa_PS)),
                     length(intersect(taxa_NPK, taxa_PK)),
                     length(intersect(taxa_NPS, taxa_NPK)),
                     length(intersect(taxa_PS,  taxa_PK))),
  Procrustes_r   = c(0.869, 0.521, 0.908, 0.577),
  Mantel_r       = mantel_results$Mantel_r
) %>%
  mutate(Score = (scale(Shared_Genera)[,1] +
                  scale(Procrustes_r)[,1] +
                  scale(Mantel_r)[,1]) / 3)

print(reproducibility)
write.csv(reproducibility, "F_reproducibility_scores.csv", row.names = FALSE)

p_F <- ggplot(reproducibility,
              aes(x = reorder(Comparison, Score),
                  y = Score, fill = Comparison)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.8) +
  geom_text(aes(label = round(Score, 2),
                vjust = ifelse(Score > 0, -0.5, 1.3)),
            size = 5, fontface = "bold") +
  scale_fill_manual(values = c(
    "NPS vs PS"  = col_method[["NPS"]],
    "NPK vs PK"  = col_method[["NPK"]],
    "NPS vs NPK" = col_method[["NPS"]],
    "PS vs PK"   = col_method[["PS"]]
  )) +
  coord_flip() +
  labs(title    = "F. Pipeline Reproducibility Score",
       subtitle = "Positive = pipelines agree | Negative = pipelines disagree",
       x = NULL, y = "Reproducibility Score", fill = "Comparison") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none",
        plot.title      = element_text(face = "bold"))

ggsave("F_reproducibility.pdf", p_F, width = 10, height = 6)
cat("Saved: F_reproducibility.pdf\n")


# =============================================================================
# ANALYSIS G — EXPERIMENTAL DESIGN FIGURE (for poster)
# =============================================================================

design_df <- data.frame(
  x     = c(1, 2, 1, 2),
  y     = c(2, 2, 1, 1),
  label = c("NPS\nCBDB | No Potato\n(Targeted, No Host)",
            "PS\nCBDB | Potato\n(Targeted, With Host)",
            "NPK\nKraken | No Potato\n(Comprehensive, No Host)",
            "PK\nKraken | Potato\n(Comprehensive, With Host)"),
  Method = c("NPS", "PS", "NPK", "PK")
)
design_df$fill <- col_method[design_df$Method]

p_G <- ggplot(design_df, aes(x = x, y = y, fill = fill, label = label)) +
  geom_tile(colour = "white", linewidth = 2, width = 0.9, height = 0.9) +
  geom_text(size = 4.5, fontface = "bold", colour = "white") +
  scale_fill_identity() +
  scale_x_continuous(breaks = c(1, 2),
                     labels = c("No Potato\nin Database",
                                "Potato\nin Database")) +
  scale_y_continuous(breaks = c(1, 2),
                     labels = c("Kraken\n(Comprehensive)",
                                "CBDB\n(Targeted)")) +
  labs(title    = "Experimental Design",
       subtitle = "Same 13 metagenome samples classified through 4 pipelines",
       x = "Host Inclusion Decision", y = "Database Decision") +
  theme_bw(base_size = 16) +
  theme(panel.grid = element_blank(),
        axis.text  = element_text(face = "bold", size = 12),
        plot.title = element_text(face = "bold"))

ggsave("G_experimental_design.pdf", p_G, width = 7, height = 6)
cat("Saved: G_experimental_design.pdf\n")


# =============================================================================
# ANALYSIS H — ALPHA DIVERSITY (Kraken only — CBDB too few taxa)
# What it tells you: Does disease change microbial diversity?
# Note: Only meaningful for Kraken — CBDB detects only 2 pathogens
# =============================================================================

ps_Kraken_rare <- rarefy_even_depth(ps_Kraken, rngseed = 42,
                                    sample.size = min(sample_sums(ps_Kraken)),
                                    verbose = FALSE)

alpha_K <- estimate_richness(ps_Kraken_rare,
                             measures = c("Observed","Shannon","Simpson")) %>%
  rownames_to_column("Sample") %>%
  left_join(rownames_to_column(
    as(sample_data(ps_Kraken_rare), "data.frame"), "Sample"),
    by = "Sample") %>%
  pivot_longer(cols      = c("Observed","Shannon","Simpson"),
               names_to  = "Metric",
               values_to = "Value")

p_H <- ggplot(alpha_K, aes(x = Treatment, y = Value, fill = Treatment)) +
  geom_boxplot(outlier.shape = 21, alpha = 0.85) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.6) +
  facet_grid(Metric ~ Host, scales = "free_y",
             labeller = labeller(
               Host = c("Non-potato" = "NPK (No Potato)",
                        "Potato"     = "PK  (Potato)"))) +
  scale_fill_manual(values = col_treatment) +
  stat_compare_means(comparisons = list(c("Healthy","Verticillium"),
                                        c("Healthy","Pectobacterium"),
                                        c("Verticillium","Pectobacterium")),
                     method = "wilcox.test", label = "p.signif") +
  labs(title    = "B. Alpha Diversity — Kraken Only",
       subtitle = "Does plant disease change overall microbial diversity?",
       x = "Treatment", y = "Diversity Value") +
  theme_bw(base_size = 16) +
  theme(legend.position  = "none",
        strip.background = element_rect(fill = "#2c3e50"),
        strip.text       = element_text(colour = "white", face = "bold", size = 14),
        axis.text.x      = element_text(angle = 30, hjust = 1, size = 14),
        axis.text.y      = element_text(size = 14),
        axis.title       = element_text(size = 16, face = "bold"))

ggsave("H_alpha_diversity_kraken.pdf", p_H, width = 12, height = 10)
cat("Saved: H_alpha_diversity_kraken.pdf\n")


# =============================================================================
# ANALYSIS I — PCOA WITHIN EACH DATABASE (separate, not combined)
# What it tells you: Do samples separate by treatment within each database?
# =============================================================================

ps_CBDB_clr   <- microbiome::transform(ps_CBDB,   "clr")
ps_Kraken_clr <- microbiome::transform(ps_Kraken, "clr")

ord_CBDB   <- ordinate(ps_CBDB_clr,   method = "PCoA", distance = "euclidean")
ord_Kraken <- ordinate(ps_Kraken_clr, method = "PCoA", distance = "euclidean")

p_pcoa_CBDB <- plot_ordination(ps_CBDB_clr, ord_CBDB,
                               color = "Treatment", shape = "Host") +
  stat_ellipse(aes(colour = Treatment), level = 0.95, type = "t") +
  scale_colour_manual(values = col_treatment) +
  scale_shape_manual(values = c("Non-potato" = 17, "Potato" = 16)) +
  labs(title    = "PCoA — CBDB (Targeted Database)",
       subtitle = "NPS vs PS | Does host inclusion matter?") +
  theme_bw(base_size = 16)

p_pcoa_Kraken <- plot_ordination(ps_Kraken_clr, ord_Kraken,
                                 color = "Treatment", shape = "Host") +
  stat_ellipse(aes(colour = Treatment), level = 0.95, type = "t") +
  scale_colour_manual(values = col_treatment) +
  scale_shape_manual(values = c("Non-potato" = 17, "Potato" = 16)) +
  labs(title    = "PCoA — Kraken (Comprehensive Database)",
       subtitle = "NPK vs PK | Does host inclusion matter?") +
  theme_bw(base_size = 16)

p_I <- (p_pcoa_CBDB | p_pcoa_Kraken) +
  plot_annotation(
    title    = "I. Beta Diversity Within Each Database",
    subtitle = "Treatment separation within CBDB vs Kraken independently",
    theme    = theme(plot.title = element_text(size = 15, face = "bold"))
  )

ggsave("I_pcoa_by_database.pdf", p_I, width = 14, height = 6)
cat("Saved: I_pcoa_by_database.pdf\n")


# ── SAVE SESSION ──────────────────────────────────────────────────────────────

save(ps, ps_CBDB, ps_Kraken, ps_NPS, ps_PS, ps_NPK, ps_PK,
     ps_clr, ps_rel, ps_rare,
     all_deseq, mantel_results, reproducibility,
     file = "phyloseq_session.RData")

cat("\n=============================================\n")
cat("ALL ANALYSES COMPLETE\n")
cat("=============================================\n")
cat("Saved files:\n")
cat("  A_classification_rates.pdf\n")
cat("  B_taxa_detection.pdf\n")
cat("  B_taxa_overlap.pdf\n")
cat("  C_procrustes.pdf\n")
cat("  D_mantel_test.pdf + D_mantel_results.csv\n")
cat("  E_deseq2_agreement.pdf + E_deseq2_significant.csv\n")
cat("  F_reproducibility.pdf + F_reproducibility_scores.csv\n")
cat("  G_experimental_design.pdf\n")
cat("  H_alpha_diversity_kraken.pdf\n")
cat("  I_pcoa_by_database.pdf\n")
cat("  phyloseq_session.RData\n")
cat("=============================================\n")
