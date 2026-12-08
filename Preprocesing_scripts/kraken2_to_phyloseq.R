
## ---- 0. Packages -----------------------------------------------------

if (!requireNamespace("phyloseq", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("phyloseq")
}
library(phyloseq)
library(dplyr)
library(stringr)
library(tibble)


## ---- 1. FILE LAYOUT -------------------

# Define your two factors
depletion_levels <- c("nondepleted", "depleted")
database_levels  <- c("targeted", "standard", "comprehensive")

# Root Kraken2 output directory for this project
kraken_root <- "~/Kraken_out"


combo_dirs <- tibble::tribble(
  ~depletion,     ~database,        ~dir,
  "depleted",     "comprehensive",  file.path(kraken_root, "Kraken_big"),
  "nondepleted",  "comprehensive",  file.path(kraken_root, "Kraken_big_potato"),
  "depleted",     "standard",       file.path(kraken_root, "Kraken_st"),
  "nondepleted",  "standard",       file.path(kraken_root, "Kraken_st_potato"),
  "depleted",     "targeted",       file.path(kraken_root, "Kraken_target"),
  "nondepleted",  "targeted",       file.path(kraken_root, "Kraken_target_potato")
)

# Suffixes to strip from filenames to recover a clean, consistent sample ID
# (e.g. "KH1_nonpotato.report" / "KH1_no_pot.report" / "KH1.report" all -> "KH1")
sample_id_suffix_regex <- "(_nonpotato|_no_pot)?\\.report$"

get_report_files <- function(depletion, database) {
  row <- combo_dirs[combo_dirs$depletion == depletion &
                       combo_dirs$database == database, ]
  if (nrow(row) == 0) stop(sprintf("No directory configured for %s / %s", depletion, database))

  files <- list.files(row$dir, pattern = "\\.report$", full.names = TRUE)
  sample_ids <- sub(sample_id_suffix_regex, "", basename(files))
  setNames(files, sample_ids)
}

sample_metadata <- tibble::tribble(
  ~sample, ~Treatment,
  "KH1",   "Healthy",
  "KH2",   "Healthy",
  "KH3",   "Healthy",
  "KH4",   "Pectobacterium",
  "KP1",   "Pectobacterium",
  "KP2",   "Pectobacterium",
  "KP3",   "Pectobacterium",
  "KP4",   "Pectobacterium",
  "KP5",   "Pectobacterium",
  "KV1",   "Verticillium",
  "KV2",   "Verticillium",
  "KV4",   "Verticillium",
  "KV5",   "Verticillium"
)

# Taxonomic rank at which to collapse OTUs.
# Kraken2 rank codes: U R D K P C O F G S (S1/S2... = strain-level)
target_rank <- "S"   # "S" = species; use "G" for genus, etc.

## ---- 2. Parsing functions ---------------------------------------------

parse_kraken_report <- function(file) {
  message("  reading ", basename(file), " ...")
  if (requireNamespace("data.table", quietly = TRUE)) {
    kr <- as.data.frame(data.table::fread(file, header = FALSE, sep = "\t",
                                           quote = "", data.table = FALSE))
  } else {
    kr <- read.delim(file, header = FALSE, sep = "\t", quote = "",
                      stringsAsFactors = FALSE)
  }
  colnames(kr) <- c("pct", "reads_clade", "reads_direct", "rank_code", "taxid", "name_raw")

  kr$name  <- trimws(kr$name_raw)
  kr$major_rank <- str_extract(kr$rank_code, "^[A-Z]")

  major_order <- c(D = "Domain", K = "Kingdom", P = "Phylum", C = "Class",
                    O = "Order", F = "Family", G = "Genus", S = "Species")
  rank_letters <- names(major_order)

  n <- nrow(kr)
  current <- setNames(rep(NA_character_, length(rank_letters)), rank_letters)
  lineage_mat <- matrix(NA_character_, nrow = n, ncol = length(rank_letters),
                         dimnames = list(NULL, rank_letters))

  for (i in seq_len(n)) {
    rk <- kr$major_rank[i]
    if (!is.na(rk) && rk %in% rank_letters) {
      idx <- match(rk, rank_letters)
      current[idx] <- kr$name[i]
      if (idx < length(rank_letters)) current[(idx + 1):length(rank_letters)] <- NA_character_
    }
    lineage_mat[i, ] <- current
  }
  colnames(lineage_mat) <- unname(major_order[rank_letters])
  kr <- cbind(kr, lineage_mat, stringsAsFactors = FALSE)
  message("    -> ", n, " rows parsed")
  kr
}

get_classification_totals <- function(kr) {
  unclassified <- kr$reads_clade[kr$rank_code == "U"]
  classified   <- kr$reads_clade[kr$rank_code == "R"]
  tibble(
    Unclassified    = if (length(unclassified)) unclassified[1] else NA_real_,
    ClassifiedReads = if (length(classified))   classified[1]   else NA_real_
  )
}


summarize_at_rank <- function(kr, rank = "S") {
  sub <- kr[kr$major_rank == rank & kr$reads_direct > 0, ]
  if (nrow(sub) == 0) {
    return(list(counts = tibble(taxid = character(), count = numeric()),
                tax    = tibble()))
  }
  counts <- tibble(taxid = as.character(sub$taxid), count = sub$reads_direct)
  tax <- sub %>%
    transmute(taxid = as.character(taxid),
              Domain, Kingdom, Phylum, Class, Order, Family, Genus, Species = name)
  list(counts = counts, tax = tax)
}

## ---- 3. Build phyloseq object for one combination ----------------------

build_phyloseq_for_combo <- function(depletion, database, rank = target_rank,
                                      metadata = sample_metadata) {

  message("=== ", depletion, " / ", database, " ===")
  files <- get_report_files(depletion, database)
  if (length(files) == 0) {
    warning(sprintf("No report files found for %s / %s", depletion, database))
    return(NULL)
  }
  message(length(files), " sample report(s) found: ", paste(names(files), collapse = ", "))

  per_sample <- lapply(names(files), function(s) {
    message(" sample: ", s)
    kr <- parse_kraken_report(files[[s]])
    c(summarize_at_rank(kr, rank = rank),
      list(totals = get_classification_totals(kr)))
  })
  names(per_sample) <- names(files)

  # Combine OTU counts across samples into a wide taxid x sample matrix
  count_list <- lapply(names(per_sample), function(s) {
    per_sample[[s]]$counts %>% rename(!!s := count)
  })
  otu_wide <- Reduce(function(a, b) full_join(a, b, by = "taxid"), count_list)
  otu_wide[is.na(otu_wide)] <- 0
  otu_mat <- as.matrix(column_to_rownames(otu_wide, "taxid"))
  storage.mode(otu_mat) <- "numeric"

  # Combine taxonomy tables (dedup by taxid)
  tax_all <- bind_rows(lapply(per_sample, `[[`, "tax")) %>%
    distinct(taxid, .keep_all = TRUE) %>%
    column_to_rownames("taxid") %>%
    as.matrix()
  tax_all <- tax_all[rownames(otu_mat), , drop = FALSE]

  unique_names <- paste(names(files), depletion, database, sep = "__")
  otu_mat_named <- otu_mat
  colnames(otu_mat_named) <- unique_names

  OTU <- otu_table(otu_mat_named, taxa_are_rows = TRUE)
  TAX <- tax_table(tax_all)
  ps <- phyloseq(OTU, TAX)

  # Attach sample metadata, plus the two design factors, plus
  # each sample's whole-report classification totals 
  totals_df <- bind_rows(lapply(per_sample, `[[`, "totals")) %>%
    mutate(sample = names(files), .before = 1)

  design_df <- tibble(sample = names(files),          # original sample ID
                       unique_sample = unique_names,   # combination-unique ID
                       host_depletion = depletion,
                       database = database) %>%
    left_join(totals_df, by = "sample")
  if (!is.null(metadata)) {
    design_df <- left_join(design_df, metadata, by = "sample")
  }
  design_df <- as.data.frame(design_df)
  rownames(design_df) <- design_df$unique_sample
  sample_data(ps) <- sample_data(design_df)

  ps
}

## ---- 4. Loop over all combinations -------------------------------------

combos <- expand.grid(depletion = depletion_levels,
                       database = database_levels,
                       stringsAsFactors = FALSE)

phyloseq_list <- setNames(
  lapply(seq_len(nrow(combos)), function(i) {
    build_phyloseq_for_combo(combos$depletion[i], combos$database[i])
  }),
  paste(combos$depletion, combos$database, sep = "__")
)

# Drop any NULL entries (combinations with no files found)
phyloseq_list <- Filter(Negate(is.null), phyloseq_list)


for (nm in names(phyloseq_list)) {
  cat(nm, ": ", ntaxa(phyloseq_list[[nm]]), "taxa x",
      nsamples(phyloseq_list[[nm]]), "samples\n")
}


## Save results
saveRDS(phyloseq_list, "merged_ps_MetaG_opinion.rds")
