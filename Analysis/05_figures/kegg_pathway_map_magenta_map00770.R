# =============================================================================
# Standalone KEGG pathway-MAP renderer for the ERYNE *magenta* module, map00770
# only (Pantothenate and CoA biosynthesis).
#
# Why a separate script: kegg_pathway_maps.R only draws pathways listed in each
# module's *_KEGG_significant.csv. magenta's significant table is empty
# (map00770 has raw p = 0.007 but p.adjust = 0.149, so it drops out after FDR),
# so the main loop skips magenta entirely. This script reuses the exact same
# pathview configuration but pulls map00770 from magenta_KEGG_full.csv and draws
# it with the three standard coloring schemes.
#
#   timecourse_sequential/<ISOLATE>/  multi-state sequential log2FC (4h..96h)
#   q5_vs_e1/                         single-state Overall Q5-vs-E1 log2FC
#   module_membership/                flat highlight of magenta genes
#
# Output: WGCNA/eryne/KEGG_analysis/magenta/pathway_maps/<scheme>/
#
# Run from the WGCNA directory (or anywhere; it setwd()s itself):
#   Rscript scripts/kegg_pathway_map_magenta_map00770.R
# =============================================================================

rm(list = ls())

suppressMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(pathview)
})

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis/WGCNA"))

species_dir  <- "eryne"
kegg_species <- "ko"
module_name  <- "magenta"
target_pid   <- "map00770"

SEQ_STEPS <- c("4h_vs_2h", "8h_vs_4h", "12h_vs_8h", "24h_vs_12h",
               "48h_vs_24h", "72h_vs_48h", "96h_vs_72h")
isolates  <- c("E1", "Q5")

base_dir  <- file.path(species_dir, "KEGG_analysis")
cache_dir <- normalizePath(file.path(base_dir, ".kegg_cache"), mustWork = FALSE)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

deseq_root <- normalizePath(file.path("..", "DeSeq2", species_dir, "results"), mustWork = FALSE)

# --- gene_id -> KO mapper (identical to kegg_pathway_maps.R) ------------------
build_id_mapper <- function() {
  ep <- file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "ncbi_re_annotataion/eggnogger_annot/MM_tfoongkl.emapper.annotations.xlsx")
  emap <- read_excel(ep, skip = 2)
  emap <- emap[!grepl("^#", emap$query), ]
  emap$gene_id <- sub("A?_mrna$", "", emap$query)
  map_df <- emap %>%
    select(gene = gene_id, KEGG_ko) %>%
    filter(!is.na(KEGG_ko), KEGG_ko != "-") %>%
    separate_rows(KEGG_ko, sep = ",") %>%
    mutate(kegg = sub("^ko:", "", trimws(KEGG_ko))) %>%
    filter(grepl("^K[0-9]{5}$", kegg)) %>%
    distinct(gene, kegg)
  map_df <- map_df[!is.na(map_df$kegg) & nzchar(map_df$kegg), , drop = FALSE]
  cat(sprintf("  ID map: %d gene->KO pairs (%d genes, %d KOs)\n",
              nrow(map_df), length(unique(map_df$gene)), length(unique(map_df$kegg))))
  function(x) {
    df <- data.frame(gene = names(x), val = as.numeric(x), stringsAsFactors = FALSE)
    j <- merge(df, map_df, by = "gene")
    j <- j[!is.na(j$val), , drop = FALSE]
    if (!nrow(j)) return(numeric(0))
    agg <- aggregate(val ~ kegg, data = j, FUN = function(v) mean(v, na.rm = TRUE))
    setNames(agg$val, agg$kegg)
  }
}

read_lfc <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- read.csv(path, row.names = 1, stringsAsFactors = FALSE)
  setNames(d$log2FoldChange, rownames(d))
}

render_one <- function(pid, gene.data, out_dir, multi.state, discrete = FALSE,
                       limit_val = 2) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_dir <- normalizePath(out_dir)
  num_id  <- sub("^(vvi|ko|map)", "", pid)
  old <- getwd(); on.exit(setwd(old), add = TRUE)
  setwd(out_dir)
  tryCatch({
    suppressMessages(pathview(
      gene.data   = gene.data,
      pathway.id  = num_id,
      species     = kegg_species,
      gene.idtype = "KEGG",
      kegg.dir    = cache_dir,
      kegg.native = TRUE,
      multi.state = multi.state,
      same.layer  = FALSE,
      discrete    = list(gene.data = discrete),
      limit       = list(gene = limit_val, cpd = 1),
      bins        = list(gene = 10, cpd = 10),
      low  = list(gene = "#2166AC", cpd = "blue"),
      mid  = list(gene = "#F7F7F7", cpd = "gray"),
      high = list(gene = "#B2182B", cpd = "yellow"),
      na.col = "#E0E0E0"))
    TRUE
  }, error = function(e) { message("    [skip ", pid, "] ", conditionMessage(e)); FALSE })
}

# --- confirm map00770 is present in magenta's full ORA table -----------------
full_path <- file.path(base_dir, module_name, paste0(module_name, "_KEGG_full.csv"))
full <- read.csv(full_path, stringsAsFactors = FALSE)
hit  <- full[full$ID == target_pid, , drop = FALSE]
if (!nrow(hit)) stop(target_pid, " not found in ", full_path)
cat(sprintf("[%s] %s: %s (p=%.4g, p.adjust=%.4g, genes: %s)\n",
            module_name, target_pid, hit$Description[1],
            hit$pvalue[1], hit$p.adjust[1], hit$geneID[1]))

to_kegg  <- build_id_mapper()
gene_key <- read.csv(file.path(species_dir, "Data", "gene_module_key_eryne.csv"),
                     stringsAsFactors = FALSE)

pm_dir <- file.path(base_dir, module_name, "pathway_maps")

# Scheme 2 data: Q5 vs E1
q5e1      <- read_lfc(file.path(deseq_root, "Between_Isolates", "Overall_Q5_vs_E1.csv"))
q5e1_kegg <- if (!is.null(q5e1)) to_kegg(q5e1) else numeric(0)

# Scheme 3 data: module membership
mod_genes <- gene_key$gene[gene_key$ME_color == module_name]
memb_kegg <- to_kegg(setNames(rep(1, length(mod_genes)), mod_genes))

# Scheme 1 data: per-isolate sequential time-course matrices (gene x 7 -> KO x 7)
tc_kegg <- list()
for (iso in isolates) {
  cols <- lapply(SEQ_STEPS, function(s)
    read_lfc(file.path(deseq_root, paste0(iso, "_TimeCourse"),
                       paste0(iso, "_", s, ".csv"))))
  names(cols) <- SEQ_STEPS
  cols <- cols[!vapply(cols, is.null, logical(1))]
  if (!length(cols)) { message("  no time-course files for isolate ", iso); next }
  genes <- unique(unlist(lapply(cols, names)))
  m <- matrix(NA_real_, nrow = length(genes), ncol = length(cols),
              dimnames = list(genes, names(cols)))
  for (cn in names(cols)) m[names(cols[[cn]]), cn] <- cols[[cn]]
  kids <- unique(unlist(lapply(seq_len(ncol(m)),
            function(j) names(to_kegg(setNames(m[, j], rownames(m)))))))
  km <- matrix(NA_real_, nrow = length(kids), ncol = ncol(m),
               dimnames = list(kids, colnames(m)))
  for (j in seq_len(ncol(m))) {
    v <- to_kegg(setNames(m[, j], rownames(m)))
    km[names(v), j] <- v
  }
  tc_kegg[[iso]] <- km
}

# --- render map00770 in all three schemes ------------------------------------
for (iso in names(tc_kegg)) {
  cat("  - timecourse_sequential /", iso, "\n")
  render_one(target_pid, tc_kegg[[iso]],
             file.path(pm_dir, "timecourse_sequential", iso),
             multi.state = TRUE, limit_val = 2)
}
if (length(q5e1_kegg)) {
  cat("  - q5_vs_e1\n")
  render_one(target_pid, q5e1_kegg, file.path(pm_dir, "q5_vs_e1"),
             multi.state = FALSE, limit_val = 2)
}
if (length(memb_kegg)) {
  cat("  - module_membership\n")
  render_one(target_pid, memb_kegg, file.path(pm_dir, "module_membership"),
             multi.state = FALSE, discrete = TRUE, limit_val = 1)
}

cat(sprintf("\nDone. %s maps under %s/pathway_maps/<scheme>/\n", target_pid, pm_dir))
