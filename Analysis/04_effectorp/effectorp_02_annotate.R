# ============================================================================
# STEP 2.2 — Annotate effectors, map onto WGCNA modules, write organised output
# ============================================================================
# Reads the raw SignalP6 + EffectorP3 output, maps proteins -> HI914 genes (via the NCBI
# GFF), attaches WGCNA module + isolate (Q5 vs E1) DE, and writes a clean, organised set
# of result files. Run from Analysis/ after effectorp_01_predict.sh.
#
# OUTPUT LAYOUT (EffectorP/results/):
#   FINAL (the tables that matter):
#     effectors_in_modules.csv      <- KEY: effector genes that fall in a WGCNA module
#     all_effectors.csv             <- every predicted effector + SignalP details + module
#     module_effector_summary.csv   <- per-module effector counts + enrichment (Fisher)
#     effectors_Q5_vs_E1_DE.csv     <- effectors significantly DE between isolates
#     effectors_by_module/<m>_effectors.csv   <- one file per module with effectors
#   intermediate/  (full/redundant working tables, kept for traceability)
#     gene_level_annotation.csv     <- ALL module genes flagged secreted/effector
#     protein_level_annotation.csv  <- ALL mapped proteins, every column
#   raw_tool_output/  (untouched SignalP/EffectorP output)   figures/  (heatmaps)
#
# Input column formats (SignalP-6.0h / EffectorP-3.0): both keep the FULL FASTA header as
# the ID -> key on the first token (KAI accession). SignalP cols: 2=SP/OTHER, 4=SP prob,
# 5=cleavage site. EffectorP: last col = prediction label.

rm(list = ls())
suppressMessages(library(tidyverse))
setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis"))

gff_file <- "../genome/EnFrame/genomici_nvbi_my_funct_annot.gff.txt"
raw      <- "EffectorP/results/raw_tool_output"
sp_file  <- file.path(raw, "signalp6/prediction_results.txt")
ep_file  <- file.path(raw, "effectorp/effectorp_results.txt")
key_file <- "WGCNA/eryne/Data/gene_module_key_eryne.csv"
de_file  <- "DeSeq2/eryne/results/Between_Isolates/Overall_Q5_vs_E1.csv"  # optional

out       <- "EffectorP/results"
dir_inter <- file.path(out, "intermediate")
dir_mod   <- file.path(out, "effectors_by_module")
for (d in c(dir_inter, dir_mod)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

## 1. protein_id -> gene_id + product, from the NCBI GFF CDS attributes ------------
gff <- read_tsv(gff_file, comment = "#", col_names = FALSE, show_col_types = FALSE,
                col_types = cols(.default = "c"))
cds <- gff %>% filter(.data[["X3"]] == "CDS")
p2g <- tibble(
  protein_id = sub(".*protein_id=([^;]+).*", "\\1", cds$X9),
  gene_id    = sub(".*locus_tag=([^;]+).*",  "\\1", cds$X9),
  product    = ifelse(grepl("product=", cds$X9),
                      sub(".*product=([^;]+).*", "\\1", cds$X9), NA_character_)
) %>% filter(grepl("^KAI", protein_id), grepl("^HI914_", gene_id)) %>%
  distinct(protein_id, .keep_all = TRUE)

## 2. SignalP secretion calls (+ SP probability + cleavage site) -------------------
sp <- read_tsv(sp_file, comment = "#", col_names = FALSE, show_col_types = FALSE)
sp_calls <- tibble(
  protein_id     = sub(" .*$", "", sp[[1]]),
  secreted       = grepl("^SP", sp[[2]]),
  sp_probability = round(suppressWarnings(as.numeric(sp[[4]])), 4),
  cleavage_site  = ifelse(grepl("^SP", sp[[2]]), sub("^CS pos: ", "", sp[[5]]), NA_character_))

## 3. EffectorP calls (label = last column) ----------------------------------------
ep <- read_tsv(ep_file, comment = "#", col_names = FALSE, show_col_types = FALSE)
ep_pred  <- ep[[ncol(ep)]]
ep_calls <- tibble(
  protein_id    = sub(" .*$", "", ep[[1]]),
  effector      = grepl("effector", ep_pred, ignore.case = TRUE) &
                  !grepl("non-effector", ep_pred, ignore.case = TRUE),
  effector_type = ifelse(grepl("non-effector", ep_pred, ignore.case = TRUE),
                         NA_character_, ep_pred))

## 4. WGCNA module key + (optional) isolate Q5-vs-E1 DE ----------------------------
key <- read.csv(key_file) %>% transmute(gene_id = gene, module = ME_color,
                                              module_label = paste0("EN", ME_color))
de  <- NULL
if (file.exists(de_file)) {
  d  <- read.csv(de_file, row.names = 1)
  de <- tibble(gene_id = rownames(d),
               log2FC_Q5vsE1 = round(d$log2FoldChange, 3),
               padj_Q5vsE1   = signif(d$padj, 3),
               isolate_bias  = ifelse(d$log2FoldChange > 0, "Q5-high", "E1-high"))
}

## 5. per-protein annotation -------------------------------------------------------
prot_ann <- p2g %>%
  left_join(sp_calls, by = "protein_id") %>%
  left_join(ep_calls, by = "protein_id") %>%
  left_join(key,      by = "gene_id")
if (!is.null(de)) prot_ann <- left_join(prot_ann, de, by = "gene_id")
prot_ann <- prot_ann %>% mutate(secreted = replace_na(secreted, FALSE),
                                effector = replace_na(effector, FALSE))

final_cols <- intersect(c("protein_id", "gene_id", "module", "module_label", "effector_type",
                          "sp_probability", "cleavage_site", "product",
                          "log2FC_Q5vsE1", "padj_Q5vsE1", "isolate_bias"),
                        names(prot_ann))

## 6. FINAL tables -----------------------------------------------------------------
# (a) every predicted effector (protein-level) + SignalP details + module
all_eff <- prot_ann %>% filter(effector) %>%
  select(all_of(final_cols)) %>% arrange(!is.na(module), module, gene_id)
write.csv(all_eff, file.path(out, "all_effectors.csv"), row.names = FALSE)

# (b) KEY table: effector GENES that are in a module (one row/gene; representative
#     isoform = highest SignalP probability)
eff_in_mod <- prot_ann %>% filter(effector, !is.na(module)) %>%
  group_by(gene_id) %>% arrange(desc(sp_probability)) %>% slice(1) %>% ungroup() %>%
  select(all_of(final_cols)) %>% arrange(module, gene_id)
write.csv(eff_in_mod, file.path(out, "effectors_in_modules.csv"), row.names = FALSE)

# (c) one file per module that contains effectors
for (m in sort(unique(eff_in_mod$module)))
  write.csv(filter(eff_in_mod, module == m),
            file.path(dir_mod, paste0(m, "_effectors.csv")), row.names = FALSE)

# (d) isolate-DE effectors
if (!is.null(de)) {
  de_eff <- all_eff %>% distinct(gene_id, .keep_all = TRUE) %>%
    filter(!is.na(padj_Q5vsE1)) %>% arrange(desc(log2FC_Q5vsE1))
  write.csv(de_eff, file.path(out, "effectors_Q5_vs_E1_DE.csv"), row.names = FALSE)
}

## 7. per-module summary + Fisher enrichment (gene-level over the module key) -------
gene_ann <- prot_ann %>% group_by(gene_id) %>%
  summarise(secreted = any(secreted), effector = any(effector), .groups = "drop")
mod_ann <- key %>% left_join(gene_ann, by = "gene_id") %>%
  mutate(secreted = replace_na(secreted, FALSE), effector = replace_na(effector, FALSE))
tot_eff <- sum(mod_ann$effector); tot_non <- sum(!mod_ann$effector)
summary_tbl <- mod_ann %>% group_by(module) %>%
  summarise(n_genes = n(), n_secreted = sum(secreted), n_effector = sum(effector),
            pct_effector = round(100 * mean(effector), 1), .groups = "drop") %>%
  rowwise() %>%
  mutate(fisher_p = fisher.test(matrix(c(n_effector, n_genes - n_effector,
                                         tot_eff - n_effector,
                                         tot_non - (n_genes - n_effector)), 2),
                                alternative = "greater")$p.value) %>%
  ungroup() %>%
  mutate(fisher_padj = signif(p.adjust(fisher_p, "BH"), 3),
         fisher_p    = signif(fisher_p, 3),
         enriched    = fisher_padj < 0.05) %>%
  arrange(desc(pct_effector))
write.csv(summary_tbl, file.path(out, "module_effector_summary.csv"), row.names = FALSE)

## 8. INTERMEDIATE tables ----------------------------------------------------------
write.csv(mod_ann,  file.path(dir_inter, "gene_level_annotation.csv"),    row.names = FALSE)
write.csv(prot_ann, file.path(dir_inter, "protein_level_annotation.csv"), row.names = FALSE)

## 9. README -----------------------------------------------------------------------
readme <- c(
  "EffectorP/results — predicted Erysiphe necator effectors",
  "==========================================================",
  "Pipeline: effectorp_01_predict.sh (SignalP6 -> EffectorP3) -> effectorp_02_annotate.R",
  sprintf("Proteome: %d proteins | secreted (SignalP): %d | effectors (EffectorP): %d",
          nrow(p2g), sum(sp_calls$secreted, na.rm = TRUE), nrow(all_eff)),
  "",
  "FINAL TABLES (use these):",
  "  effectors_in_modules.csv     effector GENES that fall in a WGCNA module (1 row/gene)",
  "  all_effectors.csv            every predicted effector protein + SignalP prob/cleavage + module",
  "  module_effector_summary.csv  per-module effector counts + Fisher enrichment",
  "  effectors_Q5_vs_E1_DE.csv    effectors significantly DE between isolates (+ = higher in Q5)",
  "  effectors_by_module/         one CSV per module that contains effectors",
  "",
  "Columns: sp_probability = SignalP SP(Sec/SPI) prob; cleavage_site = predicted signal-peptide",
  "  cleavage position; effector_type = EffectorP class; isolate_bias = Q5-high / E1-high.",
  "",
  "intermediate/   full working tables (all module genes / all proteins) — not needed for reading results",
  "raw_tool_output/ untouched SignalP + EffectorP output",
  "figures/        effector expression heatmap (effectorp_03_heatmap.R)")
writeLines(readme, file.path(out, "README.txt"))

cat(sprintf("\nDone. %d effectors total; %d effector genes in modules.\n",
            nrow(all_eff), nrow(eff_in_mod)))
cat("Per-module effector files:\n")
print(summary_tbl %>% filter(n_effector > 0) %>%
        select(module, n_genes, n_effector, pct_effector, fisher_padj, enriched), n = Inf)
