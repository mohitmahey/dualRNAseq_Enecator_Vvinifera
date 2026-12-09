# KEGG pathway over-representation analysis (ORA) for the Chardonnay (Vitis vinifera)

rm(list = ls())

library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(enrichplot)

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis/WGCNA"))

## MODULES OF INTEREST -------------------------------------------------------------
# (hpi_modules: darkgreen, cyan, blue, orangered4; isolate_modules: antiquewhite4,
#  darkturquoise, green).
modules <- c("darkgreen", "cyan","blue","orangered4","antiquewhite4",
             "darkturquoise","green",
             "orange","yellowgreen","plum","skyblue2")

base_dir <- "chardonay/KEGG_analysis"
dir.create(base_dir, showWarnings = FALSE, recursive = TRUE)

## SHARED INPUTS -------------------------------------------------------------------

# Module membership and gene_id -> Entrez map
key <- read.csv("chardonay/Results/gene_module_key_chardonnay.csv", stringsAsFactors = FALSE)
g2e <- read.delim("chardonay/GO-term_analysis/gene2entrez_chardonnay.tsv",
                  stringsAsFactors = FALSE, colClasses = "character")

gene2entrez <- setNames(g2e$entrez, g2e$gene_id)
entrez2gene <- setNames(g2e$gene_id, g2e$entrez)

# Background universe = every module gene with an Entrez ID
universe <- unique(na.omit(gene2entrez[unique(key$gene)]))

## PER-MODULE LOOP -----------------------------------------------------------------

for (module_name in modules) {
  module_genes <- key$gene[key$ME_color == module_name]
  if (!length(module_genes)) { message("[", module_name, "] not found in key - skipping"); next }

  out_dir <- file.path(base_dir, module_name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  mod_entrez <- unique(na.omit(gene2entrez[module_genes]))
  cat(sprintf("[%s] universe = %d | module genes (with Entrez) = %d\n",
              module_name, length(universe), length(mod_entrez)))

  # pvalueCutoff/qvalueCutoff = 1 so the FULL table is returned; filter afterwards.
  ek <- tryCatch(
    enrichKEGG(gene          = mod_entrez,
               organism      = "vvi",
               keyType       = "ncbi-geneid",
               universe      = universe,
               pAdjustMethod = "BH",
               pvalueCutoff  = 1,
               qvalueCutoff  = 1,
               minGSSize     = 3,
               maxGSSize     = 2000),
    error = function(e) { message("  enrichKEGG failed: ", conditionMessage(e)); NULL })

  if (!is.null(ek) && nrow(ek@result) > 0) {
    # Relabel the slash-separated Entrez geneID column back to gene-... IDs
    ek@result$geneID <- sapply(strsplit(ek@result$geneID, "/"), function(ids)
      paste(ifelse(is.na(entrez2gene[ids]), ids, entrez2gene[ids]), collapse = "/"))
  }

  res_full <- if (is.null(ek)) data.frame() else as.data.frame(ek)
  res_sig  <- if (nrow(res_full)) res_full[res_full$p.adjust < 0.05, , drop = FALSE] else res_full

  cat(sprintf("[%s] tested pathways = %d | significant (p.adjust < 0.05) = %d\n",
              module_name, nrow(res_full), nrow(res_sig)))

  write.csv(res_full, file.path(out_dir, paste0(module_name, "_KEGG_full.csv")), row.names = FALSE)
  write.csv(res_sig,  file.path(out_dir, paste0(module_name, "_KEGG_significant.csv")), row.names = FALSE)

  if (!is.null(ek) && nrow(res_sig) > 0) {
    ek_sig <- ek
    ek_sig@result <- ek_sig@result[ek_sig@result$p.adjust < 0.05, , drop = FALSE]

    p_dot <- dotplot(ek_sig, showCategory = 20) +
      ggtitle(paste0("KEGG enrichment: VV", module_name, " module"))

    tiff(file.path(out_dir, paste0(module_name, "_KEGG.tiff")),
         width = 12, height = 8, units = "in", res = 600, compression = "lzw", type = "cairo")
    print(p_dot)
    dev.off()
  } else {
    message("No significant KEGG pathways for module '", module_name, "' - skipping plot.")
  }
}
