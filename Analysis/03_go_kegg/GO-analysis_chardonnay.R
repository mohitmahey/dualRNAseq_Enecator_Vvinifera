# GO enrichment for the Chardonnay (Vitis vinifera) WGCNA modules.
# Run build_chardonnay_annotation.R FIRST.
# For a quick single-module run, set the GO_MODULE env var
# (e.g. GO_MODULE=cyan Rscript scripts/GO-analysis_chardonnay.R), which overrides
# the list.

rm(list = ls())

library(topGO)
library(ggplot2)
library(dplyr)
library(viridis)

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis/WGCNA"))

## MODULES OF INTEREST -------------------------------------------------------------
# (hpi_modules: darkgreen, cyan, blue, orangered4; isolate_modules: antiquewhite4,
#  darkturquoise, green).
modules <- c("darkgreen", "cyan","blue","orangered4","antiquewhite4","darkturquoise",
             "green","orange","yellowgreen","plum","skyblue2")

# GO_MODULE env var (if set) overrides the list and runs a single module.
env_mod <- Sys.getenv("GO_MODULE", "")
if (nzchar(env_mod)) modules <- env_mod

## SHARED INPUTS (read once) -------------------------------------------------------
# Key read the gene name and which module it belongs to produced in WGCNA
key <- read.csv("chardonay/Results/gene_module_key_chardonnay.csv", 
                stringsAsFactors = FALSE)

# reading GO terms
go_raw    <- read.delim("chardonay/GO-term_analysis/vitis_go_terms.txt",
                        header = FALSE, skip = 1, quote = "\"",
                        col.names = c("Gene_ID", "GO_term"),
                        stringsAsFactors = FALSE)
geneID2GO <- lapply(strsplit(trimws(go_raw$GO_term), ","), trimws)
names(geneID2GO) <- trimws(go_raw$Gene_ID)
geneNames <- names(geneID2GO)

## ENRICHMENT FUNCTION (identical machinery to eryne) ------------------------------

topgo_analysis <- function(ontology, geneList, geneID2GO, description, module_genes) {
  GOdata <- new("topGOdata",
                ontology    = ontology,
                allGenes    = geneList,
                annot       = annFUN.gene2GO,
                gene2GO     = geneID2GO,
                description = description)

  result_fish <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")

  allGO      <- usedGO(GOdata)
  term2genes <- genesInTerm(GOdata, allGO)

  all_res <- GenTable(GOdata,
                      weightFisher = result_fish,
                      orderBy      = "weightFisher",
                      topNodes     = length(allGO),
                      numChar      = 200) %>%
    mutate(
      # topGO prints tiny p-values as "< 1e-30"; strip the "< " so they parse.
      p_raw        = as.numeric(sub("^<\\s*", "", as.character(weightFisher))),
      p_adj        = p.adjust(p_raw, method = "BH"),
      neg_log_p    = -log10(p_raw),
      fold         = Significant / Expected,
      GO_ID        = GO.ID,
      All_Genes    = sapply(GO_ID, function(x) paste(term2genes[[x]], collapse = ";")),
      Module_Genes = sapply(GO_ID, function(x) paste(intersect(term2genes[[x]], module_genes),
                                                      collapse = ";"))
    ) %>%
    filter(!is.na(p_raw))

  # weight01 already accounts for the GO-graph structure, so its p-values are not
  # independent and should NOT be FDR-corrected. Use raw weight01 p; p_adj is kept
  # in the table for reference only.
  list(full = all_res, significant = all_res %>% filter(p_raw < 0.05))
}

## PLOTTING FUNCTION ---------------------------------------------------------------

plot_topgo <- function(df, ontology_name) {
  if (is.null(df) || !nrow(df)) return(NULL)
  df <- df %>% arrange(p_raw) %>% head(20) %>% arrange(neg_log_p)
  df$Term <- factor(df$Term, levels = df$Term)

  ggplot(df, aes(x = neg_log_p, y = Term, fill = fold)) +
    geom_col(color = "black", alpha = 0.9) +
    scale_fill_viridis(name = "Fold Enrichment", option = "C") +
    labs(x = "-log10(p-value)", y = "GO Term",
         title = paste("GO Term Enrichment:", ontology_name)) +
    theme_minimal(base_size = 14) +
    theme(axis.text.y      = element_text(size = 10),
          legend.position  = "right",
          plot.background  = element_rect(fill = "white", color = NA),
          panel.background = element_rect(fill = "white", color = NA))
}

save_plot <- function(p, path) {
  if (is.null(p)) return(invisible())
  ggsave(path, p, width = 12, height = 6, dpi = 300, units = "in", compression = "lzw")
}

## PER-MODULE LOOP -----------------------------------------------------------------

for (module_name in modules) {
  module_genes <- key$gene[key$ME_color == module_name]
  if (!length(module_genes)) { message("[", module_name, "] not found in key - skipping"); next }

  out_dir <- file.path("chardonay/GO-term_analysis", module_name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  geneList <- factor(as.integer(geneNames %in% module_genes))
  names(geneList) <- geneNames

  cat(sprintf("[%s] %d module genes (%d annotated)\n",
              module_name, length(module_genes),
              sum(geneNames %in% module_genes)))

  results.BP <- topgo_analysis("BP", geneList, geneID2GO, "Biological Process", module_genes)
  results.MF <- topgo_analysis("MF", geneList, geneID2GO, "Molecular Function", module_genes)
  results.CC <- topgo_analysis("CC", geneList, geneID2GO, "Cellular Component", module_genes)

  save_plot(plot_topgo(results.BP$significant, "Biological Process"),
            file.path(out_dir, paste0(module_name, "_Biological_Process.tiff")))
  save_plot(plot_topgo(results.MF$significant, "Molecular Function"),
            file.path(out_dir, paste0(module_name, "_Molecular_Function.tiff")))
  save_plot(plot_topgo(results.CC$significant, "Cellular Component"),
            file.path(out_dir, paste0(module_name, "_Cellular_Component.tiff")))

  for (x in list(list("BP", results.BP), list("MF", results.MF), list("CC", results.CC))) {
    ont <- x[[1]]; res <- x[[2]]
    write.csv(res$full,
              file.path(out_dir, paste0(module_name, "_", ont, "_full_with_genes_and_padj.csv")),
              row.names = FALSE)
    write.csv(res$significant,
              file.path(out_dir, paste0(module_name, "_", ont, "_significant_with_genes_and_padj.csv")),
              row.names = FALSE)
  }
}
