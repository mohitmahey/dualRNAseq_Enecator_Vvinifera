# Remove all objects for a clean start
rm(list = ls())

# Load required libraries for GO enrichment and plotting
library(topGO)
library(ggplot2)
library(dplyr)
library(viridis)

# Set working directory to the WGCNA folder so the relative paths below resolve
setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis/WGCNA"))

# Set your module name here to dynamically name output files
# (eryne modules: blue, black, turquoise, magenta, brown, yellow).
# Defaults to "turquoise" when run interactively; can be overridden by setting
# the GO_MODULE environment variable (used to loop over all modules in batch):
#for m in blue black turquoise magenta brown yellow; do GO_MODULE=$m Rscript scripts/GO-analysis.R; done
module_name <- Sys.getenv("GO_MODULE", "turquoise")

# Output folder for this module's results (canonical eryne location)
out_dir <- file.path("eryne/GO-term_analysis", module_name)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## DATA INPUT & PREPARATION -----------------

# Per-module gene list written by WGCNA_eryne.R for EVERY module (columns:
# ME_color, gene), so brown/yellow resolve exactly like the trait modules.
genes_tb     <- read.csv(paste0("eryne/Results/GenesPerModule/genes_", module_name, "_eryne.csv"),
                         stringsAsFactors = FALSE)
module_genes <- trimws(as.character(genes_tb$gene))

# Load gene-to-GO-term mappings (EggNOG GO terms for Erysiphe necator).
# The file is tab-separated with a header, and each GO list is quoted and
# comma-separated, so parse it manually instead of readMappings() — this
# handles the surrounding quotes and CRLF line endings cleanly.
go_raw     <- read.delim("../../genome/EnFrame/eggnog_go_terms.txt",
                         header = FALSE, skip = 1, quote = "\"",
                         col.names = c("Gene_ID", "GO_term"),
                         stringsAsFactors = FALSE)
geneID2GO  <- lapply(strsplit(trimws(go_raw$GO_term), ","), trimws)
names(geneID2GO) <- trimws(go_raw$Gene_ID)
geneNames  <- names(geneID2GO)

# Create a named factor vector indicating genes of interest
geneList <- factor(as.integer(geneNames %in% module_genes))
names(geneList) <- geneNames

## FUNCTION TO RUN GO ENRICHMENT ANALYSIS -----------------

topgo_analysis <- function(ontology, geneList, geneID2GO, description) {
  # Create topGOdata object
  GOdata      <- new("topGOdata",
                     ontology   = ontology,
                     allGenes   = geneList,
                     annot      = annFUN.gene2GO,
                     gene2GO    = geneID2GO,
                     description = description)
  
  # Run enrichment test
  result_fish <- runTest(GOdata,
                         algorithm = "weight01",
                         statistic = "fisher")
  
  # Get all GO terms and their gene annotations
  allGO      <- usedGO(GOdata)
  term2genes <- genesInTerm(GOdata, allGO)
  
  # Build results table with raw p, adjusted p, and gene lists
  all_res <- GenTable(GOdata,
                      weightFisher = result_fish,
                      orderBy      = "weightFisher",
                      topNodes     = length(allGO),
                      numChar      = 200) %>%
    mutate(
      # topGO prints very small p-values as "< 1e-30"; strip the "< " so they
      # parse to a number instead of NA (otherwise the most significant terms
      # were being dropped)
      p_raw       = as.numeric(sub("^<\\s*", "", as.character(weightFisher))),
      p_adj       = p.adjust(p_raw, method = "BH"),
      neg_log_p   = -log10(p_raw),
      fold        = Significant / Expected,
      GO_ID       = GO.ID,
      All_Genes   = sapply(GO_ID,
                           function(x) paste(term2genes[[x]], collapse = ";")),
      Module_Genes = sapply(GO_ID,
                            function(x) paste(intersect(term2genes[[x]],
                                                        module_genes),
                                              collapse = ";"))
    ) %>%
    filter(!is.na(p_raw))
  
  # Subset significant terms. NOTE: the weight01 algorithm already accounts for
  # the GO-graph structure, so its p-values are not independent and should NOT
  # be BH/FDR-corrected (doing so is overly conservative and wipes out every
  # term). Use the raw weight01 p-value; p_adj is kept in the table for reference.
  full        <- all_res
  significant <- all_res %>% filter(p_raw < 0.05)
  
  return(list(full = full, significant = significant))
}

## RUN ENRICHMENT -----------------

results.BP <- topgo_analysis("BP", geneList, geneID2GO, "Biological Process")
results.MF <- topgo_analysis("MF", geneList, geneID2GO, "Molecular Function")
results.CC <- topgo_analysis("CC", geneList, geneID2GO, "Cellular Component")

## PLOTTING FUNCTION -----------------

plot_topgo <- function(df, ontology_name) {
  # keep only the most significant terms so the bar plot stays readable
  df <- df %>% arrange(p_raw) %>% head(20) %>% arrange(neg_log_p)
  df$Term <- factor(df$Term, levels = df$Term)
  
  ggplot(df, aes(x = neg_log_p, y = Term, fill = fold)) +
    geom_col(color = "black", alpha = 0.9) +
    scale_fill_viridis(name = "Fold Enrichment", option = "C") +
    labs(x     = "-log10(p-value)",
         y     = "GO Term",
         title = paste("GO Term Enrichment:", ontology_name)) +
    theme_minimal(base_size = 14) +
    theme(
      axis.text.y      = element_text(size = 10),
      legend.position  = "right",
      plot.background  = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

## GENERATE & SAVE PLOTS -----------------

p_BP <- plot_topgo(results.BP$significant, "Biological Process")
p_MF <- plot_topgo(results.MF$significant, "Molecular Function")
p_CC <- plot_topgo(results.CC$significant, "Cellular Component")

print(p_BP)
print(p_MF)
print(p_CC)

ggsave(file.path(out_dir, paste0(module_name, "_Biological_Process.tiff")),
       p_BP, width = 12, height = 6, dpi = 300, units = "in", compression = "lzw")
ggsave(file.path(out_dir, paste0(module_name, "_Molecular_Function.tiff")),
       p_MF, width = 12, height = 6, dpi = 300, units = "in", compression = "lzw")
ggsave(file.path(out_dir, paste0(module_name, "_Cellular_Component.tiff")),
       p_CC, width = 12, height = 6, dpi = 300, units = "in", compression = "lzw")

## SAVE RESULTS TABLES WITH RAW & ADJUSTED p-VALUES -----------------

# Biological Process
write.csv(results.BP$full,
          file.path(out_dir, paste0(module_name, "_BP_full_with_genes_and_padj.csv")),
          row.names = FALSE)
write.csv(results.BP$significant,
          file.path(out_dir, paste0(module_name, "_BP_significant_with_genes_and_padj.csv")),
          row.names = FALSE)

# Molecular Function
write.csv(results.MF$full,
          file.path(out_dir, paste0(module_name, "_MF_full_with_genes_and_padj.csv")),
          row.names = FALSE)
write.csv(results.MF$significant,
          file.path(out_dir, paste0(module_name, "_MF_significant_with_genes_and_padj.csv")),
          row.names = FALSE)

# Cellular Component
write.csv(results.CC$full,
          file.path(out_dir, paste0(module_name, "_CC_full_with_genes_and_padj.csv")),
          row.names = FALSE)
write.csv(results.CC$significant,
          file.path(out_dir, paste0(module_name, "_CC_significant_with_genes_and_padj.csv")),
          row.names = FALSE)
