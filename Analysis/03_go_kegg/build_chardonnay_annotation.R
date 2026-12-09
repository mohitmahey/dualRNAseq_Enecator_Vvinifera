# Build the functional-annotation inputs for the Chardonnay (Vitis vinifera) WGCNA
# enrichment scripts. 
# Chardonnay gene models come from a Liftoff GFF, but liftoff preserved the RefSeq
# V. vinifera gene IDs (gene-LOC<N>) and their NCBI Entrez GeneIDs. So these are
# genuine V. vinifera genes and standard vvi GO/KEGG resources keyed on Entrez are
# exactly correct.

rm(list = ls())
suppressMessages({ library(dplyr) })

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis"))

gff_path   <- "../genome/ViVini_chardnay/ViVini_chardnay_liftoff.gff"
key_path   <- "WGCNA/chardonay/Data/gene_module_key_chardonnay.csv"
out_dir    <- "WGCNA/chardonay/GO-term_analysis"
cache_dir  <- file.path(out_dir, "working_files")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

TAXID <- 29760   # Vitis vinifera

## 1. gene_id -> Entrez from the liftoff GFF --------------------------------------
cat("Parsing gene features from GFF...\n")
con <- pipe(sprintf("awk -F'\t' '$3==\"gene\"' %s", shQuote(gff_path)))
gene_lines <- readLines(con); close(con)

attrs   <- sub("^([^\t]*\t){8}", "", gene_lines)          # 9th (attribute) column
gene_id <- sub(".*ID=([^;]+).*",          "\\1", attrs)
gene_id <- sub("_[0-9]+$", "", gene_id)                   # Liftoff appends a _<copy> suffix (all _0 here); the expression matrix / module key use the un-suffixed gene ID
entrez  <- sub(".*Dbxref=GeneID:([0-9]+).*", "\\1", attrs)
entrez[!grepl("^[0-9]+$", entrez)] <- NA                  # genes without a GeneID

g2e <- data.frame(gene_id = gene_id, entrez = entrez, stringsAsFactors = FALSE) %>%
  filter(!is.na(entrez)) %>% distinct(gene_id, .keep_all = TRUE)

write.table(g2e, file.path(out_dir, "gene2entrez_chardonnay.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  %d gene_id -> Entrez mappings written\n", nrow(g2e)))

## 2. GO terms per gene from NCBI gene2go -----------------------------------------
gene2go_gz <- file.path(cache_dir, "gene2go.gz")
if (!file.exists(gene2go_gz)) {
  cat("Downloading NCBI gene2go.gz (one-time)...\n")
  download.file("https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz",
                gene2go_gz, mode = "wb", quiet = TRUE)
}

# Stream-filter to Vitis vinifera only (tax_id in column 1) to avoid loading the
# whole file. Columns: tax_id, GeneID, GO_ID, Evidence, Qualifier, GO_term, PubMed, Category
cat("Filtering gene2go to Vitis vinifera...\n")
con <- pipe(sprintf("gzip -dc %s | awk -F'\t' '$1==%d'", shQuote(gene2go_gz), TAXID))
g2g <- read.delim(con, header = FALSE, stringsAsFactors = FALSE,
                  col.names = c("tax_id","GeneID","GO_ID","Evidence",
                                "Qualifier","GO_term","PubMed","Category"))
#close(con)
g2g$GeneID <- as.character(g2g$GeneID)

# Collapse GO IDs per Entrez, then relabel Entrez -> gene_id key form
go_by_entrez <- g2g %>%
  filter(grepl("^GO:", GO_ID)) %>%
  distinct(GeneID, GO_ID) %>%
  group_by(GeneID) %>%
  summarise(go = paste(GO_ID, collapse = ","), .groups = "drop")

go_by_gene <- g2e %>%
  inner_join(go_by_entrez, by = c("entrez" = "GeneID")) %>%
  dplyr::select(gene_id, go)

# Write in the eryne eggnog_go_terms.txt layout: header + gene_id \t "GO:..,GO:.."
out_go <- file.path(out_dir, "vitis_go_terms.txt")
writeLines(c("Gene_ID\tGO_term",
             paste0(go_by_gene$gene_id, "\t\"", go_by_gene$go, "\"")),
           out_go)
cat(sprintf("  %d genes with >=1 GO term written to %s\n", nrow(go_by_gene), out_go))

## 3. Coverage gate ---------------------------------------------------------------
key <- read.csv(key_path, stringsAsFactors = FALSE)
n_mod   <- length(unique(key$gene))
n_go    <- length(intersect(unique(key$gene), go_by_gene$gene_id))
n_ent   <- length(intersect(unique(key$gene), g2e$gene_id))
cat(sprintf("\nCoverage of %d module genes:\n", n_mod))
cat(sprintf("  with Entrez ID : %d (%.1f%%)\n", n_ent, 100 * n_ent / n_mod))
cat(sprintf("  with >=1 GO    : %d (%.1f%%)\n", n_go,  100 * n_go  / n_mod))
cat("(Partial GO coverage is expected — uncharacterized lncRNA LOCs have no GO.)\n")
