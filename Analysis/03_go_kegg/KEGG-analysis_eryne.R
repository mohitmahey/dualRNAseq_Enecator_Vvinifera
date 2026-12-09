# KEGG pathway over-representation analysis (ORA) for the eryne WGCNA modules.

# Erysiphe necator is NOT a KEGG organism, so enrichKEGG() cannot be used. Instead
# we build a custom pathway -> gene mapping from the EggNOG-mapper KEGG_Pathway
# column and run clusterProfiler::enricher() (hypergeometric ORA + BH FDR).
#
# Set `modules` below and source the script in R; it loops over every module.
# From the terminal, KEGG_MODULE overrides `modules` with one module, e.g.:
#   KEGG_MODULE=brown Rscript scripts/KEGG-analysis_eryne.R

rm(list = ls())

# loading required libraries
library(readxl)
library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(enrichplot)


# Set working directory to the WGCNA folder so the relative paths below resolve
setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis/WGCNA"))

# eryne modules to run. Edit this vector to pick modules, e.g. c("brown").
modules <- c("blue", "black", "turquoise", "magenta", "brown", "yellow")

# Output folder (canonical eryne location)
base_dir <- "eryne/KEGG_analysis"
dir.create(base_dir, showWarnings = FALSE, recursive = TRUE)

## BUILD KEGG MAPPING FROM EGGNOG-MAPPER OUTPUT --------------------------------
# loading just the path the kegg pathways annotated by eggnogger
emapper_path <- file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "ncbi_re_annotataion/eggnogger_annot/MM_tfoongkl.emapper.annotations.xlsx")

# reading the file
emap <- read_excel(emapper_path, skip = 2)
# drop trailing '##' summary rows
emap <- emap[!grepl("^#", emap$query), ]    

# Strip the transcript suffix so IDs match the WGCNA gene IDs:
#   HI914_00005A_mrna  ->  HI914_00005
emap$gene_id <- sub("A?_mrna$", "", emap$query)

str(emap)
# Build TERM2GENE (pathway -> gene). 
# KEGG_Pathway lists both ko##### and map#####
# we keep only the map##### reference-pathway ids (drop redundant ko#####).
t2g <- emap %>%
  select(gene_id, KEGG_Pathway) %>%
  filter(!is.na(KEGG_Pathway), KEGG_Pathway != "-") %>%
  tidyr::separate_rows(KEGG_Pathway, sep = ",") %>%
  mutate(KEGG_Pathway = trimws(KEGG_Pathway)) %>%
  filter(grepl("^map[0-9]{5}$", KEGG_Pathway)) %>%
  distinct(term = KEGG_Pathway, gene = gene_id)

# checking pathway to gene id
str(t2g)
View(t2g)

# Sving the mapping 
write.table(t2g, file.path(base_dir, "eryne_gene2pathway.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

## RESTRICT TO FUNGAL-RELEVANT PATHWAYS ---------------------------------------
# KEGG's human-disease / animal organismal-systems maps (e.g. Alzheimer,
# Parkinson) light up in any OXPHOS- or ribosome-rich gene set and are
# meaningless for a fungus. Restrict the pathway universe to the pathway set of
# a reference fungus. Set to "" to disable filtering.
#
# Reference organism: Erysiphe necator and the other powdery mildews
# (Erysiphales) are NOT in KEGG, so no true close relative is available as a
# filter. We use "bfu" = Botrytis cinerea (Leotiomycetes, the SAME class as the
# powdery mildews) - the most phylogenetically defensible available fungal
# reference for excluding the animal/human-disease maps. 

# reference to use for Kegg mapping, "bfu" = Botrytis cinerea 
kegg_ref_org <- "bfu"
if (nzchar(kegg_ref_org)) {
  ref_maps <- tryCatch({
    rp <- KEGGREST::keggList("pathway", kegg_ref_org)
    sub(paste0("^", kegg_ref_org), "map", sub("^path:", "", names(rp)))
  }, error = function(e) {
    message("Could not fetch reference pathways for '", kegg_ref_org,
            "' (", conditionMessage(e), "); keeping all pathways.")
    unique(t2g$term)
  })
  n_before <- length(unique(t2g$term))
  t2g <- t2g[t2g$term %in% ref_maps, , drop = FALSE]
  cat(sprintf("Fungal filter (%s): kept %d of %d pathways\n",
              kegg_ref_org, length(unique(t2g$term)), n_before))
  write.table(t2g, file.path(base_dir, "eryne_gene2pathway_fungal_bfu_eryne.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}

# Fungal filter (bfu): kept 124 of 373 pathways, so it dropped a lot of pathways
#### list of pathways dropped ----
# loading the Unfiltered mapping
t2g_all <- read.delim(file.path(base_dir, "eryne_gene2pathway.tsv"))

# Pathways that were NOT kept
removed_ids <- setdiff(unique(t2g_all$term), ref_maps)

# Names for ALL pathways (t2n only has the kept ones)
kl <- KEGGREST::keggList("pathway")
all_names <- data.frame(term = sub("^path:", "", names(kl)),
                        name = as.character(kl))

# Table: pathway id, name, number of your genes in it
removed <- t2g_all %>%
  filter(term %in% removed_ids) %>%
  dplyr::count(term, name = "n_genes") %>%
  left_join(all_names, by = "term") %>%
  arrange(desc(n_genes))

View(removed)
write.csv(removed, file.path(base_dir, "pathways_removed_by_fungal_filter.csv"), row.names = FALSE)

## BUILD TERM2NAME -------------------------

# Try KEGGREST for the names; fall back to the ids themselves if offline.
kegg_pathways  <- KEGGREST::keggList("pathway")
map2name <- data.frame(term = sub("^path:", "", names(kegg_pathways)),
                  name = as.character(kegg_pathways),
                  stringsAsFactors = FALSE)
map2name <- map2name[map2name$term %in% t2g$term, , drop = FALSE]
write.table(map2name, file.path(base_dir, "pathway_names.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

## BACKGROUND UNIVERSE ---------------------------------------------------------

# Every gene that entered WGCNA, restricted to those with a KEGG pathway annotation
gene_key <- read.csv("eryne/Data/gene_in_module_eryne.csv", stringsAsFactors = FALSE)

# this tells me the what genes are annoted with pathway and also in WGCNA analysis
universe <- intersect(unique(gene_key$gene), unique(t2g$gene))

## PER-MODULE LOOP -------------------------------------------------------------

for (module_name in modules) {

  out_dir <- file.path(base_dir, module_name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  ## MODULE GENES ----------------------------------------------------------------

  # Per-module gene list written by WGCNA_eryne.R for EVERY module (columns:
  # ME_color, gene), so brown/yellow resolve exactly like the trait modules.
  genes_tb     <- read.csv(paste0("eryne/Results/GenesPerModule/genes_", module_name, "_eryne.csv"),
                           stringsAsFactors = FALSE)
  module_genes <- trimws(as.character(genes_tb$gene))
  # only annotated genes count
  module_genes <- intersect(module_genes, universe)          

  cat(sprintf("[%s] universe = %d genes | module genes (annotated) = %d\n",
              module_name, length(universe), length(module_genes)))

  ## ENRICHMENT ------------------------------------------------------------------

  # pvalueCutoff/qvalueCutoff = 1 so the FULL result is returned; we filter for
  # significance afterwards. maxGSSize raised so large metabolic maps aren't dropped.
  ek <- enricher(gene          = module_genes,
                 universe      = universe,
                 TERM2GENE     = t2g,
                 TERM2NAME     = t2n,
                 pAdjustMethod = "BH",
                 pvalueCutoff  = 1,
                 qvalueCutoff  = 1,
                 minGSSize     = 3,
                 maxGSSize     = 2000)

  res_full <- if (is.null(ek)) data.frame() else as.data.frame(ek)
  res_sig  <- if (nrow(res_full)) res_full[res_full$p.adjust < 0.05, , drop = FALSE] else res_full

  cat(sprintf("[%s] tested pathways = %d | significant (p.adjust < 0.05) = %d\n",
              module_name, nrow(res_full), nrow(res_sig)))

  ## SAVE RESULTS ----------------------------------------------------------------

  write.csv(res_full, file.path(out_dir, paste0(module_name, "_KEGG_full.csv")), row.names = FALSE)
  write.csv(res_sig,  file.path(out_dir, paste0(module_name, "_KEGG_significant.csv")), row.names = FALSE)

  ## DOTPLOT ---------------------------------------------------------------------

  if (!is.null(ek) && nrow(res_sig) > 0) {
    # restrict the enrichResult to significant terms for a clean plot
    ek_sig <- ek
    ek_sig@result <- ek_sig@result[ek_sig@result$p.adjust < 0.05, , drop = FALSE]

    p_dot <- dotplot(ek_sig, showCategory = 20) +
      ggtitle(paste0("KEGG enrichment: EN", module_name, " module"))

    tiff(file.path(out_dir, paste0(module_name, "_KEGG.tiff")),
         width = 12, height = 8, units = "in", res = 600, compression = "lzw", type = "cairo")
    print(p_dot)
    dev.off()
  } else {
    message("No significant KEGG pathways for module '", module_name, "' - skipping plot.")
  }
}
