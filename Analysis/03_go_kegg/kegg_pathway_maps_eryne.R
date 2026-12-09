# KEGG pathway maps colored by module membership - ERYNE (pathogen)
rm(list = ls())

library(readxl)
library(dplyr)
library(tidyr)
library(pathview)

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis/WGCNA"))

base_dir  <- "eryne/KEGG_analysis"
# files that Kegg downloads goes in cache
cache_dir <- normalizePath(file.path(base_dir, "kegg_cache"), mustWork = FALSE)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Gene -> KO ID ----
# we need KO id to make the pathways, map id is for enrichment
emap <- read_excel("../../ncbi_re_annotataion/eggnogger_annot/MM_tfoongkl.emapper.annotations.xlsx",
                   skip = 2)
id_map <- emap %>%
  filter(!grepl("^#", query), !is.na(KEGG_ko), KEGG_ko != "-") %>%
  mutate(gene = sub("A?_mrna$", "", query)) %>%          # HI914_00005A_mrna -> HI914_00005
  separate_rows(KEGG_ko, sep = ",") %>%
  mutate(kegg = sub("^ko:", "", trimws(KEGG_ko))) %>%
  filter(grepl("^K[0-9]{5}$", kegg)) %>%
  distinct(gene, kegg)

# ---- Gene -> module ----
gene_key <- read.csv("eryne/Data/gene_in_module_eryne.csv")

# ---- Modules that have a significant KEGG table ----
modules <- list.dirs(base_dir, recursive = FALSE, full.names = FALSE)
modules <- modules[file.exists(file.path(base_dir, modules,
                                         paste0(modules, "_KEGG_significant.csv")))]
cat(sprintf("[eryne] modules: %s\n", paste(modules, collapse = ", ")))

# ---- Draw maps per module ----
for (module_name in modules) {
  sig <- read.csv(file.path(base_dir, module_name, paste0(module_name, "_KEGG_significant.csv")))
  if (!nrow(sig)) { message("[", module_name, "] 0 significant pathways - skip"); next }

  # module genes -> KO IDs, each set to 1 (flat highlight)
  mod_genes <- gene_key$gene[gene_key$ME_color == module_name]
  kids      <- unique(id_map$kegg[id_map$gene %in% mod_genes])
  if (!length(kids)) { message("[", module_name, "] no module genes map to KEGG - skip"); next }
  memb <- setNames(rep(1, length(kids)), kids)

  out_dir <- normalizePath(file.path(base_dir, module_name, "pathway_maps", "module_membership"),
                           mustWork = FALSE)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  cat(sprintf("\n[%s] %d pathways, %d KEGG IDs\n", module_name, nrow(sig), length(kids)))

  old <- setwd(out_dir)                          # pathview writes PNGs to getwd()
  drawn <- character(0)
  for (pid in sig$ID) {
    num_id <- sub("^map", "", pid)               # map00071 -> 00071
    cat("  -", pid, "... ")
    png <- paste0("ko", num_id, ".pathview.png")
    unlink(png)                                  # so an old PNG is not counted as drawn
    for (attempt in 1:3) {
      tryCatch(
        suppressMessages(pathview(
          gene.data   = memb,
          pathway.id  = num_id,
          species     = "ko",
          gene.idtype = "KEGG",
          kegg.dir    = cache_dir,
          kegg.native = TRUE,
          same.layer  = FALSE,
          limit       = list(gene = 1, cpd = 1),
          low  = list(gene = "#F7F7F7", cpd = "blue"),
          mid  = list(gene = "#F7F7F7", cpd = "gray"),
          high = list(gene = "#B2182B", cpd = "yellow"),
          na.col = "#E0E0E0")),
        error = function(e) message("error: ", conditionMessage(e)))
      # pathview warns (not errors) when the KEGG download fails, so check the PNG
      if (file.exists(png)) break
      Sys.sleep(10)                              # KEGG limits fast downloads; wait, retry
    }
    ok <- file.exists(png)
    cat(if (ok) "drawn\n" else "NOT drawn\n")
    if (ok) drawn <- c(drawn, pid)
  }
  setwd(old)

  if (length(drawn))
    write.csv(data.frame(module = module_name, pathway = drawn,
                         description = sig$Description[match(drawn, sig$ID)]),
              file.path(out_dir, "manifest.csv"), row.names = FALSE)
}

cat(sprintf("\nDone. Maps under %s/<module>/pathway_maps/module_membership/\n", base_dir))
