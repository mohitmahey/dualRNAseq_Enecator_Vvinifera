# =============================================================================
# STANDALONE companion to kegg_pathway_maps.R (does NOT modify that pipeline
# script and does NOT re-render any map). For every module + significant pathway
# that kegg_pathway_maps.R drew, it explains the gene->box collapse you see on
# the pathview diagram: each KEGG enzyme "box" (a pathway node = one reaction)
# usually represents a whole family of paralogous genes, so many module genes
# light up a single box.
#
# For each pathway it writes a table of:
#   enzyme box (node) -> the MODULE GENE IDs that collapse into it
# plus a reconciliation remainder ("annotated to pathway but not drawn on any
# node") so the per-box gene counts always add up to the enrichment Count.
#
# It reuses ONLY existing pipeline outputs (read-only):
#   * <sp>/KEGG_analysis/<module>/<module>_KEGG_significant.csv   (pathways + genes)
#   * <sp>/KEGG_analysis/.kegg_cache/<code><id>.xml               (KGML already cached)
#   * chardonnay: chardonay/GO-term_analysis/gene2entrez_chardonnay.tsv
#   * eryne:      EggNOG-mapper KEGG_ko column (gene -> KO)
# No network is required (the KGML is already cached by kegg_pathway_maps.R).
# Reaction/enzyme names are fetched from KEGGREST if available, else left as IDs.
#
# Verified against pathview's own plot.data.gene$all.mapped on
# antiquewhite4 / vvi00945: identical grouping (33 + 1 = 34).
#
# Run (mirrors kegg_pathway_maps.R):
#   SPECIES=chardonnay Rscript scripts/kegg_pathway_gene_boxes.R
#   SPECIES=eryne      Rscript scripts/kegg_pathway_gene_boxes.R
# Optional:  KEGG_MODULE=antiquewhite4   (single module)
#
# Output (one CSV per module, alongside the maps):
#   <sp>/KEGG_analysis/<module>/pathway_maps/gene_box_grouping.csv
# =============================================================================

rm(list = ls())

suppressMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(xml2)
})

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis/WGCNA"))

species <- Sys.getenv("SPECIES", "chardonnay")
if (!species %in% c("eryne", "chardonnay"))
  stop("SPECIES must be 'eryne' or 'chardonnay' (got '", species, "')")

species_dir  <- if (species == "chardonnay") "chardonay" else "eryne"
kegg_species <- if (species == "chardonnay") "vvi" else "ko"   # KGML file prefix
id_prefix    <- if (species == "chardonnay") "vvi" else "ko"    # member-id namespace in KGML

base_dir  <- file.path(species_dir, "KEGG_analysis")
cache_dir <- file.path(base_dir, ".kegg_cache")

## --- gene_id -> KEGG node-id map, KEEPING gene-level detail -------------------
# Returns a data.frame(gene, kegg): for chardonnay kegg = Entrez, for eryne
# kegg = KO. A gene may have several KEGG ids (eryne); several genes may share
# one KEGG id (both) - both are preserved so the box->gene listing is faithful.
build_gene_map <- function(species) {
  if (species == "chardonnay") {
    g2e <- read.delim("chardonay/GO-term_analysis/gene2entrez_chardonnay.tsv",
                      stringsAsFactors = FALSE, colClasses = "character")
    df <- data.frame(gene = g2e$gene_id, kegg = g2e$entrez, stringsAsFactors = FALSE)
  } else {
    ep <- file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "ncbi_re_annotataion/eggnogger_annot/MM_tfoongkl.emapper.annotations.xlsx")
    emap <- read_excel(ep, skip = 2)
    emap <- emap[!grepl("^#", emap$query), ]
    emap$gene_id <- sub("A?_mrna$", "", emap$query)
    df <- emap %>%
      select(gene = gene_id, KEGG_ko) %>%
      filter(!is.na(KEGG_ko), KEGG_ko != "-") %>%
      separate_rows(KEGG_ko, sep = ",") %>%
      mutate(kegg = sub("^ko:", "", trimws(KEGG_ko))) %>%
      filter(grepl("^K[0-9]{5}$", kegg)) %>%
      select(gene, kegg)
  }
  df <- df[!is.na(df$kegg) & nzchar(df$kegg), , drop = FALSE]
  distinct(df, gene, kegg)
}

## --- reaction id -> human-readable name (optional, network) -------------------
reaction_names <- tryCatch({
  rl <- KEGGREST::keggList("reaction")            # e.g. R01614 -> "..."
  setNames(as.character(rl), paste0("rn:", names(rl)))
}, error = function(e) {
  message("KEGGREST unavailable (", conditionMessage(e),
          "); reaction names left as IDs.")
  character(0)
})

## --- parse a cached KGML: node (box) -> member KEGG ids -----------------------
# Each <entry type=gene|ortholog> is one drawn box. Returns a list of boxes with
# their member ids (Entrez for vvi, KO for ko), the reaction id, and the label.
parse_kgml_boxes <- function(pid_num) {
  f <- file.path(cache_dir, paste0(kegg_species, pid_num, ".xml"))
  if (!file.exists(f)) return(NULL)
  doc <- read_xml(f)
  want_type <- if (species == "chardonnay") "gene" else "ortholog"
  boxes <- list()
  for (e in xml_find_all(doc, ".//entry")) {
    if (xml_attr(e, "type") != want_type) next
    nm  <- xml_attr(e, "name")
    ids <- unlist(regmatches(nm, gregexpr(paste0(id_prefix, ":([^ ]+)"), nm)))
    ids <- sub(paste0(id_prefix, ":"), "", ids)
    if (!length(ids)) next
    g   <- xml_find_first(e, "./graphics")
    lab <- if (!is.na(g)) sub(",.*$", "", xml_attr(g, "name")) else NA_character_
    rxn <- xml_attr(e, "reaction"); if (is.na(rxn)) rxn <- ""
    boxes[[length(boxes) + 1]] <- list(node = xml_attr(e, "id"),
                                       label = lab, reaction = rxn, members = ids)
  }
  boxes
}

## --- modules to process ------------------------------------------------------
module_env <- Sys.getenv("KEGG_MODULE", "")
if (nzchar(module_env)) {
  modules <- module_env
} else {
  modules <- list.dirs(base_dir, recursive = FALSE, full.names = FALSE)
  modules <- modules[file.exists(file.path(base_dir, modules,
                                paste0(modules, "_KEGG_significant.csv")))]
}
if (!length(modules)) stop("No modules with *_KEGG_significant.csv under ", base_dir)

gmap <- build_gene_map(species)
cat(sprintf("[%s] gene->KEGG map: %d pairs (%d genes, %d KEGG ids); modules: %s\n",
            species, nrow(gmap), length(unique(gmap$gene)),
            length(unique(gmap$kegg)), paste(modules, collapse = ", ")))

## --- per-module, per-pathway grouping ----------------------------------------
for (module_name in modules) {
  sig_path <- file.path(base_dir, module_name, paste0(module_name, "_KEGG_significant.csv"))
  sig <- read.csv(sig_path, stringsAsFactors = FALSE)
  if (!nrow(sig)) { message("[", module_name, "] 0 significant pathways - skip"); next }

  out_rows <- list()
  for (i in seq_len(nrow(sig))) {
    pid   <- sig$ID[i]                                  # vvi00945 / map00190
    pnum  <- sub("^(vvi|ko|map)", "", pid)
    pname <- sig$Description[i]
    mod_genes <- trimws(strsplit(sig$geneID[i], "/")[[1]])   # module genes on this pathway
    mod_genes <- mod_genes[nzchar(mod_genes)]

    boxes <- parse_kgml_boxes(pnum)
    if (is.null(boxes)) {
      message("  [", module_name, "/", pid, "] no cached KGML (", kegg_species, pnum,
              ".xml) - run kegg_pathway_maps.R first; skipping")
      next
    }

    # this module's gene -> KEGG-id (restricted to the genes on this pathway)
    gm <- gmap[gmap$gene %in% mod_genes, , drop = FALSE]
    placed <- character(0)                              # module genes landing on >=1 box

    for (b in boxes) {
      # module genes whose KEGG id is a member of this box
      hit_genes <- sort(unique(gm$gene[gm$kegg %in% b$members]))
      if (!length(hit_genes)) next
      placed <- union(placed, hit_genes)
      out_rows[[length(out_rows) + 1]] <- data.frame(
        module        = module_name,
        pathway_id    = pid,
        pathway_name  = pname,
        box_node      = b$node,
        box_label     = b$label,
        reaction      = b$reaction,
        reaction_name = if (nzchar(b$reaction)) unname(reaction_names[b$reaction]) else NA,
        n_genes       = length(hit_genes),
        gene_ids      = paste(hit_genes, collapse = "/"),
        stringsAsFactors = FALSE)
    }

    # reconciliation: genes annotated to the pathway (Count) but not drawn on any node
    not_placed <- setdiff(mod_genes, placed)
    if (length(not_placed))
      out_rows[[length(out_rows) + 1]] <- data.frame(
        module = module_name, pathway_id = pid, pathway_name = pname,
        box_node = NA, box_label = "(annotated but not on any drawn node)",
        reaction = NA, reaction_name = NA,
        n_genes = length(not_placed),
        gene_ids = paste(sort(not_placed), collapse = "/"),
        stringsAsFactors = FALSE)

    cat(sprintf("  [%s] %s (%s): Count=%d | on %d boxes = %d genes | remainder = %d\n",
                module_name, pid, substr(pname, 1, 40), sig$Count[i],
                sum(vapply(boxes, function(b)
                  as.integer(length(intersect(gm$gene[gm$kegg %in% b$members], mod_genes)) > 0),
                  integer(1))),
                length(placed), length(not_placed)))
  }

  if (!length(out_rows)) { message("[", module_name, "] nothing to write"); next }
  tab <- do.call(rbind, out_rows)
  # order: pathway, then boxes by gene count (largest family first), remainder last
  tab <- tab[order(tab$pathway_id, is.na(tab$box_node), -tab$n_genes), ]
  pm_dir <- file.path(base_dir, module_name, "pathway_maps")
  dir.create(pm_dir, showWarnings = FALSE, recursive = TRUE)
  out_csv <- file.path(pm_dir, "gene_box_grouping.csv")
  write.csv(tab, out_csv, row.names = FALSE)
  cat(sprintf("[%s] wrote %s (%d rows)\n", module_name, out_csv, nrow(tab)))
}

cat("\nDone. gene_box_grouping.csv written under each <module>/pathway_maps/.\n")
