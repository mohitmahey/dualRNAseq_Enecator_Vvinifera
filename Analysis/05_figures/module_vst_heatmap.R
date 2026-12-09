# Per-module expression-over-time heatmaps (descriptive).
#
# Approach: import the VST-normalized matrix written by the eryne DESeq2 pipeline,
# subset to a gene set, average replicates into one column per isolate x timepoint,
# then z-score each gene across those columns and draw a clustered heatmap.
#
# Two heatmaps per module, each saved as TIFF + RDS + CSV (the CSV holds the
# z-score values shown in the heatmap):
#   1. all module genes -> Results/heatmaps/module/<mod>_vst_heatmap.{tiff,rds,csv}
#   2. hub genes        -> Results/heatmaps/hubs/<mod>_hubs_heatmap.{tiff,rds,csv}
#
# Requires DeSeq2/eryne/Adjusted_data/eryne_vst_matrix.csv (run the eryne DESeq2
# script first to generate it).

rm(list = ls())
suppressMessages({ library(pheatmap); library(grid) })

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis"))

## CONFIG ----------------------------------------------------------------------

modules     <- c("turquoise", "blue", "black", "magenta")
name_cutoff <- 60     # show gene-id row labels only when a set has <= this many genes

base_dir <- "WGCNA/eryne/Results/heatmaps"
mod_dir  <- file.path(base_dir, "module")
hub_dir  <- file.path(base_dir, "hubs")
dir.create(mod_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(hub_dir, showWarnings = FALSE, recursive = TRUE)

## VST MATRIX ------------------------------------------------------------------

vst <- as.matrix(read.csv("DeSeq2/eryne/Adjusted_data/eryne_vst_matrix.csv",
                          row.names = 1, check.names = FALSE))

## AVERAGE REPLICATES -> one column per isolate x timepoint --------------------

cols <- colnames(vst)
iso  <- sub("_.*", "", cols)                                   # E1 / Q5
hpi  <- as.numeric(sub(".*_([0-9]+)hpi_.*", "\\1", cols))      # 2,4,8,...
grp  <- paste0(iso, "_", hpi)

tps        <- sort(unique(hpi))
group_levs <- c(paste0("E1_", tps), paste0("Q5_", tps))
group_levs <- group_levs[group_levs %in% grp]

avg <- sapply(group_levs, function(g) rowMeans(vst[, grp == g, drop = FALSE]))
avg <- avg[, group_levs, drop = FALSE]
colnames(avg)  <- paste0(sub("_", " ", group_levs), "h")
gap_after      <- sum(startsWith(group_levs, "E1_"))           # gap between E1 | Q5

## HELPERS ---------------------------------------------------------------------

# robust read of the first column (gene_id) of a module/hub table
read_gene_ids <- function(f) {
  tb <- read.delim(f, header = FALSE, skip = 1, sep = "\t",
                   quote = "", fill = TRUE, stringsAsFactors = FALSE)
  gsub('^"|"$', '', trimws(tb[[1]]))
}

# draw + save one heatmap (tiff + rds + z-score csv) for a gene set
draw_heat <- function(genes, mod, title, dir, file_base) {
  genes <- intersect(genes, rownames(avg))
  mat   <- avg[genes, , drop = FALSE]
  mat   <- mat[apply(mat, 1, sd) > 0, , drop = FALSE]         # drop flat genes (z-score -> NaN)
  cat(sprintf("  %-9s genes used = %d\n", title, nrow(mat)))
  if (nrow(mat) < 2) { message("    too few genes - skipping"); return(invisible()) }

  z <- t(scale(t(mat)))                                       # row z-score = what the heatmap shows
  show_names <- nrow(z) <= name_cutoff

  ph <- pheatmap(z,
                 scale          = "none",                     # z already applied
                 cluster_rows   = TRUE,
                 cluster_cols   = FALSE,
                 show_rownames  = show_names,
                 fontsize_row   = if (show_names) 6 else 8,
                 gaps_col       = gap_after,
                 border_color   = NA,
                 main           = sprintf("EN%s - %s (%d genes) - z-score(VST)", mod, title, nrow(z)),
                 silent         = TRUE)

  h <- if (show_names) max(4, nrow(z) * 0.12) else 9
  tiff(file.path(dir, paste0(file_base, ".tiff")), width = 8, height = h,
       units = "in", res = 600, compression = "lzw", type = "cairo")
  grid.newpage(); grid.draw(ph$gtable); dev.off()

  saveRDS(ph, file.path(dir, paste0(file_base, ".rds")))
  write.csv(round(z, 4), file.path(dir, paste0(file_base, ".csv")))   # z-score values behind the heatmap

  # raw averaged VST (one column per isolate x timepoint, before z-scoring) -
  # not needed now, uncomment if you want the actual expression values too:
  # write.csv(round(mat, 4), file.path(dir, paste0(file_base, "_rawVST.csv")))
}

## PER-MODULE HEATMAPS ---------------------------------------------------------

for (mod in modules) {
  cat(sprintf("[%s]\n", mod))

  # 1. all module genes
  all_g <- read_gene_ids(paste0("WGCNA/eryne/Data/modules_genes/all_genes_", mod, "_eryne.tsv"))
  draw_heat(all_g, mod, "all genes", mod_dir, paste0(mod, "_vst_heatmap"))

  # 2. hub genes
  hub_g <- read_gene_ids(paste0("WGCNA/eryne/Data/modules_genes/hubs_", mod, "_eryne.tsv"))
  draw_heat(hub_g, mod, "hubs", hub_dir, paste0(mod, "_hubs_heatmap"))
}
