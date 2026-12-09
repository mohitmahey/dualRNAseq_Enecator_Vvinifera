# ============================================================================
# STEP 2.3 — Expression heatmap of the predicted Erysiphe effectors
# ============================================================================
# Pulls the predicted effectors (effectorp_02_annotate.R output) out of the VST matrix,
# averages replicates into one column per isolate x timepoint, z-scores each gene across
# those columns, and draws a clustered heatmap annotated by WGCNA module + effector type.
# Same conventions as WGCNA/scripts/module_vst_heatmap.R (pheatmap, z-score, TIFF + CSV).
#
# NB: the VST matrix is the WGCNA-filtered gene set (~5k genes), so only effectors that
# survived expression filtering appear here (165 of 225); the other 60 are low-expression.
#
# Requires: DeSeq2/eryne/Adjusted_data/eryne_vst_matrix.csv  (eryne DESeq2 script)
#           EffectorP/results/eryne_effector_proteins.csv    (effectorp_02_annotate.R)

rm(list = ls())
suppressMessages({ library(pheatmap); library(grid) })
setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis"))

out_dir <- "EffectorP/results/figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## DATA ------------------------------------------------------------------------
vst <- as.matrix(read.csv("DeSeq2/eryne/Adjusted_data/eryne_vst_matrix.csv",
                          row.names = 1, check.names = FALSE))
eff <- read.csv("EffectorP/results/all_effectors.csv")

# collapse to gene level (a gene may have >1 effector isoform); keep one label per gene
eff_gene <- eff[!duplicated(eff$gene_id), c("gene_id", "module", "effector_type")]
genes    <- intersect(eff_gene$gene_id, rownames(vst))
cat(sprintf("Effectors in VST matrix: %d of %d\n", length(genes), nrow(eff_gene)))
eff_gene <- eff_gene[match(genes, eff_gene$gene_id), ]

## AVERAGE REPLICATES -> one column per isolate x timepoint --------------------
cols <- colnames(vst)
iso  <- sub("_.*", "", cols)                              # E1 / Q5
hpi  <- as.numeric(sub(".*_([0-9]+)hpi_.*", "\\1", cols)) # 2,4,8,...
grp  <- paste0(iso, "_", hpi)
avg  <- sapply(unique(grp), function(g) rowMeans(vst[, grp == g, drop = FALSE]))

# order columns: E1 then Q5, each by ascending timepoint
hpi_order <- c(2, 4, 8, 12, 24, 48, 72, 96)
g_iso <- sub("_.*", "", colnames(avg))
g_hpi <- as.numeric(sub(".*_", "", colnames(avg)))
ord   <- order(factor(g_iso, levels = c("E1", "Q5")), match(g_hpi, hpi_order))
avg   <- avg[, ord]; g_iso <- g_iso[ord]; g_hpi <- g_hpi[ord]

## Z-SCORE the effector genes --------------------------------------------------
mat <- avg[genes, , drop = FALSE]
z   <- t(scale(t(mat)))                       # row z-score
z   <- z[stats::complete.cases(z), , drop = FALSE]   # drop any zero-variance rows
eff_gene <- eff_gene[match(rownames(z), eff_gene$gene_id), ]

## ANNOTATIONS -----------------------------------------------------------------
ann_col <- data.frame(Isolate = g_iso,
                      HPI     = factor(g_hpi, levels = hpi_order),
                      row.names = colnames(z))
ann_row <- data.frame(Module   = ifelse(is.na(eff_gene$module), NA, paste0("EN", eff_gene$module)),
                      Effector = eff_gene$effector_type,
                      row.names = rownames(z))

mods    <- sort(unique(eff_gene$module))
mod_col <- setNames(ifelse(mods %in% colors(), mods, "grey70"), paste0("EN", mods))  # WGCNA names = R colors
eff_lvls <- sort(unique(eff_gene$effector_type))
eff_col  <- setNames(RColorBrewer::brewer.pal(max(3, length(eff_lvls)), "Set2")[seq_along(eff_lvls)],
                     eff_lvls)
ann_colors <- list(
  Isolate  = c(E1 = "#1b9e77", Q5 = "#d95f02"),
  HPI      = setNames(colorRampPalette(c("#fff7bc", "#7f0000"))(length(hpi_order)), hpi_order),
  Module   = mod_col,
  Effector = eff_col)

## DRAW ------------------------------------------------------------------------
ph <- pheatmap(z,
               color            = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
               cluster_rows     = TRUE, cluster_cols = FALSE,
               gaps_col         = sum(g_iso == "E1"),
               show_rownames    = FALSE,                 # 165 rows -> labels unreadable
               annotation_col   = ann_col,
               annotation_row   = ann_row,
               annotation_colors = ann_colors,
               breaks           = seq(-2.5, 2.5, length.out = 101),
               main             = sprintf("Predicted Erysiphe effectors (n=%d) - VST z-score", nrow(z)),
               fontsize         = 9, silent = TRUE)

save_hm <- function(dev, file, ...) { dev(file, ...); grid.newpage(); grid.draw(ph$gtable); dev.off() }
save_hm(function(f, ...) tiff(f, width = 7, height = 9, units = "in", res = 600,
                              compression = "lzw", type = "cairo"),
        file.path(out_dir, "effector_heatmap.tiff"))
save_hm(function(f, ...) pdf(f, width = 7, height = 9),  file.path(out_dir, "effector_heatmap.pdf"))
save_hm(function(f, ...) png(f, width = 7, height = 9, units = "in", res = 200, type = "cairo"),
        file.path(out_dir, "effector_heatmap.png"))

# also export the z-score values shown
write.csv(data.frame(gene_id = rownames(z), eff_gene[, c("module", "effector_type")], z,
                     check.names = FALSE),
          file.path(out_dir, "effector_heatmap_zscores.csv"), row.names = FALSE)

cat("Wrote heatmap (tiff/pdf/png) + z-score CSV to", out_dir, "\n")
