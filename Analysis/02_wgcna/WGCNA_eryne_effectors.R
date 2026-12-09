## Effector-only WGCNA - Erysiphe necator

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis"))

rm(list = ls())
suppressPackageStartupMessages({
  library(WGCNA)
  library(tidyverse)
})

dir.create("WGCNA/eryne_effectors/Data",                 showWarnings = FALSE, 
           recursive = TRUE)
dir.create("WGCNA/eryne_effectors/Results",              showWarnings = FALSE,
           recursive = TRUE)
dir.create("WGCNA/eryne_effectors/Results/module_plots", showWarnings = FALSE,
           recursive = TRUE)
dir.create("WGCNA/eryne_effectors/Results/module_plots/hpi",     showWarnings = FALSE,
           recursive = TRUE)
dir.create("WGCNA/eryne_effectors/Results/module_plots/isolate", showWarnings = FALSE,
           recursive = TRUE)
dir.create("WGCNA/eryne_effectors/Figures",              showWarnings = FALSE,
           recursive = TRUE)

####### Load VST-normalized matrix saved from the WGCNA_eryne.R #####
norm <- read.csv("WGCNA/eryne/Data/exprGenes_normalized_eryne.csv", 
                 row.names = 1,
                 check.names = FALSE)
norm <- as.matrix(norm)   # rows = samples, cols = genes

#### Effector list: keep module-assigned effectors #####

# load all the effectors into eff variable
eff <- read.csv("EffectorP/results/all_effectors.csv", stringsAsFactors = FALSE)

#eff <- eff[!is.na(eff$module) & eff$module != "NA", ]
effector_ann <- tibble(
  gene_id             = eff$gene_id,
  product             = eff$product,
  effector_type       = eff$effector_type,
  #whole_genome_module = eff$module,
  #log2FC_Q5vsE1       = eff$log2FC_Q5vsE1,
  #padj_Q5vsE1         = eff$padj_Q5vsE1
)
message("Module-assigned effectors in list: ", nrow(effector_ann))

##### Subset effectors genes expressed in the normalized matrix ####
present <- intersect(effector_ann$gene_id, colnames(norm))

# missing represents the effetcors not present in normalized counts
missing <- setdiff(effector_ann$gene_id, colnames(norm))
if (length(missing) > 0)
  message("Effectors not found in normalized matrix (dropped ", length(missing), "): ",
          paste(missing, collapse = ", "))

# subsetting the expression and effector data
gene_count   <- norm[, present, drop = FALSE]     # samples x effectors
effector_ann <- effector_ann %>% filter(gene_id %in% present)

#### Metadata aligned to matrix rownames by Sample ID ####
# load in the metadata
metadata <- read.csv("../metadata/eryne_metadata.csv", check.names = TRUE)

# sanity check to see if we are missing a sample
stopifnot(all(rownames(gene_count) %in% metadata$Sample_IDs))
metadata <- metadata[match(rownames(gene_count), metadata$Sample_IDs), ]
stopifnot(identical(as.character(metadata$Sample_IDs), rownames(gene_count)))

# making isolate and HPI as factors
metadata$Isolate <- factor(metadata$Isolate, levels = c("E1", "Q5"))
metadata$Hours.post.inoculation <- factor(metadata$Hours.post.inoculation,
                                          levels = c(2,4,8,12,24,48,72,96))

str(metadata)
#### goodSamplesGenes sanity ####
gsg <- goodSamplesGenes(gene_count, verbose = 0)
if (!gsg$allOK) {
  gene_count   <- gene_count[gsg$goodSamples, gsg$goodGenes]
  effector_ann <- effector_ann %>% filter(gene_id %in% colnames(gene_count))
  metadata     <- metadata[gsg$goodSamples, ]
}
nSamples <- nrow(gene_count)
nGenes   <- ncol(gene_count)
message("Effector matrix: ", nSamples, " samples x ", nGenes, " effector genes")

write.csv(gene_count, "WGCNA/eryne_effectors/Data/effector_expr_matrix.csv", quote = FALSE)

# ---- Soft threshold power (small-N: R^2 0.9 may be unreachable) ----
powers <- c(1:10, seq(12, 24, by = 2))
sft <- pickSoftThreshold(gene_count, powerVector = powers, networkType = "signed",
                         verbose = 0)
write.csv(sft$fitIndices, "WGCNA/eryne_effectors/Results/power_table_effectors.csv",
          row.names = FALSE)

tiff("WGCNA/eryne_effectors/Results/soft_power_effectors.tiff", width = 12, height = 9,
     units = "in", res = 600, compression = "lzw", type = "cairo")
par(mfrow = c(1, 2)); cex1 <- 0.9
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology R^2",
     type = "n", main = "Scale independence (effectors)")
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     labels = powers, cex = cex1, col = "red"); abline(h = 0.90, col = "red")
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity (effectors)")
text(sft$fitIndices[,1], sft$fitIndices[,5], labels = powers, cex = cex1, col = "red")
dev.off()

# softpower of 12 selected
softPower <- 12

message("WGCNA raw suggestion: ", sft$powerEstimate,
        " | negative-slope pick used: softPower = ", softPower)

#### Signed network + TOM ####
adjacency <- adjacency(gene_count, power = softPower, type = "signed")
TOM       <- TOMsimilarity(adjacency, TOMType = "signed")
dissTOM   <- 1 - TOM
geneTree  <- hclust(as.dist(dissTOM), method = "average")


tiff("WGCNA/eryne_effectors/Results/gene_clustering_eryne.tiff", width = 12, 
     height = 9,
     units = "in", res = 600, compression = "lzw", type = "cairo")
plot(geneTree, xlab = "", sub = "",
     main = "Erynne: Gene clustering on TOM-based dissimilarity",
     labels = FALSE, hang = 0.04)
dev.off()

# ---- Module detection ----
minModuleSize <- 1
dynamicMods   <- cutreeDynamic(dendro = geneTree, distM = dissTOM,
                               deepSplit = 2, pamRespectsDendro = FALSE,
                               minClusterSize = minModuleSize)
dynamicColors <- labels2colors(dynamicMods)
write.table(table(dynamicColors), "WGCNA/eryne_effectors/Data/tb_dynamic_colors_eryne.tsv", 
            row.names = FALSE)

#### Module eigengenes and merging #####
MEList <- moduleEigengenes(gene_count, colors = dynamicColors)
MEs    <- MEList$eigengenes

MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method = "average")

tiff("WGCNA/eryne_effectors/Results/module_clustering_eryne.tiff", width = 12,
     height = 9,
     units = "in", res = 600, compression = "lzw", type = "cairo")
plot(METree, main = "Erynne: Clustering of module eigengenes",
     xlab = "", sub = "")
abline(h = 0.15, col = "red")
dev.off()


# ---- Merge close modules ----
MEDissThres <- 0.15
merge        <- mergeCloseModules(gene_count, dynamicColors,
                                  cutHeight = MEDissThres, verbose = 0)
mergedColors <- merge$colors
mergedMEs    <- merge$newMEs
names(mergedColors) <- colnames(gene_count)
write.table(table(mergedColors),
            "WGCNA/eryne_effectors/Data/tb_merged_colors_effectors.tsv", row.names = FALSE)
message("Effector modules: ", paste(names(table(mergedColors)),
        table(mergedColors), sep = "=", collapse = "  "))

for (dev in c("png", "pdf")) {
  f <- paste0("WGCNA/eryne_effectors/Figures/dendrogram_final_effectors.", dev)
  if (dev == "png") png(f, width = 12, height = 9, units = "in", res = 600, type = "cairo")
  else              cairo_pdf(f, width = 12, height = 9)
  plotDendroAndColors(geneTree, mergedColors, "Merged effector modules",
                      dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
  dev.off()
}

MEs0     <- moduleEigengenes(gene_count, mergedColors)$eigengenes
MEs      <- orderMEs(MEs0)
modNames <- substring(names(MEs), 3)

#### Module-trait correlation (HPI + Isolate) ####
traitData <- metadata %>%
  dplyr::select(Hours.post.inoculation, Isolate) %>%
  mutate(across(everything(), ~ as.numeric(as.factor(.x)))) %>%
  dplyr::rename("Hours post inoculation" = Hours.post.inoculation)

moduleTraitCor    <- cor(MEs, traitData, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

pdf("WGCNA/eryne_effectors/Results/heat_map_Trait_effectors.pdf", width = 7, height = 9)
par(mar = c(8, 10, 3, 2))
labeledHeatmap(Matrix = moduleTraitCor, xLabels = names(traitData),
               yLabels = names(MEs), ySymbols = names(MEs), colorLabels = FALSE,
               colors = blueWhiteRed(50), textMatrix = textMatrix,
               setStdMargins = FALSE, cex.text = 0.8, zlim = c(-1, 1),
               main = "Effector modules: trait relationships")
dev.off()

#### Per-module eigengene plots (temporal wave, shaped by isolate) ####
hpi_levels  <- c("2","4","8","12","24","48","72","96")
Modules_Cor <- MEs %>% as.data.frame() %>%
  tibble::rownames_to_column("Sample") %>%
  bind_cols(metadata %>% dplyr::select(Isolate, Hours.post.inoculation))

names(MEs) # for naming all the modules

me_cols <-names(MEs) 
Modules_long <- Modules_Cor %>%
  tidyr::pivot_longer(all_of(me_cols), names_to = "Modules", values_to = "Eigenvalues") %>%
  mutate(Hours.post.inoculation = factor(Hours.post.inoculation, levels = hpi_levels))

for (mod in me_cols) {
  mod_name <- sub("^ME", "", mod)
  plot_df  <- Modules_long %>% filter(Modules == mod)

  # (1) HPI view: eigengene wave coloured by timepoint, shaped by isolate
  me_hpi <- ggplot(plot_df, aes(x = Hours.post.inoculation, y = Eigenvalues,
                           fill = Hours.post.inoculation, col = Hours.post.inoculation)) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    ggforce::geom_sina(aes(shape = Isolate), alpha = 0.7, size = 2.5) +
    scale_fill_viridis_d() + scale_color_viridis_d() +
    scale_shape_manual(values = c("E1" = 16, "Q5" = 17)) +
    theme_classic(base_size = 14) +
    theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = mod, x = "Hours post inoculation", y = "Eigengene value",
         fill = "HPI", color = "HPI", shape = "Isolate")
  ggsave(paste0("WGCNA/eryne_effectors/Results/module_plots/hpi/", mod_name, "_eigenvalues.png"),
         me_hpi, width = 8, height = 6, units = "in", dpi = 600)


  # (2) Isolate view: E1 vs Q5 dodged over timepoints (mirrors the red-module plot)
  me_iso <- ggplot(plot_df, aes(x = Hours.post.inoculation, y = Eigenvalues,
                                colour = Isolate, fill = Isolate)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.5) +
    geom_boxplot(alpha = 0.25, outlier.shape = NA,
                 position = position_dodge(0.8), width = 0.6) +
    ggforce::geom_sina(aes(shape = Isolate), alpha = 0.8, size = 2.5,
                       position = position_dodge(0.8)) +
    stat_summary(fun = mean, geom = "line", aes(group = Isolate),
                 position = position_dodge(0.8), linewidth = 1) +
    stat_summary(fun = mean, geom = "point", shape = 18, size = 4,
                 position = position_dodge(0.8)) +
    scale_colour_manual(values = c(E1 = "#1b9e77", Q5 = "#d95f02")) +
    scale_fill_manual(values = c(E1 = "#1b9e77", Q5 = "#d95f02")) +
    scale_shape_manual(values = c(E1 = 16, Q5 = 17)) +
    theme_classic(base_size = 14) +
    theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = mod, x = "Hours post inoculation", y = "Module eigengene value",
         shape = "Isolate")
  ggsave(paste0("WGCNA/eryne_effectors/Results/module_plots/isolate/", mod_name, "_eigenvalues.png"),
         me_iso, width = 13, height = 6, units = "in", dpi = 600)
 }

# ---- Gene-level membership + connectivity + trait significance ----
geneModuleMembership <- as.data.frame(cor(gene_count, MEs, use = "p"))
names(geneModuleMembership) <- paste0("MM", modNames)

HPI_num <- as.numeric(as.character(metadata$Hours.post.inoculation))
iso_bin <- ifelse(metadata$Isolate == "Q5", 1, 0)
GS.HPI     <- as.numeric(cor(gene_count, HPI_num, use = "p"))
GS.Isolate <- as.numeric(cor(gene_count, iso_bin, use = "p"))

own_kME     <- numeric(ncol(gene_count))
own_kWithin <- numeric(ncol(gene_count))
for (i in seq_len(ncol(gene_count))) {
  mc <- mergedColors[i]
  own_kME[i] <- geneModuleMembership[i, match(mc, modNames)]
  inmod <- which(mergedColors == mc)
  own_kWithin[i] <- sum(adjacency[i, inmod]) - adjacency[i, i]   # drop self-edge
}

membership <- tibble(
  gene_id         = colnames(gene_count),
  effector_module = unname(mergedColors),
  kME             = own_kME,
  kWithin         = own_kWithin,
  GS.HPI          = GS.HPI,
  GS.Isolate      = GS.Isolate
) %>%
  left_join(effector_ann, by = "gene_id") %>%
  dplyr::select(gene_id, product, effector_type, 
                effector_module, kME, kWithin, GS.HPI, GS.Isolate) %>%
  arrange(effector_module, desc(kWithin))

write.csv(membership, "WGCNA/eryne_effectors/Data/effector_module_membership.csv",
          row.names = FALSE)
message("Membership table rows: ", nrow(membership))

for (mod in unique(membership$effector_module)) {
  hub <- membership %>% filter(effector_module == mod) %>% arrange(desc(kWithin))
  write.csv(hub, paste0("WGCNA/eryne_effectors/Data/hub_effectors_", mod, ".csv"),
            row.names = FALSE)
}

##### Temporal heatmap: mean VST per isolate x timepoint, rows = effectors #####
# Side-by-side E1 | Q5 panels sharing rows. z-score is computed per gene across both isolates.

suppressPackageStartupMessages(library(pheatmap))

hpi        <- as.character(metadata$Hours.post.inoculation)
iso        <- as.character(metadata$Isolate)
tp_levels  <- c("2","4","8","12","24","48","72","96")
iso_levels <- c("E1","Q5")

# genes x 16 : columns ordered E1(2..96h) then Q5(2..96h)
grid_cols <- expand.grid(tp = tp_levels, iso = iso_levels, stringsAsFactors = FALSE)

# averaging the expression across the replicates
mean_mat  <- sapply(seq_len(nrow(grid_cols)), function(k) {
  sel <- iso == grid_cols$iso[k] & hpi == grid_cols$tp[k]
  colMeans(gene_count[sel, , drop = FALSE])
})

colnames(mean_mat) <- paste(grid_cols$iso, grid_cols$tp, sep = "_")

ord <- membership$gene_id[membership$gene_id %in% rownames(mean_mat)]
mat <- mean_mat[ord, ]
mat_z <- t(scale(t(mat)))            # pooled per-gene z-score over both isolates
mat_z[is.na(mat_z)] <- 0            # zero-variance rows -> neutral

# module kept only for row gaps (no color bar, no legend)
mod_ord <- membership$effector_module[match(ord, membership$gene_id)]
ann_row <- data.frame(
  module = mod_ord,
  type   = membership$effector_type[match(ord, membership$gene_id)],
  row.names = ord
)
mod_cols <- unique(mod_ord)
mod_pal  <- setNames(ifelse(mod_cols %in% colors(), mod_cols, "grey70"), mod_cols)

iso_lab <- c(E1 = "EnFRAME01", Q5 = "BPPQ.5")   # display names only
ann_col <- data.frame(Isolate = factor(iso_lab[grid_cols$iso], levels = iso_lab),
                      row.names = colnames(mat_z))
iso_pal  <- setNames(c("#1b9e77", "#d95f02"), iso_lab)

# Explicit high-contrast palette for effector type (pheatmap defaults are too pale).
type_ref <- c("Apoplastic effector"             = "#1f78b4",  # blue
              "Cytoplasmic effector"            = "#e31a1c",  # red
              "Cytoplasmic/apoplastic effector" = "#33a02c",  # green
              "Apoplastic/cytoplasmic effector" = "#6a3d9a")  # purple
type_pal <- type_ref[intersect(names(type_ref), unique(ann_row$type))]

# ---- Export the plotted matrix as CSV (per-gene z-scores + row annotation) ----
heatmap_csv <- data.frame(gene_id = ord,
                          module  = mod_ord,
                          type    = ann_row$type,
                          mat_z, check.names = FALSE, row.names = NULL)
write.csv(heatmap_csv, "WGCNA/eryne_effectors/Data/effector_temporal_heatmap.csv",
          row.names = FALSE)
saveRDS(heatmap_csv, "WGCNA/eryne_effectors/Data/effector_temporal_heatmap.rds")

ph <- pheatmap(mat_z,
               scale = "none",                       # already pooled-z-scored
               cluster_cols = FALSE,
               cluster_rows = FALSE,
               annotation_row = ann_row,
               annotation_col = ann_col,
               annotation_colors = list(module = mod_pal, type = type_pal, 
                                        Isolate = iso_pal),
               annotation_legend = TRUE,
               show_rownames = FALSE,
               labels_col = rep(paste0(tp_levels, "h"), length(iso_levels)),
               gaps_row = cumsum(rle(as.character(mod_ord))$lengths),
               gaps_col = length(tp_levels),
               fontsize = 20,
               color = colorRampPalette(c("#2166AC","white","#B2182B"))(50),
               silent = TRUE)

png("WGCNA/eryne_effectors/Results/effector_temporal_heatmap.png",
    width = 12, height = 12, units = "in", res = 600, type = "cairo",
    family = "Times New Roman")
grid::grid.newpage(); grid::grid.draw(ph$gtable); dev.off()

cairo_pdf("WGCNA/eryne_effectors/Results/effector_temporal_heatmap.pdf",
          width = 12, height = 12, family = "Times New Roman")
grid::grid.newpage(); grid::grid.draw(ph$gtable); dev.off()

# ---- Save snapshot ----
save(gene_count, mergedColors, MEs, mergedMEs, metadata, TOM, adjacency,
     geneModuleMembership, membership, effector_ann,
     file = "WGCNA/eryne_effectors/Data/wgcna_effectors.RData")
message("Effector WGCNA complete. Outputs under WGCNA/eryne_effectors/")

