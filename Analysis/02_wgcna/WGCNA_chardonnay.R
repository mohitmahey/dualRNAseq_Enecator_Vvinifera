## WGCNA Analysis - Chardonnay
setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis"))

# Packages ----
rm(list = ls())

# loadin TOM, gene counts so we dont have to do it again
load("WGCNA/chardonay/Data/wgcna_results_chardonnay.RData")
library(WGCNA, quietly = TRUE)
library(tidyverse)
library(DESeq2)
library(topGO)
library(ggrepel)
library(broom)
library(emmeans)

# Load data ----
raw_counts <- read.csv("DeSeq2/chardonay/Adjusted_data/chardonay_adjusted_counts.csv",
                       row.names = 1,check.names = FALSE)

genes_input <- as.matrix(raw_counts)

metadata <- read.csv("../metadata/chardonay_metadata.csv")

metadata$Isolate <- factor(metadata$Isolate, levels = c("E1", "Q5", "water"),
                           labels = c("EnFRAME01", "BPPQ.5", "water"))   # rename isolates; EnFRAME01 stays the reference level
metadata$Hours.post.inoculation <- as.factor(metadata$Hours.post.inoculation)
metadata$Replicates <- as.factor(metadata$Replicates)
metadata$treatment <- as.factor(metadata$treatment)

str(metadata)
View(metadata)

# Normalization (DESeq2) ----
dds <- DESeqDataSetFromMatrix(round(genes_input),
                              metadata,
                              design = ~ Hours.post.inoculation + Isolate)

dds <- estimateSizeFactors(dds)
idx <- rowSums(counts(dds, normalized = TRUE) >= 10) >= 3
dds <- dds[idx, ]
dds <- varianceStabilizingTransformation(dds)

gene_count <- assay(dds) %>% t()
gene_count[1:5, 1:5]

dir.create("WGCNA/chardonay/Data/", showWarnings = FALSE, recursive = TRUE)
write.csv(gene_count, "WGCNA/chardonay/Data/exprGenes_normalized_chardonnay.csv", quote = FALSE)

# PCA ----
# extract PCA data
pcaData <- plotPCA(dds, intgroup = c("Isolate", "Hours.post.inoculation"),
                   returnData = TRUE)

pcaData$hpi     <- factor(pcaData$Hours.post.inoculation, 
                          levels = c(2, 4, 8, 12, 24, 48, 72, 96))
pcaData$isolate <- factor(pcaData$Isolate, levels = c("EnFRAME01", "BPPQ.5", "water"))

pct_var <- round(100 * attr(pcaData, "percentVar"), 2)
x_lab   <- paste0("PC1: ", pct_var[1], "% variance")
y_lab   <- paste0("PC2: ", pct_var[2], "% variance")
pcaData$label_text <- pcaData$Hours.post.inoculation

pca_base <- ggplot(pcaData, aes(x = PC1, y = PC2,
                                color = Hours.post.inoculation ,
                                shape =Isolate)) +
 # scale_alpha_manual(values = c("Treated" = 1.0, "Un-treated" = 0.5)) +
  geom_point(size = 6 ) +
  theme_minimal(base_size = 15) +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        legend.key.spacing.y = unit(0.4, "cm")) +
  labs(
    x = paste0("PC1: ", round(100*attr(pcaData, "percentVar")[1], 2), "% variance"),
    y = paste0("PC2: ", round(100*attr(pcaData, "percentVar")[2], 2), "% variance"),
  ) +
  scale_color_brewer(palette = "Dark2") +
  scale_shape_manual(values = c("water" = 5, "EnFRAME01" = 17, "BPPQ.5" = 4))

plot_labeled <- pca_base + geom_text(aes(label = label_text), vjust = -0.8, size = 3.5)
plot_nolabel <- pca_base

print(plot_labeled)
print(plot_nolabel)

dir.create("WGCNA/chardonay/Figures", showWarnings = FALSE, recursive = TRUE)
ggsave("WGCNA/chardonay/Figures/PCA_plot_v2.png", plot_labeled,
       width = 12, height = 9, units = "in", dpi = 600, bg = "white")

ggsave("WGCNA/chardonay/Figures/PCA_plot_nolabel_v2.png", plot_nolabel,
         width = 12, height = 9, units = "in", dpi = 600, bg = "white")

# Outlier removal ----
gsg <- goodSamplesGenes(gene_count, verbose = 3)
gsg$allOK

dir.create("WGCNA/chardonay/Results", showWarnings = FALSE, recursive = TRUE)

sampleTree <- hclust(dist(gene_count), method = "average")
png("WGCNA/chardonay/Figures/sample_clustering_chardonnay.png", width = 8, height = 6,
    units = "in", res = 600, type = "cairo", bg = "white")
par(cex = 0.6); par(mar = c(0, 4, 2, 0))
plot(sampleTree, main = "Chardonnay: Sample clustering to detect outliers",
     sub = "", xlab = "" , cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
abline(h = 190, col = "red")   # adjust cutHeight after inspecting the plot
dev.off()

# Adjust cutHeight after looking at the tiff above
cutHeight_chardonnay <- 190
clust <- cutreeStatic(sampleTree, cutHeight = cutHeight_chardonnay, minSize = 1)
table(clust)

keepSamples <- (clust == 1)
gene_count  <- gene_count[keepSamples, ]
nGenes   <- ncol(gene_count)
nSamples <- nrow(gene_count)

# both row count and order match the dendrogram exactly
if ("Sample_IDs" %in% colnames(metadata))
  metadata <- metadata %>% column_to_rownames("Sample_IDs")
  metadata <- metadata[rownames(gene_count), , drop = FALSE]

sampleTree2 <- hclust(dist(gene_count), method = "average")

# Only show these traits in the dendrogram heatmap
traitSel <- metadata %>%
  dplyr::select(Hours.post.inoculation, treatment, Isolate)

traitColors <- numbers2colors(
  traitSel %>% mutate(across(everything(), ~ as.numeric(as.factor(.x)))),
  signed = FALSE
)

png("WGCNA/chardonay/Figures/sample_trait_dendrogram_chardonnay.png", width = 12, height = 9,
    units = "in", res = 600, type = "cairo", bg = "white")
plotDendroAndColors(sampleTree2, traitColors,
                    groupLabels = names(traitSel),
                    main = "Chardonnay: Sample dendrogram and trait heatmap")
dev.off()

# Soft threshold power ----

powers <- c(1:10, seq(12, 24, by = 2))
sft <- pickSoftThreshold(gene_count, powerVector = powers, verbose = 5)
write.csv(sft$fitIndices, "WGCNA/chardonay/Results/power_table_chardonnay.csv")

png("WGCNA/chardonay/Figures/soft_power_chardonnay.png", width = 12, height = 9,
    units = "in", res = 600, type = "cairo", bg = "white")
par(mfrow = c(1, 2))
cex1 <- 0.9
plot(sft$fitIndices[, 1],
     -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology R^2", type = "n",
     main = "Scale independence")
text(sft$fitIndices[, 1],
     -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, cex = cex1, col = "red")
abline(h = 0.90, col = "red")
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity", type = "n",
     main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5],
     labels = powers, cex = cex1, col = "red")
dev.off()

# SET SOFT POWER after inspecting the tiff above
softPower <- 12

# Network construction ----

adjacency <- adjacency(gene_count, power = softPower, type = "signed")
TOM       <- TOMsimilarity(adjacency, TOMType = "signed")
dissTOM   <- 1 - TOM

geneTree <- hclust(as.dist(dissTOM), method = "average")

# Module detection ----
minModuleSize <- 30
dynamicMods   <- cutreeDynamic(dendro = geneTree, distM = dissTOM,
                               deepSplit = 2, pamRespectsDendro = FALSE,
                               minClusterSize = minModuleSize)
dynamicColors <- labels2colors(dynamicMods)
write.table(table(dynamicColors), "WGCNA/chardonay/Results/number_genes_in_module.tsv",
            row.names = FALSE)

# Module eigengenes and merging ----
MEList <- moduleEigengenes(gene_count, colors = dynamicColors)
MEs    <- MEList$eigengenes

MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method = "average")

png("WGCNA/chardonay/Figures/module_clustering_chardonnay.png", width = 12, height = 9,
    units = "in", res = 600, type = "cairo", bg = "white")
plot(METree, main = "Chardonnay: Clustering of module eigengenes",
     xlab = "", sub = "")
abline(h = 0.15, col = "red")
dev.off()

MEDissThres <- 0.15

merge        <- mergeCloseModules(gene_count, dynamicColors,
                                  cutHeight = MEDissThres, verbose = 3)
mergedColors <- merge$colors
mergedMEs    <- merge$newMEs
write.table(table(mergedColors), "WGCNA/chardonay/Results/number_genes_after_merged_module.tsv",
            row.names = FALSE)

png("WGCNA/chardonay/Figures/dendrogram_final_chardonnay.png", width = 12, height = 9,
    units = "in", res = 600, type = "cairo", bg = "white")
plotDendroAndColors(geneTree, mergedColors,
                    "Merged Modules",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()


# Module-trait association ----
MEs0 <- moduleEigengenes(gene_count, mergedColors)$eigengenes
MEs  <- orderMEs(MEs0)

# Convert selected trait columns to numeric for correlation
traitData <- metadata %>%
  dplyr::select(Hours.post.inoculation, Isolate) %>%
  mutate(across(everything(), ~ as.numeric(as.factor(.x))),
         Infected_vs_water = as.numeric(metadata$Isolate %in% c("EnFRAME01", "BPPQ.5")))

moduleTraitCor    <- cor(MEs, traitData, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)

textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

pdf("WGCNA/chardonay/Figures/heat_map_Trait_chardonnay.pdf", width = 9, height = 20)
par(mar = c(8, 16.5, 3, 2))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(traitData),
               yLabels = names(MEs),
               ySymbols = sub("^ME", "VV", names(MEs)),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.6, zlim = c(-1, 1),
               main = expression(italic("Vitis vinifera") * " (Chardonnay): Module-trait relationships"))
dev.off()

# making heatmap without hpi

traitData <- metadata %>%
  dplyr::select(Isolate) %>%
  mutate(across(everything(), ~ as.numeric(as.factor(.x))),
         Infected_vs_water = as.numeric(metadata$Isolate %in% c("EnFRAME01", "BPPQ.5")))

moduleTraitCor    <- cor(MEs, traitData, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(MEs))

textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)


pdf("WGCNA/chardonay/Figures/heat_map_Trait_chardonnay_nohpi.pdf", width = 9, height = 20)
par(mar = c(8, 16.5, 3, 2))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(traitData),
               yLabels = names(MEs),
               ySymbols = sub("^ME", "VV", names(MEs)),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.6, zlim = c(-1, 1),
               main = expression(italic("Vitis vinifera") * " (Chardonnay): Module-trait relationships"))
dev.off()

# Module eigenvalue plots ----
# EDIT after inspecting the module-trait heatmap.
hpi_modules     <- c("darkgreen", "cyan","blue","orangered4",
                      "orange","yellowgreen","plum","skyblue2")


isolate_modules <- c("antiquewhite4","darkturquoise","green")                              # EDIT

modules_of_interest <- paste0("ME", c(hpi_modules, isolate_modules))

# Keep sample IDs so each point on the eigenvalue plot can be traced back
Modules_Cor <- MEs0 %>%
  as.data.frame() %>%
  dplyr::select(all_of(modules_of_interest)) %>%
  tibble::rownames_to_column("Sample") %>%
  bind_cols(metadata)

Modules_Cor_long <- Modules_Cor %>%
  gather(all_of(modules_of_interest), key = "Modules", value = "Eigenvalues") %>%
  mutate(Hours.post.inoculation = as.factor(Hours.post.inoculation),
         Isolate = as.factor(Isolate))

dir.create("WGCNA/chardonay/Figures/module_Boxplots/hpi",     showWarnings = FALSE, recursive = TRUE)
dir.create("WGCNA/chardonay/Figures/module_Boxplots/isolate", showWarnings = FALSE, recursive = TRUE)

hpi_levels <- c("2", "4", "8", "12", "24", "48", "72", "96")
hpi_cols   <- c("#474747", "#E1BD91", "#A3C6E0", "#7FB9A1", "#F1EBAE", "#7398BF", "#D1947D", "#CDA6BB")   # Okabe-Ito pastel (35% less saturated, 28% lighter)
iso_cols   <- c(EnFRAME01 = "#83B8A3", BPPQ.5 = "#D4957F", water = "#9C9ABA")   # pastel of #1B9E77 / #D95F02 / #7570B3 (35% less saturated, 28% lighter)
iso_shapes <- c(EnFRAME01 = 16, BPPQ.5 = 17, water = 15)

# HPI-driven modules: color by HPI (Okabe-Ito pastel)
for (mod in paste0("ME", hpi_modules)) {
  mod_name <- sub("^ME", "", mod)

  plot_df <- Modules_Cor_long %>%
    filter(Modules == mod) %>%
    mutate(Hours.post.inoculation = factor(Hours.post.inoculation, levels = hpi_levels))

  p <- ggplot(plot_df, aes(x = Hours.post.inoculation, y = Eigenvalues,
                            fill = Hours.post.inoculation, col = Hours.post.inoculation)) +
    geom_boxplot(alpha = 0.3,outlier.shape = NA) +
    ggforce::geom_sina(aes(shape = Isolate), alpha = 0.7, size = 2.5) +
    scale_fill_manual(values  = hpi_cols) +
    scale_color_manual(values = hpi_cols) +
    scale_shape_manual(values = iso_shapes) +
    theme_minimal(base_size = 44, base_family = "Times New Roman") +
    theme(legend.position = "right",
          plot.title  = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("VV", mod_name),
         x = "Hours post inoculation", y = "Eigengene value",
         fill = "HPI", color = "HPI", shape = "Isolate")

  ggsave(paste0("WGCNA/chardonay/Figures/module_Boxplots/hpi/", mod_name, "_eigenvalues.pdf"), p,
         width = 15, height = 8, device = cairo_pdf)
  ggsave(paste0("WGCNA/chardonay/Figures/module_Boxplots/hpi/", mod_name, "_eigenvalues.png"), p,
         width = 15, height = 8, dpi = 600, bg = "white")
}

# Isolate-driven modules: color by Isolate (EnFRAME01 / BPPQ.5 / water)
for (mod in paste0("ME", isolate_modules)) {
  mod_name <- sub("^ME", "", mod)

  plot_df <- Modules_Cor_long %>%
    filter(Modules == mod) %>%
    mutate(Hours.post.inoculation = factor(Hours.post.inoculation, levels = hpi_levels))

  p_iso <- ggplot(plot_df, aes(x = Hours.post.inoculation, y = Eigenvalues,
                               fill = Isolate, col = Isolate)) +
    geom_boxplot(aes(color = after_scale(alpha(colour, 0.6))),
                 alpha = 0.1, linewidth = 0.3, outlier.shape = NA,
                 position = position_dodge(0.8), width = 0.6) +
    # geom_point(aes(shape = Isolate), alpha = 0.1, size = 2.5,
    #            position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.15)) +
    stat_summary(aes(group = Isolate), fun = median, geom = "line", linewidth = 3,
                 position = position_dodge(0.8)) +
    scale_fill_manual(values  = iso_cols) +
    scale_color_manual(values = iso_cols) +
    #scale_shape_manual(values = iso_shapes) +
    theme_minimal(base_size = 44, base_family = "Times New Roman") +
    theme(legend.position = "right",
          panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          plot.title   = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("VV", mod_name),
         x = "Hours post inoculation", y = "Eigengene value",
         fill = "Isolate", color = "Isolate")

  ggsave(paste0("WGCNA/chardonay/Figures/module_Boxplots/isolate/", mod_name, "_eigenvalues.pdf"), p_iso,
         width = 15, height = 8, device = cairo_pdf)
  ggsave(paste0("WGCNA/chardonay/Figures/module_Boxplots/isolate/", mod_name, "_eigenvalues.png"), p_iso,
         width = 15, height = 8, dpi = 600, bg = "white")
}

##### Module statistics: water vs isolates (two-way ANOVA + emmeans, BH) ####
# Per module: Eigenvalues ~ Isolate * HPI, Isolate = EnFRAME01 / BPPQ.5 / water
#   at each HPI, each isolate is contrasted against water (Dunnett-type, trt.vs.ctrl)
#   16 contrasts per module, BH-corrected -> coloured brackets + stars
library(emmeans)
dir.create("WGCNA/chardonay/Figures/module_stats", showWarnings = FALSE, recursive = TRUE)

stars <- function(p) as.character(symnum(p, corr = FALSE, na = FALSE,
                   cutpoints = c(0, .001, .01, .05, 1), symbols = c("***","**","*","")))
# brackets/stars use the saturated parents of the pastel iso_cols: same hue, readable as thin lines
br_cols <- c(EnFRAME01 = "#1B9E77", BPPQ.5 = "#D95F02")
iso_order <- c("EnFRAME01", "BPPQ.5", "water")
dodge <- 0.8
off   <- c(EnFRAME01 = -dodge/3, BPPQ.5 = 0, water = dodge/3)   # centres of the 3 dodged boxes
anova_all <- list(); cmp_all <- list()

for (mod in paste0("ME", isolate_modules)) {
  mod_name <- sub("^ME", "", mod)
  d <- Modules_Cor_long %>% filter(Modules == mod) %>%
    mutate(HPI     = factor(Hours.post.inoculation, levels = hpi_levels),
           Isolate = factor(Isolate, levels = iso_order))
  fit <- aov(Eigenvalues ~ Isolate * HPI, data = d)
  rng <- diff(range(d$Eigenvalues))
  hpi_top <- d %>% group_by(HPI) %>% summarise(ymax = max(Eigenvalues), .groups = "drop")

  a <- summary(fit)[[1]]
  anova_all[[mod]] <- data.frame(Module = mod, Term = trimws(rownames(a))[1:3],
                                 Df = a$Df[1:3], F = a$`F value`[1:3], p = a$`Pr(>F)`[1:3])

  cmp <- as.data.frame(contrast(emmeans(fit, ~ Isolate | HPI), method = "trt.vs.ctrl",
                                ref = which(iso_order == "water"), adjust = "none"))
  cmp$p.adj_BH <- p.adjust(cmp$p.value, "BH")        # BH over the 16 tests of this module
  cmp$Isolate  <- sub(" - water", "", cmp$contrast)
  cmp_all[[mod]] <- cbind(Module = mod, cmp)

  # lower bracket: water vs BPPQ.5 (adjacent boxes); upper: water vs EnFRAME01 (outer boxes)
  br <- cmp %>% left_join(hpi_top, by = "HPI") %>%
    mutate(label = stars(p.adj_BH)) %>% filter(label != "") %>%
    mutate(x  = as.numeric(HPI),
           x1 = x + off[["water"]],
           x2 = x + ifelse(Isolate == "BPPQ.5", off[["BPPQ.5"]], off[["EnFRAME01"]]),
           y  = ymax + ifelse(Isolate == "BPPQ.5", 0.06, 0.17) * rng,
           ytick = y - 0.03 * rng, xm = (x1 + x2) / 2)
  br_path <- br %>% rowwise() %>%
    reframe(id = paste(HPI, Isolate), Isolate = Isolate,
            x = c(x1, x1, x2, x2), y = c(ytick, y, y, ytick))

  # one bracket + star layer per isolate, drawn in that isolate's colour
  # (a second colour scale is not possible here, so colour is set per layer)
  sig_layers <- lapply(names(br_cols), function(iso) list(
    geom_path(data = filter(br_path, Isolate == iso), aes(x = x, y = y, group = id),
              inherit.aes = FALSE, colour = br_cols[[iso]], linewidth = 0.8, linejoin = "mitre"),
    geom_text(data = filter(br, Isolate == iso), aes(x = xm, y = y, label = label),
              inherit.aes = FALSE, colour = br_cols[[iso]],
              vjust = 0.3, size = 9, family = "Arial")   # Arial stars: plainer than Times
  ))

  p_stat <- ggplot(d, aes(x = HPI, y = Eigenvalues, fill = Isolate, col = Isolate)) +
    geom_boxplot(aes(color = after_scale(alpha(colour, 0.6))),
                 alpha = 0.1, linewidth = 0.3, outlier.shape = NA,
                 position = position_dodge(dodge), width = 0.6) +
    stat_summary(aes(group = Isolate), fun = median, geom = "line", linewidth = 3,
                 position = position_dodge(dodge)) +
    sig_layers +
    scale_fill_manual(values  = iso_cols) +
    scale_color_manual(values = iso_cols) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.28))) +
    theme_minimal(base_size = 44, base_family = "Times New Roman") +
    theme(legend.position = "right",
          panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
          panel.grid.minor = element_blank(),
          plot.title   = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("VV", mod_name), x = "Hours post inoculation",
         y = "Eigengene value", fill = "Isolate", color = "Isolate")

  ggsave(paste0("WGCNA/chardonay/Figures/module_stats/", mod_name, "_water_vs_isolates.png"), p_stat,
         width = 15, height = 8, dpi = 600, bg = "white")
  ggsave(paste0("WGCNA/chardonay/Figures/module_stats/", mod_name, "_water_vs_isolates.pdf"), p_stat,
         width = 15, height = 8, device = cairo_pdf)
}

write.csv(bind_rows(anova_all), "WGCNA/chardonay/Results/ME_twoway_ANOVA.csv", row.names = FALSE)
write.csv(bind_rows(cmp_all),   "WGCNA/chardonay/Results/ME_isolate_vs_water_BH.csv", row.names = FALSE)

 # Module eigengene line plots ----
dir.create("WGCNA/chardonay/Figures/module_LinePlot", showWarnings = FALSE, recursive = TRUE)

iso_linetypes <- c(EnFRAME01 = "solid", BPPQ.5 = "dotted", water = "dashed")

for (mod in modules_of_interest) {
  mod_name <- sub("^ME", "", mod)
  mod_col  <- if (mod_name == "yellow") "gold3" else mod_name   # pure yellow is too pale on white
  
  plot_df <- Modules_Cor_long %>%
    filter(Modules == mod) %>%
    mutate(Hours.post.inoculation = factor(Hours.post.inoculation, levels = hpi_levels),
           Isolate = factor(Isolate, levels = c("EnFRAME01", "BPPQ.5", "water")))
  
  p_line <- ggplot(plot_df, aes(x = Hours.post.inoculation, y = Eigenvalues,
                                group = Isolate, linetype = Isolate, shape = Isolate)) +
    stat_summary(fun = mean, geom = "line", color = mod_col, linewidth = 1.2,
                 position = position_dodge(0.3)) +
    geom_point(color = mod_col, alpha = 0.7, size = 2.5,
               position = position_dodge(0.3)) +
    scale_linetype_manual(values = iso_linetypes) +
    scale_shape_manual(values = iso_shapes) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 6)) +
    guides(shape    = guide_legend(override.aes = list(color = "black", alpha = 1)),
           linetype = guide_legend(override.aes = list(color = "black", alpha = 1))) +
    theme_minimal(base_size = 36, base_family = "Times New Roman") +
    theme(legend.position = "right",
          legend.key.width = unit(2, "cm"),   # wide key so the dotted/dashed lines show
          plot.title   = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("VV", mod_name),
         x = "Hours post inoculation", y = "Eigengene value",
         linetype = "Isolate", shape = "Isolate")
  
  ggsave(paste0("WGCNA/chardonay/Figures/module_LinePlot/", mod_name, "_eigenvalues_line.pdf"), p_line,
         width = 12, height = 8, device = cairo_pdf)
  ggsave(paste0("WGCNA/chardonay/Figures/module_LinePlot/", mod_name, "_eigenvalues_line.png"), p_line,
         width = 12, height = 8, dpi = 600, bg = "white")
}

# Line plots for all modules----
dir.create("WGCNA/chardonay/Figures/module_LinePlot_all", showWarnings = FALSE, recursive = TRUE)

all_MEs <- setdiff(names(MEs0), "MEgrey")
line_all_plots <- list()
MEs_all_long <- MEs0 %>%
  as.data.frame() %>%
  dplyr::select(all_of(all_MEs)) %>%
  tibble::rownames_to_column("Sample") %>%
  bind_cols(metadata) %>%
  gather(all_of(all_MEs), key = "Modules", value = "Eigenvalues") %>%
  mutate(Hours.post.inoculation = factor(Hours.post.inoculation, levels = hpi_levels),
         Isolate = factor(Isolate, levels = c("EnFRAME01", "BPPQ.5", "water")))

for (mod in all_MEs) {
  mod_name <- sub("^ME", "", mod)
  mod_col  <- if (mod_name == "yellow") "gold3" else mod_name   # pure yellow is too pale on white
  
  plot_df <- MEs_all_long %>% filter(Modules == mod)
  
  p_line_all <- ggplot(plot_df, aes(x = Hours.post.inoculation, y = Eigenvalues,
                                    group = Isolate, linetype = Isolate)) +
    stat_summary(fun = mean, geom = "line", color = mod_col, linewidth = 1.2) +
    scale_linetype_manual(values = iso_linetypes) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 6)) +
    guides(linetype = guide_legend(override.aes = list(color = "black"))) +
    theme_minimal(base_size = 36, base_family = "Times New Roman") +
    theme(legend.position = "right",
          legend.key.width = unit(2, "cm"),   # wide key so the dotted/dashed lines show
          plot.title   = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("VV", mod_name),
         x = "Hours post inoculation", y = "Eigengene value",
         linetype = "Isolate")
  
  line_all_plots[[mod_name]] <- p_line_all
  
  ggsave(paste0("WGCNA/chardonay/Figures/module_LinePlot_all/", mod_name, "_eigenvalues_line.pdf"), p_line_all,
         width = 12, height = 8, device = cairo_pdf)
  ggsave(paste0("WGCNA/chardonay/Figures/module_LinePlot_all/", mod_name, "_eigenvalues_line.png"), p_line_all,
         width = 12, height = 8, dpi = 600, bg = "white")
}

library(patchwork)
grid_line_all <- wrap_plots(line_all_plots, ncol = 8, guides = "collect") &
  theme_minimal(base_size = 18, base_family = "Times New Roman") &
  theme(legend.position = "bottom",
        legend.key.width = unit(1.5, "cm"),
        plot.title   = element_text(hjust = 0.5),
        panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))

n_row <- ceiling(length(line_all_plots) / 4)
ggsave("WGCNA/chardonay/Figures/module_LinePlot_all/all_modules_eigenvalues_line.png", grid_line_all,
       width = 22, height = 4.5 * n_row, dpi = 600, bg = "white", limitsize = FALSE)
ggsave("WGCNA/chardonay/Figures/module_LinePlot_all/all_modules_eigenvalues_line.pdf", grid_line_all,
       width = 22, height = 4.5 * n_row, device = cairo_pdf, limitsize = FALSE)

# Gene module key + module membership ----

gene_module_key      <- tibble(ME_color = mergedColors, gene = colnames(gene_count),
                               module_label = paste0("VV", mergedColors))
modNames             <- substring(names(MEs), 3)
geneModuleMembership <- as.data.frame(cor(gene_count, MEs, use = "p"))
MMPvalue             <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
names(geneModuleMembership) <- paste("MM", modNames, sep = "")
names(MMPvalue)             <- paste("p.MM", modNames, sep = "")

write.csv(gene_module_key, "WGCNA/chardonay/Results/gene_module_key_chardonnay.csv", row.names = FALSE)

# Per-module gene lists (all modules) ----
# Write one CSV per module containing every gene assigned to it, so each
# module's full membership can be pulled without re-deriving from the key.
dir.create("WGCNA/chardonay/Results/module_genes", showWarnings = FALSE, recursive = TRUE)
for (mod_color in sort(unique(mergedColors))) {
  mod_genes <- gene_module_key %>% dplyr::filter(ME_color == mod_color)
  write.csv(mod_genes,
            file = paste0("WGCNA/chardonay/Results/module_genes/genes_", mod_color, "_chardonnay.csv"),
            row.names = FALSE)
}

# Eigengene expression barplot ----

# Add or remove modules here
dir.create("WGCNA/chardonay/Figures/barplots", showWarnings = FALSE, recursive = TRUE)

# Edit isolate_order to change the left-to-right grouping (water | EnFRAME01 | BPPQ.5)
isolate_order <- c("water", "EnFRAME01", "BPPQ.5")

for (mod in modules_of_interest) {
  mod_color <- sub("^ME", "", mod)

  ME_df <- data.frame(
    Eigenvalue = mergedMEs[, mod],
    Sample     = rownames(mergedMEs),
    Isolate    = factor(metadata$Isolate, levels = isolate_order),
    HPI        = as.numeric(as.character(metadata$Hours.post.inoculation))
  ) %>%
    arrange(Isolate, HPI) %>%
    mutate(Sample = factor(Sample, levels = Sample))

  # dotted lines at each isolate-group boundary (water | EnFRAME01 | BPPQ.5)
  grp_sizes <- cumsum(table(ME_df$Isolate)[isolate_order])
  sep_x     <- head(grp_sizes, -1) + 0.5

  p_bar <- ggplot(ME_df, aes(x = Sample, y = Eigenvalue)) +
    geom_col(fill = mod_color, colour = "black", width = 0.7) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    geom_vline(xintercept = sep_x, linetype = "dotted", linewidth = 0.7, color = "grey40") +
    theme_classic(base_size = 14) +
    theme(axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9),
          plot.title   = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("VV", mod_color, " Expression"),
         x = "Samples", y = "Eigengene expression")

  ggsave(paste0("WGCNA/chardonay/Figures/barplots/", mod_color, "_Module_expression.png"),
         p_bar,
         width = 14, height = 7, dpi = 600, bg = "white")
}

# Gene trait significance ----
# Always convert HPI properly from factor to actual numeric hours
HPI_all <- as.numeric(as.character(metadata$Hours.post.inoculation))

# --- GS 1: HPI pooled across all samples ---
GS_HPI   <- as.data.frame(cor(gene_count, HPI_all, use = "p"))
GS_HPI_p <- as.data.frame(corPvalueStudent(as.matrix(GS_HPI), nSamples))
names(GS_HPI)   <- "GS.HPI"
names(GS_HPI_p) <- "p.GS.HPI"

# --- GS 2: Infected vs water (point-biserial) ---
infected <- as.numeric(metadata$Isolate %in% c("EnFRAME01", "BPPQ.5"))
GS_infected   <- as.data.frame(cor(gene_count, infected, use = "p"))
GS_infected_p <- as.data.frame(corPvalueStudent(as.matrix(GS_infected), nSamples))
names(GS_infected)   <- "GS.Infected_vs_water"
names(GS_infected_p) <- "p.GS.Infected_vs_water"

# --- Combine both GS approaches into one table ---
GS_all_approaches <- bind_cols(
  GS_HPI,      GS_HPI_p,
  GS_infected, GS_infected_p
) %>% rownames_to_column("gene_id")

# Default GS used in the HPI scatterplots/hub loops below
geneTraitSignificance <- GS_HPI
GSPvalue              <- GS_HPI_p
names(geneTraitSignificance) <- "GS.HPI"
names(GSPvalue)              <- "p.GS.HPI"

# ── HPI-correlated modules ───────────────────────────────────────────────────

moduleColors <- mergedColors

# Full MM + GS.HPI + p-values table ----
dir.create("WGCNA/chardonay/Results/HPI_Genes_MM_GS", showWarnings = FALSE, recursive = TRUE)

for (target_module in hpi_modules) {
  mod_index   <- match(target_module, modNames)
  moduleGenes <- mergedColors == target_module
  gene_ids    <- colnames(gene_count)[moduleGenes]
  
  gene_MM_GS_pvalues <- tibble(
    gene_id   = gene_ids,
    MM        = geneModuleMembership[moduleGenes, mod_index],
    MM_pvalue = MMPvalue[moduleGenes, mod_index],
    GS.HPI    = geneTraitSignificance[moduleGenes, 1],
    GS_pvalue = GSPvalue[moduleGenes, 1],
    module    = target_module
  ) %>% arrange(desc(abs(MM)), desc(abs(GS.HPI)))
  
  write.table(gene_MM_GS_pvalues,
              file = paste0("WGCNA/chardonay/Results/HPI_Genes_MM_GS/Genes_MM_GS_p_", target_module, "_chardonnay.tsv"),
              sep = "\t", row.names = FALSE)
}

# ── Isolate-correlated modules ───────────────────────────────────────────────
# Chardonnay has three groups (EnFRAME01 / BPPQ.5 / water). 
# Infected_vs_water GS (infection vs mock; EnFRAME01 + BPPQ.5 pooled vs water).

GS_isolate   <- GS_infected
GS_isolate_p <- as.data.frame(corPvalueStudent(as.matrix(GS_isolate), nSamples))
names(GS_isolate)   <- "GS.Isolate"
names(GS_isolate_p) <- "p.GS.Isolate"

# Full MM + GS.Isolate + p-values table ----
dir.create("WGCNA/chardonay/Results/Isolate_Genes_MM_GS", showWarnings = FALSE, recursive = TRUE)
for (target_module in isolate_modules) {
  mod_index   <- match(target_module, modNames)
  moduleGenes <- mergedColors == target_module
  gene_ids    <- colnames(gene_count)[moduleGenes]

  gene_MM_GS_pvalues <- tibble(
    gene_id      = gene_ids,
    MM           = geneModuleMembership[moduleGenes, mod_index],
    MM_pvalue    = MMPvalue[moduleGenes, mod_index],
    GS.Isolate   = GS_isolate[moduleGenes, 1],
    GS_pvalue    = GS_isolate_p[moduleGenes, 1],
    module       = target_module
  ) %>% arrange(desc(abs(MM)), desc(abs(GS.Isolate)))

  write.table(gene_MM_GS_pvalues,
              file = paste0("WGCNA/chardonay/Results/Isolate_Genes_MM_GS/MM_GS_pvalues_", target_module, "_chardonnay.tsv"),
              sep = "\t", row.names = FALSE)
}
# 
# # Cytoscape export ----
# 
# # Change module_cyto to the module you want to export
# module_cyto <- modNames[1]
# genes       <- colnames(gene_count)
# inModule    <- is.finite(match(mergedColors, module_cyto))
# modGenes    <- genes[inModule]
# modTOM      <- TOM[inModule, inModule]
# dimnames(modTOM) <- list(modGenes, modGenes)
# 
# exportNetworkToCytoscape(
#   modTOM,
#   edgeFile  = paste0("WGCNA/chardonay/Results/CytoscapeInput-edges-", module_cyto, ".txt"),
#   nodeFile  = paste0("WGCNA/chardonay/Results/CytoscapeInput-nodes-", module_cyto, ".txt"),
#   weighted  = TRUE,
#   threshold = 0.02,
#   nodeAttr  = moduleColors[inModule]
# )

# Save ----

save(gene_count, mergedColors, MEs, metadata, TOM, geneModuleMembership,
     file = "WGCNA/chardonay/Data/wgcna_results_chardonnay.RData")

 message("Chardonnay WGCNA complete. RData saved to WGCNA/chardonay/Data/wgcna_results_chardonnay.RData")
