## WGCNA Analysis - Erynne
## Dual RNA-seq experiment: traits = Isolate, Hours Post Inoculation, Replicates
rm(list = ls())

# setting the dir
setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis"))
load("WGCNA/eryne/Data/wgcna_eryne_workspace.RData")

# Packages ----
library(WGCNA, quietly = TRUE)
library(tidyverse)
library(DESeq2)
library(topGO)

# Load data ----
raw_counts <- read.csv("DeSeq2/eryne/Adjusted_data/eryne_adjusted_counts.csv",
                       row.names = 1)

genes_input <- as.matrix(raw_counts)

metadata <- read.csv("../metadata/eryne_metadata.csv")

metadata$Isolate <- factor(metadata$Isolate, levels = c("E1", "Q5"),
                           labels = c("EnFRAME01", "BPPQ.5"))   # rename isolates; EnFRAME01 stays the reference level
metadata$Hours.post.inoculation <- as.factor(metadata$Hours.post.inoculation)
metadata$Replicates <- as.factor(metadata$Replicates)
metadata$Batch <- as.factor(metadata$Batch)

str(metadata)
if (interactive()) View(metadata)   # interactive-only; skipped under Rscript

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

dir.create("WGCNA/eryne/Data/", showWarnings = FALSE, recursive = TRUE)
write.csv(gene_count, "WGCNA/eryne/Data/exprGenes_normalized_eryne.csv", quote = FALSE)

# PCA ----

# extract PCA data
pcaData <- plotPCA(dds, intgroup = c("Isolate", "Hours.post.inoculation"),
                   returnData = TRUE)

pcaData$hpi     <- factor(pcaData$Hours.post.inoculation, 
                          levels = c(2, 4, 8, 12, 24, 48, 72, 96))
pcaData$isolate <- factor(pcaData$Isolate, levels = c("EnFRAME01", "BPPQ.5"))

pct_var <- round(100 * attr(pcaData, "percentVar"), 2)
x_lab   <- paste0("PC1: ", pct_var[1], "% variance")
y_lab   <- paste0("PC2: ", pct_var[2], "% variance")
pcaData$label_text <- pcaData$Hours.post.inoculation

pca_base <- ggplot(pcaData, aes(x = PC1, y = PC2,
                                color = Hours.post.inoculation,
                                shape = Isolate)) +
  geom_point(size = 6) +
  theme_minimal(base_size = 32, base_family = "Times New Roman") +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        legend.key.spacing.y = unit(0.4, "cm"),
        axis.title = element_text(size = 40, family = "Times New Roman"),
        axis.text  = element_text(size = 34, color = "black", family = "Times New Roman")) +
  labs(
    x = paste0("PC1: ", round(100*attr(pcaData, "percentVar")[1], 2), "% variance"),
    y = paste0("PC2: ", round(100*attr(pcaData, "percentVar")[2], 2), "% variance"),
    color = "Hours post inoculation",
    shape = "Isolate"
  ) +
  scale_color_brewer(palette = "Dark2")
 # scale_shape_manual(values = c(15, 12, 17, 18, 7, 8,16, 11))

plot_labeled <- pca_base + geom_text(aes(label = label_text), vjust = -0.8, 
                                     size = 5)
plot_nolabel <- pca_base

print(plot_labeled)
print(plot_nolabel)

# PCA plot is plotted again to check if data is correct
# for analysis sake
dir.create("WGCNA/eryne/Figures", showWarnings = FALSE, recursive = TRUE)
ggsave("WGCNA/eryne/Figures/PCA_plot_v2.png", plot_labeled,
       width = 15, height = 9, units = "in", dpi = 600, bg = "white")
ggsave("WGCNA/eryne/Figures/PCA_plot_nolabel_v2.png", plot_nolabel,
       width = 15, height = 9, units = "in", dpi = 600, bg = "white")

# Outlier removal ----
gsg <- goodSamplesGenes(gene_count, verbose = 3)
gsg$allOK

# creating the dir to store results
dir.create("WGCNA/eryne/Results", showWarnings = FALSE, recursive = TRUE)

sampleTree <- hclust(dist(gene_count), method = "average")
tiff("WGCNA/eryne/Figures/sample_clustering_eryne.tiff", width = 8, height = 6,
     units = "in", res = 600, compression = "lzw", type = "cairo")
par(cex = 0.6); par(mar = c(0, 4, 2, 0))
plot(sampleTree, main = "Sample clustering to detect outliers",
     sub = "", xlab = "", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
abline(h = 130, col = "red")   # adjust cutHeight after inspecting the plot
dev.off()

# Adjust cutHeight after looking at the tiff above
cutHeight_eryne <- 130
clust <- cutreeStatic(sampleTree, cutHeight = cutHeight_eryne, minSize = 1)
table(clust)

keepSamples <- (clust == 1)
gene_count  <- gene_count[keepSamples, ]
nGenes   <- ncol(gene_count)
nSamples <- nrow(gene_count)
stopifnot(identical(rownames(gene_count), metadata$Sample_IDs))

# sample clustering after removing outliers
sampleTree2 <- hclust(dist(gene_count), method = "average")
traitColors <- numbers2colors(
  metadata %>% mutate(across(everything(), ~ as.numeric(as.factor(.x)))),
  signed = FALSE
)

tiff("WGCNA/eryne/Figures/sample_trait_dendrogram_eryne.tiff", width = 12, height = 9,
     units = "in", res = 600, compression = "lzw", type = "cairo")
plotDendroAndColors(sampleTree2, traitColors,
                    groupLabels = names(metadata),
                    main = "Erynne: Sample dendrogram and trait heatmap")
dev.off()

# Soft threshold power ----
powers <- c(1:10, seq(12, 24, by = 2))
sft <- pickSoftThreshold(gene_count, powerVector = powers, verbose = 5)
write.csv(sft$fitIndices, "WGCNA//eryne/Results/power_table_eryne.csv")

tiff("WGCNA/eryne/Figures/soft_power_eryne.tiff", width = 12, height = 9,
     units = "in", res = 600, compression = "lzw", type = "cairo")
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
softPower <- 8

# Network construction ----
adjacency <- adjacency(gene_count, power = softPower, type = "signed")
TOM       <- TOMsimilarity(adjacency, TOMType = "signed")
dissTOM   <- 1 - TOM

geneTree <- hclust(as.dist(dissTOM), method = "average")

# Module detection ----
minModuleSize <- 20
dynamicMods   <- cutreeDynamic(dendro = geneTree, distM = dissTOM,
                               deepSplit = 2, pamRespectsDendro = FALSE,
                               minClusterSize = minModuleSize)
dynamicColors <- labels2colors(dynamicMods)
write.table(table(dynamicColors), "WGCNA/eryne/Results/number_genes_in_module.tsv",
            row.names = FALSE)

# Module eigengenes and merging ----
MEList <- moduleEigengenes(gene_count, colors = dynamicColors)
MEs    <- MEList$eigengenes

MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method = "average")

tiff("WGCNA/eryne/Figures/module_clustering_eryne.tiff", width = 12, height = 9,
     units = "in", res = 600, compression = "lzw", type = "cairo")
plot(METree, main = "Erynne: Clustering of module eigengenes",
     xlab = "", sub = "")
abline(h = 0.15, col = "red")
dev.off()

MEDissThres <- 0.15

merge        <- mergeCloseModules(gene_count, dynamicColors,
                                  cutHeight = MEDissThres, verbose = 3)
mergedColors <- merge$colors
mergedMEs    <- merge$newMEs
write.table(table(mergedColors), "WGCNA/eryne/Results/number_genes_after_merged_module.tsv", row.names = FALSE)

#pdf(file = "Results/dendrogram_final.pdf", width = 12, height = 9)
tiff("WGCNA/eryne/Figures/dendrogram_final_eryne.tiff", width = 12, height = 9,
     units = "in", res = 600, compression = "lzw",type = "cairo")
plotDendroAndColors(geneTree,  mergedColors,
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
  mutate(across(everything(), ~ as.numeric(as.factor(.x)))) %>%
  dplyr::rename("Hours post inoculation" = Hours.post.inoculation)

moduleTraitCor    <- cor(MEs, traitData, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)

textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

cairo_pdf("WGCNA/eryne/Figures/heat_map_Trait_eryne.pdf", width = 12, height = 11,
          family = "Times New Roman")
par(mar = c(10, 28, 5, 5), cex.main = 1.8)   # title size
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(traitData),
               yLabels = names(MEs),
               ySymbols = sub("^ME", "EN", names(MEs)),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 1.8,                      # numbers in the cells
               cex.lab.x = 2.5, cex.lab.y = 4,    # trait and module labels
               cex.legendLabel = 1.5,               # color key
               zlim = c(-1, 1),
               main = expression(italic("Erysiphe necator") * ": Module-trait relationships"))
dev.off()


# Module eigenvalue plots ---- 
# names(MEs) all modules name
#modules_of_interest <- c("MEblue","MEblack", "MEturquoise",
#                         "MEmagenta","MEbrown","MEyellow")

modules_of_interest <- setdiff(names(MEs0), "MEgrey")       
all_modules         <- sub("^ME", "", modules_of_interest)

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

##### Module Box plots ####
dir.create("WGCNA/eryne/Figures/module_BoxPlots", showWarnings = FALSE, recursive = TRUE)

hpi_levels <- c("2", "4", "8", "12", "24", "48", "72", "96")
iso_cols   <- c(EnFRAME01 = "#1B9E77", BPPQ.5 = "#D95F02")

# HPI-driven modules color by HPI, boxplots
#for (mod in c("MEblue", "MEblack", "MEturquoise", "MEyellow","MEbrown")) {
for (mod in modules_of_interest) {
 mod_name <- sub("^ME", "", mod)

  plot_df <- Modules_Cor_long %>%
    filter(Modules == mod) %>%
    mutate(Hours.post.inoculation = factor(Hours.post.inoculation, levels = hpi_levels))

  p <- ggplot(plot_df, aes(x = Hours.post.inoculation, y = Eigenvalues,
                            fill = Hours.post.inoculation, col = Hours.post.inoculation)) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    ggforce::geom_sina(aes(shape = Isolate), alpha = 0.7, size = 2.5) +
    scale_fill_manual(values  = palette.colors(8, "Okabe-Ito")) +
    scale_color_manual(values = palette.colors(8, "Okabe-Ito")) +
    scale_shape_manual(values = c("EnFRAME01" = 16, "BPPQ.5" = 17)) +
    theme_minimal(base_size = 44,base_family = "Times New Roman") +
    theme(legend.position = "right",
         # legend.direction = "vertical",
          plot.title  = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("EN", mod_name),
         x = "Hours post inoculation", y = "Eigengene value",
         fill = "HPI", color = "HPI", shape = "Isolate")

  ggsave(paste0("WGCNA/eryne/Figures/module_BoxPlots/", mod_name, "_eigenvalues.pdf"), p,
        width = 14, height = 8,device = cairo_pdf)
  ggsave(paste0("WGCNA/eryne/Figures/module_BoxPlots/", mod_name, "_eigenvalues.png"), p,
         width = 14, height = 8, dpi = 600, bg = "white")
}
# two box plots

iso_box_cols <- c(EnFRAME01 = "#1B9E77", BPPQ.5 = "#D4957F")   # Dark2
for (mod in modules_of_interest) {
  mod_name <- sub("^ME", "", mod)
  
  plot_df <- Modules_Cor_long %>%
    filter(Modules == mod) %>%
    mutate(Hours.post.inoculation = factor(Hours.post.inoculation, levels = hpi_levels),
           Isolate = factor(Isolate, levels = c("EnFRAME01", "BPPQ.5")))
  
  p <- ggplot(plot_df, aes(x = Hours.post.inoculation, y = Eigenvalues,
                           fill = Isolate, col = Isolate)) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA, width = 0.7,
                 position = position_dodge(0.8)) +
    ggforce::geom_sina(aes(shape = Isolate), alpha = 0.7, size = 2.5, maxwidth = 0.3,
                       position = position_dodge(0.8)) +
    scale_fill_manual(values  = iso_box_cols) +
    scale_color_manual(values = iso_box_cols) +
    scale_shape_manual(values = c("EnFRAME01" = 16, "BPPQ.5" = 17)) +
    theme_minimal(base_size = 44, base_family = "Times New Roman") +
    theme(legend.position = "right",
          plot.title   = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("EN", mod_name),
         x = "Hours post inoculation", y = "Eigengene value",
         fill = "Isolate", color = "Isolate", shape = "Isolate")
  
  ggsave(paste0("WGCNA/eryne/Figures/module_BoxPlots_sep/", mod_name, "_eigenvalues.pdf"), p,
         width = 14, height = 8, device = cairo_pdf)
  ggsave(paste0("WGCNA/eryne/Figures/module_BoxPlots_sep/", mod_name, "_eigenvalues.png"), p,
         width = 14, height = 8, dpi = 600, bg = "white")
}

##### Module statistics: two-way ANOVA + emmeans (Tukey HPI, BH isolate) ####
# Per module: Eigenvalues ~ Isolate * HPI
#   time points: HPI vs HPI (averaged over isolates), Tukey  -> letters (same letter = not different)
#   isolates   : EnFRAME01 vs BPPQ.5 at each HPI, BH        -> brackets + stars
library(emmeans)
library(multcompView)
dir.create("WGCNA/eryne/Figures/module_stats", showWarnings = FALSE, recursive = TRUE)

stars <- function(p) as.character(symnum(p, corr = FALSE, na = FALSE,
                                         cutpoints = c(0, .001, .01, .05, 1),
                                         symbols = c("***","**","*","")))

# colors of isolates to use
iso_stat_cols <- c(EnFRAME01 = "#088158FF", BPPQ.5 = "#BA2F2AFF")
anova_all <- list(); hpi_all <- list(); iso_all <- list(); let_iso_all <- list()

for (mod in modules_of_interest) {
  mod <- "MEblack"
  mod_name <- sub("^ME", "", mod)
  d <- Modules_Cor_long %>% filter(Modules == mod) %>%
    mutate(HPI = factor(Hours.post.inoculation, levels = hpi_levels),
           Isolate = factor(Isolate, levels = c("EnFRAME01", "BPPQ.5")))
  
  # one model per module; every table and every letter below is read off this fit
  fit <- aov(Eigenvalues ~ Isolate * HPI, data = d)
  
  # label placement: data height, and the tallest point at each HPI
  rng <- diff(range(d$Eigenvalues))
  hpi_top <- d %>% group_by(HPI) %>% summarise(ymax = max(Eigenvalues), .groups = "drop")
  
  a <- summary(fit)[[1]]
  anova_all[[mod]] <- data.frame(Module = mod, Term = trimws(rownames(a))[1:3],
                                 Df = a$Df[1:3], F = a$`F value`[1:3], p = a$`Pr(>F)`[1:3])
  # Tukey HSD on HPI (averaged over isolates)
  tk <- TukeyHSD(fit)   # all terms: multcompLetters4 needs every term, CSV keeps $HPI only
  hpi_all[[mod]] <- data.frame(Module = mod, Comparison = rownames(tk$HPI), tk$HPI,
                               row.names = NULL, check.names = FALSE)
  
  iso <- as.data.frame(pairs(emmeans(fit, ~ Isolate | HPI)))
  iso$p.adj_BH <- p.adjust(iso$p.value, "BH")
  iso_all[[mod]] <- cbind(Module = mod, iso)
  
  # time points: Tukey letters on the HPI means (averaged over isolates)
  lt  <- multcompView::multcompLetters4(fit, tk)$HPI$Letters
  let <- data.frame(HPI = factor(names(lt), levels = hpi_levels), .group = unname(lt)) %>%
    left_join(hpi_top, by = "HPI") %>% mutate(y = ymax + 0.05 * rng)
  
  # interaction-safe companion: Tukey letters computed inside each isolate separately.
  # Use these (CSV) to read modules with a significant Isolate:HPI term, where one set of
  # letters averaged over isolates can hide that the isolates differ in their time course.
  let_iso_all[[mod]] <- bind_rows(lapply(levels(d$Isolate), function(iso) {
    fi  <- aov(Eigenvalues ~ HPI, data = droplevels(filter(d, Isolate == iso)))
    lt2 <- multcompView::multcompLetters4(fi, TukeyHSD(fi))$HPI$Letters
    data.frame(Module = mod, Isolate = iso,
               HPI = factor(names(lt2), levels = hpi_levels), .group = unname(lt2))
  }))

  p_hpi <- ggplot(d, aes(x = HPI, y = Eigenvalues, fill = HPI, col = HPI)) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    ggforce::geom_sina(aes(shape = Isolate), alpha = 0.7, size = 2.5) +
    geom_text(data = let, aes(x = HPI, y = y, label = .group), inherit.aes = FALSE,
              vjust = 0, size = 12, color = "black", family = "Times New Roman") +
    scale_fill_manual(values  = palette.colors(8, "Okabe-Ito")) +
    scale_color_manual(values = palette.colors(8, "Okabe-Ito")) +
    scale_shape_manual(values = c("EnFRAME01" = 16, "BPPQ.5" = 17)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    theme_minimal(base_size = 44, base_family = "Times New Roman") +
    theme(legend.position = "right", plot.title = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("EN", mod_name), x = "Hours post inoculation",
         y = "Eigengene value", fill = "HPI", color = "HPI", shape = "Isolate")
  ggsave(paste0("WGCNA/eryne/Figures/module_stats/", mod_name, "_timepoints_tukey.png"), p_hpi,
         width = 14, height = 8, dpi = 600, bg = "white")
  ggsave(paste0("WGCNA/eryne/Figures/module_stats/", mod_name, "_timepoints_tukey.pdf"), p_hpi,
         width = 14, height = 8, device = cairo_pdf)

  # isolates: brackets (EnFRAME01 box x-0.2 to BPPQ.5 box x+0.2) + stars, significant HPIs only
  br <- iso %>% left_join(hpi_top, by = "HPI") %>%
    mutate(label = stars(p.adj_BH)) %>% filter(label != "") %>%
    mutate(x = as.numeric(HPI), x1 = x - 0.2, x2 = x + 0.2,
           y = ymax + 0.06 * rng, ytick = y - 0.03 * rng)
  br_path <- br %>% rowwise() %>%
    reframe(HPI = HPI, x = c(x1, x1, x2, x2), y = c(ytick, y, y, ytick))

  p_iso <- ggplot(d, aes(x = HPI, y = Eigenvalues, fill = Isolate, col = Isolate)) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA, width = 0.7, position = position_dodge(0.8)) +
    ggforce::geom_sina(aes(shape = Isolate), alpha = 0.7, size = 2.5, maxwidth = 0.3,
                       position = position_dodge(0.8)) +
    geom_path(data = br_path, aes(x = x, y = y, group = HPI), inherit.aes = FALSE,
              linewidth = 0.8, linejoin = "mitre") +
    geom_text(data = br, aes(x = x, y = y, label = label), inherit.aes = FALSE,
              vjust = 0.3, size = 11, color = "black", family = "Arial") +   # Arial stars: plainer than Times
    scale_fill_manual(values  = iso_stat_cols) +
    scale_color_manual(values = iso_stat_cols) +
    scale_shape_manual(values = c("EnFRAME01" = 16, "BPPQ.5" = 17)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    guides(fill = "none", color = "none",
           shape = guide_legend(override.aes = list(colour = unname(iso_stat_cols), size = 10))) +
    theme_minimal(base_size = 44, base_family = "Times New Roman") +
    theme(legend.position = "right", plot.title = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("EN", mod_name), x = "Hours post inoculation",
         y = "Eigengene value", fill = "Isolate", color = "Isolate", shape = "Isolate")
  ggsave(paste0("WGCNA/eryne/Figures/module_stats/", mod_name, "_isolates_brackets.png"), p_iso,
         width = 14, height = 8, dpi = 600, bg = "white")
  ggsave(paste0("WGCNA/eryne/Figures/module_stats/", mod_name, "_isolates_brackets.pdf"), p_iso,
         width = 14, height = 8, device = cairo_pdf)
}

write.csv(bind_rows(anova_all), "WGCNA/eryne/Results/ME_twoway_ANOVA.csv", row.names = FALSE)
write.csv(bind_rows(hpi_all),   "WGCNA/eryne/Results/ME_HPI_pairs_Tukey.csv", row.names = FALSE)
write.csv(bind_rows(iso_all),   "WGCNA/eryne/Results/ME_isolate_within_HPI_BH.csv", row.names = FALSE)
write.csv(bind_rows(let_iso_all), "WGCNA/eryne/Results/ME_HPI_letters_by_isolate_Tukey.csv", row.names = FALSE)

# MEmagenta: isolate-driven — color by Isolate
plot_mag <- Modules_Cor_long %>%
  filter(Modules == "MEmagenta") %>%
  mutate(Hours.post.inoculation = factor(Hours.post.inoculation, levels = hpi_levels))

p_mag <- ggplot(plot_mag, aes(x = Hours.post.inoculation, y = Eigenvalues,
                               fill = Isolate, col = Isolate)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA,
               position = position_dodge(0.8), width = 0.6) +
  geom_point(aes(shape = Isolate), alpha = 0.7, size = 2.5,
             position = position_jitterdodge(dodge.width = 0.8, jitter.width = 0.15)) +
  scale_fill_manual(values  = iso_cols) +
  scale_color_manual(values = iso_cols) +
  scale_shape_manual(values = c("EnFRAME01" = 16, "BPPQ.5" = 17)) +
  theme_minimal(base_size = 30,base_family = "Times New Roman") +
  theme(legend.position = "bottom",
        plot.title   = element_text(hjust = 0.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
  labs(title = "ENmagenta",
       x = "Hours post inoculation", y = "Eigengene value",
       fill = "Isolate", color = "Isolate", shape = "Isolate")

ggsave("WGCNA/eryne/Figures/module_BoxPlots/magenta_just_isolates_eigenvalues.png", p_mag,
       width = 12, height = 8, dpi = 600, bg = "white")


# Module eigengene line plots ----
dir.create("WGCNA/eryne/Figures/module_LinePlot", showWarnings = FALSE, recursive = TRUE)

line_plots <- list()

for (mod in modules_of_interest) {
  mod_name <- sub("^ME", "", mod)
  mod_col  <- if (mod_name == "yellow") "gold3" else mod_name   # pure yellow is too pale on white
  
  plot_df <- Modules_Cor_long %>%
    filter(Modules == mod) %>%
    mutate(Hours.post.inoculation = factor(Hours.post.inoculation, levels = hpi_levels))
  
  p_line <- ggplot(plot_df, aes(x = Hours.post.inoculation, y = Eigenvalues,
                                group = Isolate, linetype = Isolate, shape = Isolate)) +
    stat_summary(fun = mean, geom = "line", color = mod_col, linewidth = 1.2,
                 position = position_dodge(0.3)) +
    geom_point(color = mod_col, alpha = 0.7, size = 2.5,
               position = position_dodge(0.3)) +
    scale_linetype_manual(values = c("EnFRAME01" = "solid", "BPPQ.5" = "dotted")) +
    scale_shape_manual(values = c("EnFRAME01" = 16, "BPPQ.5" = 17)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 6)) +
    guides(shape    = guide_legend(override.aes = list(color = "black", alpha = 1)),
           linetype = guide_legend(override.aes = list(color = "black", alpha = 1))) +
    theme_minimal(base_size = 36, base_family = "Times New Roman") +
    theme(legend.position = "right",
          legend.key.width = unit(2, "cm"),   # wide key so the dotted line shows
          plot.title   = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("EN", mod_name),
         x = "Hours post inoculation", y = "Eigengene value",
         linetype = "Isolate", shape = "Isolate")
  
  line_plots[[mod_name]] <- p_line
  
  ggsave(paste0("WGCNA/eryne/Figures/module_LinePlot/", mod_name, "_eigenvalues_line.pdf"), p_line,
         width = 12, height = 8, device = cairo_pdf)
  ggsave(paste0("WGCNA/eryne/Figures/module_LinePlot/", mod_name, "_eigenvalues_line.png"), p_line,
         width = 12, height = 8, dpi = 600, bg = "white")
}

# All modules in one grid
library(patchwork)
grid_line <- wrap_plots(line_plots, ncol = 3, guides = "collect") &
  theme_minimal(base_size = 26, base_family = "Times New Roman") &
  theme(legend.position = "bottom",
        legend.key.width = unit(1.5, "cm"),
        plot.title   = element_text(hjust = 0.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))

ggsave("WGCNA/eryne/Figures/module_LinePlot/all_modules_eigenvalues_line.png", grid_line,
       width = 18, height = 16, dpi = 600, bg = "white")
ggsave("WGCNA/eryne/Figures/module_LinePlot/all_modules_eigenvalues_line.pdf", grid_line,
       width = 18, height = 16, device = cairo_pdf)
# Gene module key + module membership ----
gene_module_key      <- tibble(ME_color = mergedColors, gene = colnames(gene_count),
                               module_label = paste0("EN", mergedColors))
modNames             <- substring(names(MEs), 3)
geneModuleMembership <- as.data.frame(cor(gene_count, MEs, use = "p"))
MMPvalue             <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
names(geneModuleMembership) <- paste("MM", modNames, sep = "")
names(MMPvalue)             <- paste("p.MM", modNames, sep = "")

write.csv(gene_module_key, "WGCNA/eryne/Data/gene_in_module_eryne.csv", row.names = FALSE)

# Write all genes per module (one file per module) ----

dir.create("WGCNA/eryne/Results/GenesPerModule", showWarnings = FALSE, recursive = TRUE)

for (mod in sort(unique(gene_module_key$ME_color))) {
  mod_genes <- gene_module_key %>% filter(ME_color == mod)
  write.csv(mod_genes,
            paste0("WGCNA/eryne/Results/GenesPerModule/genes_", mod, "_eryne.csv"),
            row.names = FALSE)
}

# Eigengene expression barplot ----
dir.create("WGCNA/eryne/Figures/barplots", showWarnings = FALSE, recursive = TRUE)

for (mod in modules_of_interest) {
  mod_color <- sub("^ME", "", mod)

  ME_df <- data.frame(
    Eigenvalue = mergedMEs[, mod],
    Sample     = rownames(mergedMEs),
    Isolate    = factor(metadata$Isolate, levels = c("EnFRAME01", "BPPQ.5")),
    HPI        = as.numeric(as.character(metadata$Hours.post.inoculation))
  ) %>%
    arrange(Isolate, HPI) %>%
    mutate(Sample = factor(Sample, levels = Sample))

  # dotted line position: between last EnFRAME01 and first BPPQ.5
  sep_x <- sum(ME_df$Isolate == "EnFRAME01") + 0.5

  p_bar <- ggplot(ME_df, aes(x = Sample, y = Eigenvalue)) +
    geom_col(fill = mod_color, colour = "black", width = 0.7) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    geom_vline(xintercept = sep_x, linetype = "dotted", linewidth = 0.7, color = "grey40") +
    theme_classic(base_size = 14) +
    theme(axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9),
          plot.title   = element_text(hjust = 0.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = paste0("EN", mod_color, " Expression"),
         x = "Samples", y = "Eigengene expression")

  ggsave(paste0("WGCNA/eryne/Figures/barplots/", mod_color, "_Module_expression.png"),
         p_bar,
         width = 12, height = 8, dpi = 600, bg = "white")
  
}

# Gene trait significance ----
# Using Hours.post.inoculation as the primary trait
HPI_cor <- as.numeric(metadata$Hours.post.inoculation)

geneTraitSignificance <- as.data.frame(cor(gene_count, HPI_cor, use = "p"))
GSPvalue              <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
names(geneTraitSignificance) <- "GS.HPI"
names(GSPvalue)              <- "p.GS.HPI"

# Intra-module analysis: MM vs GS.HPI scatterplot ----
moduleColors <- mergedColors

dir.create("WGCNA/eryne/Figures/ScatterPlot", showWarnings = FALSE, recursive = TRUE)
for (module in all_modules) {
  column      <- match(module, modNames)
  moduleGenes <- moduleColors == module

  tiff(paste0("WGCNA/eryne/Figures/ScatterPlot/", module, "_Module_gene_membership.tiff"),
       width = 14, height = 9, units = "in", res = 600, compression = "lzw", type = "cairo")
  verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                     abs(geneTraitSignificance[moduleGenes, 1]),
                     xlab = paste("Module Membership in", paste0("EN", module), "module"),
                     ylab = "Gene significance for HPI",
                     main = "Module membership vs. gene significance\n",
                     cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)
  dev.off()
}

# MM + GS.HPI + p-values table ----
dir.create("WGCNA/eryne/Results/Genes_MM_GS", showWarnings = FALSE, recursive = TRUE)

for (target_module in all_modules) {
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
              file = paste0("WGCNA/eryne/Results/Genes_MM_GS/Genes_MM_GS_p_", target_module, "_eryne.tsv"),
              sep = "\t", row.names = FALSE)
}

# ── Isolate-correlated modules (magenta) ─────────────────────────────────────
isolate_bin  <- ifelse(metadata$Isolate == "BPPQ.5", 1, 0)
GS_isolate   <- as.data.frame(cor(gene_count, isolate_bin, use = "p"))
GS_isolate_p <- as.data.frame(corPvalueStudent(as.matrix(GS_isolate), nSamples))
names(GS_isolate)   <- "GS.Isolate"
names(GS_isolate_p) <- "p.GS.Isolate"

# Intra-module analysis: MM vs GS.Isolate scatterplot ----
for (module in c("magenta","brown")) {
  column      <- match(module, modNames)
  moduleGenes <- mergedColors == module

  tiff(paste0("WGCNA/eryne/Figures/ScatterPlot/", module, "_isolate.tiff"),
       width = 14, height = 9, units = "in", res = 600, compression = "lzw", type = "cairo")
  verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                     abs(GS_isolate[moduleGenes, 1]),
                     xlab = paste("Module Membership in", paste0("EN", module), "module"),
                     ylab = "Gene significance for Isolate",
                     main = "Module membership vs. gene significance\n",
                     cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)
  dev.off()
}

# Hub genes: Isolate ----
dir.create("WGCNA/eryne/Results/Genes_MM_GS_isolate", showWarnings = FALSE, recursive = TRUE)

for (target_module in "magenta") {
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
              file = paste0("WGCNA/eryne/Results/Genes_MM_GS_isolate/MM_GS_pvalues_", target_module, "_eryne.tsv"),
              sep = "\t", row.names = FALSE)
}

# Cytoscape export/will do later----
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
#   edgeFile  = paste0("WGCNA/eryne/Results/CytoscapeInput-edges-", module_cyto, ".txt"),
#   nodeFile  = paste0("WGCNA/eryne/Results/CytoscapeInput-nodes-", module_cyto, ".txt"),
#   weighted  = TRUE,
#   threshold = 0.02,
#   nodeAttr  = moduleColors[inModule]
# )

save.image(file = "WGCNA/eryne/Data/wgcna_eryne_workspace.RData")

message("Erynne WGCNA complete. Curated RData + full workspace snapshot saved under WGCNA/eryne/Data/")
