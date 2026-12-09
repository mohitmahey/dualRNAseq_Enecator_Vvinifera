# this code is to do DGEs erysphu nectar along with combat 
# clearing envs
rm(list=ls())

# setwd to home dir
setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis"))

# List of packages required
packages <- c("edgeR","DESeq2","tidyverse","sva","ggrepel")

# if not installed, install and load it
for (package in packages) {
  if (!(package %in% rownames(installed.packages()))) {
    BiocManager::install(package)
  }
  library(package, character.only = TRUE)
}

# loading the data
counts_all <- read.csv("../raw_counts/chardonay_counts_sequential.csv", header = TRUE,
                       row.names = 1,
                       check.names = FALSE)

# Selecting metadata
metadata <- read.csv("../metadata/chardonay_metadata.csv", header = TRUE)
metadata$Isolate <- as.factor(metadata$Isolate)
metadata$Hours.post.inoculation <- as.factor(metadata$Hours.post.inoculation)
metadata$Replicates <- as.factor(metadata$Replicates)
metadata$Batch <- as.factor(metadata$Batch)
str(metadata)

# reordering counts to match metadata sample order
counts_all <- counts_all[, metadata$Sample_IDs, drop = FALSE]

# stop if names or order do not match
stopifnot(identical(colnames(counts_all), metadata$Sample_IDs))

###making PCA plot####
# Build DESeq2 model 
dds <- DESeqDataSetFromMatrix(round(counts_all),
                              metadata,
                              design = ~ Hours.post.inoculation + Isolate)

dds <- estimateSizeFactors(dds)

# Standard filter: keep genes with >= 10 counts in at least 3 samples
idx <- rowSums(counts(dds, normalized=TRUE) >= 10 ) >= 3
dds <- dds[idx,]

# normalize
dds <- varianceStabilizingTransformation(dds)

# dir.create("data")
plotPCA(dds, intgroup = c("Hours.post.inoculation","Isolate"))

# Perform PCA with different shapes for each population
pcaData <- plotPCA(dds, intgroup = c("Hours.post.inoculation","Isolate"), returnData = TRUE) 
pcaData$Hours.post.inoculation <- as.factor(pcaData$Hours.post.inoculation)
pcaData$Isolate <- as.factor(pcaData$Isolate)

# saving the PCA plot
dir.create("DeSeq2/chardonay/Figures/", recursive = TRUE, showWarnings = FALSE)

# PCA plot with label (water translucent)
pca_plot_label <- ggplot(pcaData, aes(x = PC1, y = PC2,
                                      color = Hours.post.inoculation, shape = Isolate,
                                      label = Hours.post.inoculation,
                                      alpha = Isolate)) +
  geom_point(size = 4) +
  geom_text(vjust = 1.5, size = 7, family = "Times New Roman") +
  labs(
    title = "PCA Plot before batch correction",
    x = paste0("PC1: ", round(100*attr(pcaData, "percentVar")[1], 2), "%"),
    y = paste0("PC2: ", round(100*attr(pcaData, "percentVar")[2], 2), "%")
  ) +
  scale_color_manual(name = "Hours post inoculation",
                     values = palette.colors(8, "Okabe-Ito")) +
  scale_shape_manual(values = c("water" = 5, "E1" = 17, "Q5" = 4)) +
  scale_alpha_manual(values = c("water" = 0.4, "E1" = 0.9, "Q5" = 0.9)) +
  theme_minimal(base_size = 44, base_family = "Times New Roman") +
  theme(panel.border = element_rect(fill = NA, color = "black"),
        legend.position = "bottom",
        legend.text     = element_text(size = 24),
        legend.title    = element_text(size = 24))

pca_plot_label

# saving the plots
ggsave("DeSeq2/chardonay/Figures/PCA_before_batch_lables.png", plot = pca_plot_label,
       width = 16, height = 16, units = "in", dpi = 600,
       type = "cairo", bg = "white")
ggsave("DeSeq2/chardonay/Figures/PCA_before_batch_lables.pdf", plot = pca_plot_label,
       width = 16, height = 16, units = "in", device = cairo_pdf)

# PCA plot with no label (water translucent)
pca_plot <- ggplot(pcaData, aes(x = PC1, y = PC2,
                                color = Hours.post.inoculation,
                                shape = Isolate,
                                alpha = Isolate)) +
  geom_point(size = 4) +
  labs(
    title = "PCA Plot before batch correction",
    x = paste0("PC1: ", round(100*attr(pcaData, "percentVar")[1], 2), "%"),
    y = paste0("PC2: ", round(100*attr(pcaData, "percentVar")[2], 2), "%")
  ) +
  scale_color_manual(name = "Hours post inoculation",
                     values = palette.colors(8, "Okabe-Ito")) +
  scale_shape_manual(values = c("water" = 5, "E1" = 17, "Q5" = 4)) +
  scale_alpha_manual(values = c("water" = 0.3, "E1" = 0.9, "Q5" = 0.9)) +
  theme_minimal(base_size = 44, base_family = "Times New Roman") +
  theme(panel.border = element_rect(fill = NA, color = "black"),
        legend.position = "bottom",
        legend.text     = element_text(size = 24),
        legend.title    = element_text(size = 24))

pca_plot

# saving the plots
ggsave("DeSeq2/chardonay/Figures/PCA_before_batch.png", plot = pca_plot,
       width = 16, height = 16, units = "in", dpi = 600,
       type = "cairo", bg = "white")
ggsave("DeSeq2/chardonay/Figures/PCA_before_batch.pdf", plot = pca_plot,
       width = 16, height = 16, units = "in", device = cairo_pdf)

#### batch correction#####
# making the data into matrix
count_matrix <- as.matrix(counts_all)

# M2 correction: Hours.post.inoculation provided as covar_mod to explicitly 
# protect time-course biology during batch adjustment (selected by PVCA comparison)
covar_mod <- model.matrix(~ Hours.post.inoculation, data = metadata)

# adjusted counts
adjusted_counts <- ComBat_seq(
  counts    = count_matrix,
  batch     = metadata$Batch,          # bases on sequencing run, got from raw fastQ
  group     = metadata$Isolate,        # primary biological grouping
  covar_mod = covar_mod                # extra biological covariate (Time)
)

# so if genes are are 0 the combat seq makes it very high to compensate
# Find which row has the value that is too large for R to handle
# Remove that specific gene (row) from the data
# (It's better to remove it than to cap it, because the batch correction failed for this gene)
adjusted_counts <- adjusted_counts[rowSums(adjusted_counts > 2147483647) == 0, ]

# number of overflow genes
sum(rowSums(adjusted_counts > 2147483647) > 0)

# Check the range again to be sure
range(adjusted_counts)

sum(is.infinite(adjusted_counts))
sum(is.nan(adjusted_counts))

# Build DESeq2 model 
dds <- DESeqDataSetFromMatrix(round(adjusted_counts),
                              metadata,
                              design = ~ Hours.post.inoculation + Isolate)

dds <- estimateSizeFactors(dds)
# Standard filter: keep genes with >= 10 counts in at least 3 samples
idx <- rowSums(counts(dds, normalized=TRUE) >= 10 ) >= 3
dds <- dds[idx,]

# normalize
dds <- varianceStabilizingTransformation(dds)

# dir.create("data")
plotPCA(dds, intgroup = c("Hours.post.inoculation","Isolate"))

# Perform PCA with different shapes for each population
pcaData <- plotPCA(dds, intgroup = c("Hours.post.inoculation","Isolate"), returnData = TRUE) 
pcaData$Hours.post.inoculation <- as.factor(pcaData$Hours.post.inoculation)
pcaData$Isolate <- as.factor(pcaData$Isolate)

# PCA plot with label (water translucent)
pca_batch_label <- ggplot(pcaData, aes(x = PC1, y = PC2,
                                       color = Hours.post.inoculation, shape = Isolate,
                                       label = Hours.post.inoculation,
                                       alpha = Isolate)) +
  geom_point(size = 4) +
  geom_text(vjust = 1.5, size = 7, family = "Times New Roman") +
  labs(
    title = "PCA Plot after batch correction",
    x = paste0("PC1: ", round(100*attr(pcaData, "percentVar")[1], 2), "%"),
    y = paste0("PC2: ", round(100*attr(pcaData, "percentVar")[2], 2), "%")
  ) +
  scale_color_manual(name = "Hours post inoculation",
                     values = palette.colors(8, "Okabe-Ito")) +
  scale_shape_manual(values = c("water" = 5, "E1" = 17, "Q5" = 4)) +
  scale_alpha_manual(values = c("water" = 0.3, "E1" = 0.9, "Q5" = 0.9)) +
  theme_minimal(base_size = 44, base_family = "Times New Roman") +
  theme(panel.border = element_rect(fill = NA, color = "black"),
        legend.position = "bottom",
        legend.text     = element_text(size = 24),
        legend.title    = element_text(size = 24))

pca_batch_label

# saving the plots
ggsave("DeSeq2/chardonay/Figures/PCA_after_batch_lables.png", plot = pca_batch_label,
       width = 16, height = 16, units = "in", dpi = 600,
       type = "cairo", bg = "white")
ggsave("DeSeq2/chardonay/Figures/PCA_after_batch_lables.pdf", plot = pca_batch_label,
       width = 16, height = 16, units = "in", device = cairo_pdf)

# PCA plot with no label (water translucent)
pca_batch <- ggplot(pcaData, aes(x = PC1, y = PC2,
                                 color = Hours.post.inoculation,
                                 shape = Isolate,
                                 alpha = Isolate)) +
  geom_point(size = 4) +
  labs(
    title = "PCA Plot after batch correction",
    x = paste0("PC1: ", round(100*attr(pcaData, "percentVar")[1], 2), "%"),
    y = paste0("PC2: ", round(100*attr(pcaData, "percentVar")[2], 2), "%")
  ) +
  scale_color_manual(name = "Hours post inoculation",
                     values = palette.colors(8, "Okabe-Ito")) +
  scale_shape_manual(values = c("water" = 5, "E1" = 17, "Q5" = 4)) +
  scale_alpha_manual(values = c("water" = 0.3, "E1" = 0.9, "Q5" = 0.9)) +
  theme_minimal(base_size = 44, base_family = "Times New Roman") +
  theme(panel.border = element_rect(fill = NA, color = "black"),
        legend.position = "bottom",
        legend.text     = element_text(size = 24),
        legend.title    = element_text(size = 24))

pca_batch

# saving the plots
ggsave("DeSeq2/chardonay/Figures/PCA_after_batch.png", plot = pca_batch,
       width = 16, height = 16, units = "in", dpi = 600,
       type = "cairo", bg = "white")
ggsave("DeSeq2/chardonay/Figures/PCA_after_batch.pdf", plot = pca_batch,
       width = 16, height = 16, units = "in", device = cairo_pdf)

# batch correction seems to make an improvement 
x <- adjusted_counts[, metadata$Sample_IDs, drop = FALSE]

# writing the adjusted counts to the folder
dir.create("DeSeq2/chardonay/Adjusted_data", recursive = TRUE, showWarnings = FALSE)
chardonay_adjusted_counts <- adjusted_counts[, metadata$Sample_IDs, drop = FALSE]

# writing the data
write.csv(chardonay_adjusted_counts,"DeSeq2/chardonay/Adjusted_data/chardonay_adjusted_counts.csv")

#### DGE using DeSeq2 ------
# reordering data frame in desired order
x <- adjusted_counts[, metadata$Sample_IDs, drop = FALSE]

# Build DESeq2 model 
dds <- DESeqDataSetFromMatrix(round(adjusted_counts),
                              metadata,
                              design = ~ Hours.post.inoculation + Isolate)

dds <- estimateSizeFactors(dds)
# Standard filter: keep genes with >= 10 counts in at least 3 samples
idx <- rowSums(counts(dds, normalized=TRUE) >= 10 ) >= 3
dds <- dds[idx,]

# running the Deseq2
dds <- DESeq(dds)

# VST-normalized expression matrix (genes x samples) for downstream plots
vsd <- varianceStabilizingTransformation(dds)
write.csv(assay(vsd), "DeSeq2/chardonay/Adjusted_data/chardonay_vst_matrix.csv")

# getting results out
resultsNames(dds)

res <- results(dds)
res

# summary of res
summary(res)

## running contrast
# --- NEW CONTRASTS LOGIC ---

# Combine Isolate and Time (e.g., E1_2, Q5_4) so we can compare any pair
dds$group <- factor(paste0(dds$Isolate, "_", dds$Hours.post.inoculation))
design(dds) <- ~ group
dds <- DESeq(dds) # Re-running with the group design

# Helper function to save results into specific subdirectories
save_de_res <- function(res_obj, subdir, filename) {
  res_de <- subset(res_obj, padj <= 0.01 & (abs(log2FoldChange) >= 1))
  path <- paste0("DeSeq2/chardonay/results/", subdir, "/")
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  write.csv(res_de, file = paste0(path, filename))
}


# 1. Isolate E1: Time-wise comparisons
save_de_res(results(dds, contrast = c("group", "E1_4",  "E1_2"),  alpha = 0.01), 
            "E1_TimeCourse", "E1_4h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "E1_8",  "E1_4"),  alpha = 0.01), 
            "E1_TimeCourse", "E1_8h_vs_4h.csv")
save_de_res(results(dds, contrast = c("group", "E1_12", "E1_8"),  alpha = 0.01),
            "E1_TimeCourse", "E1_12h_vs_8h.csv")
save_de_res(results(dds, contrast = c("group", "E1_24", "E1_12"), alpha = 0.01), 
            "E1_TimeCourse", "E1_24h_vs_12h.csv")
save_de_res(results(dds, contrast = c("group", "E1_48", "E1_24"), alpha = 0.01), 
            "E1_TimeCourse", "E1_48h_vs_24h.csv")
save_de_res(results(dds, contrast = c("group", "E1_72", "E1_48"), alpha = 0.01), 
            "E1_TimeCourse", "E1_72h_vs_48h.csv")
save_de_res(results(dds, contrast = c("group", "E1_96", "E1_72"), alpha = 0.01), 
            "E1_TimeCourse", "E1_96h_vs_72h.csv")

# 2. Isolate Q5: Time-wise comparisons
save_de_res(results(dds, contrast = c("group", "Q5_4",  "Q5_2"),  alpha = 0.01),
            "Q5_TimeCourse", "Q5_4h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_8",  "Q5_4"),  alpha = 0.01), 
            "Q5_TimeCourse", "Q5_8h_vs_4h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_12", "Q5_8"),  alpha = 0.01), 
            "Q5_TimeCourse", "Q5_12h_vs_8h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_24", "Q5_12"), alpha = 0.01), 
            "Q5_TimeCourse", "Q5_24h_vs_12h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_48", "Q5_24"), alpha = 0.01),
            "Q5_TimeCourse", "Q5_48h_vs_24h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_72", "Q5_48"), alpha = 0.01),
            "Q5_TimeCourse", "Q5_72h_vs_48h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_96", "Q5_72"), alpha = 0.01),
            "Q5_TimeCourse", "Q5_96h_vs_72h.csv")

# 3. Between Isolate Comparisons (Q5 vs E1 at each time point; E1 = baseline,
#    so positive log2FC = higher in Q5 — matches the WGCNA isolate coding)
save_de_res(results(dds, contrast = c("group", "Q5_2",  "E1_2"),  alpha = 0.01),
            "Between_Isolates", "Time_2h_Q5_vs_E1.csv")
save_de_res(results(dds, contrast = c("group", "Q5_4",  "E1_4"),  alpha = 0.01),
            "Between_Isolates", "Time_4h_Q5_vs_E1.csv")
save_de_res(results(dds, contrast = c("group", "Q5_8",  "E1_8"),  alpha = 0.01),
            "Between_Isolates", "Time_8h_Q5_vs_E1.csv")
save_de_res(results(dds, contrast = c("group", "Q5_12", "E1_12"), alpha = 0.01),
            "Between_Isolates", "Time_12h_Q5_vs_E1.csv")
save_de_res(results(dds, contrast = c("group", "Q5_24", "E1_24"), alpha = 0.01),
            "Between_Isolates", "Time_24h_Q5_vs_E1.csv")
save_de_res(results(dds, contrast = c("group", "Q5_48", "E1_48"), alpha = 0.01),
            "Between_Isolates", "Time_48h_Q5_vs_E1.csv")
save_de_res(results(dds, contrast = c("group", "Q5_72", "E1_72"), alpha = 0.01),
            "Between_Isolates", "Time_72h_Q5_vs_E1.csv")
save_de_res(results(dds, contrast = c("group", "Q5_96", "E1_96"), alpha = 0.01),
            "Between_Isolates", "Time_96h_Q5_vs_E1.csv")

# 4. Control (water): Time-wise comparisons
save_de_res(results(dds, contrast = c("group", "water_4",  "water_2"),  alpha = 0.01),
            "Cont_TimeCourse", "Cont_4h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "water_8",  "water_4"),  alpha = 0.01),
            "Cont_TimeCourse", "Cont_8h_vs_4h.csv")
save_de_res(results(dds, contrast = c("group", "water_12", "water_8"),  alpha = 0.01),
            "Cont_TimeCourse", "Cont_12h_vs_8h.csv")
save_de_res(results(dds, contrast = c("group", "water_24", "water_12"), alpha = 0.01),
            "Cont_TimeCourse", "Cont_24h_vs_12h.csv")
save_de_res(results(dds, contrast = c("group", "water_48", "water_24"), alpha = 0.01),
            "Cont_TimeCourse", "Cont_48h_vs_24h.csv")
save_de_res(results(dds, contrast = c("group", "water_72", "water_48"), alpha = 0.01),
            "Cont_TimeCourse", "Cont_72h_vs_48h.csv")
save_de_res(results(dds, contrast = c("group", "water_96", "water_72"), alpha = 0.01),
            "Cont_TimeCourse", "Cont_96h_vs_72h.csv")

# 5. Control vs E1 at each time point
save_de_res(results(dds, contrast = c("group", "E1_2",  "water_2"),  alpha = 0.01),
            "Cont_vs_E1", "Time_2h_E1_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "E1_4",  "water_4"),  alpha = 0.01),
            "Cont_vs_E1", "Time_4h_E1_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "E1_8",  "water_8"),  alpha = 0.01),
            "Cont_vs_E1", "Time_8h_E1_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "E1_12", "water_12"), alpha = 0.01),
            "Cont_vs_E1", "Time_12h_E1_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "E1_24", "water_24"), alpha = 0.01),
            "Cont_vs_E1", "Time_24h_E1_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "E1_48", "water_48"), alpha = 0.01),
            "Cont_vs_E1", "Time_48h_E1_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "E1_72", "water_72"), alpha = 0.01),
            "Cont_vs_E1", "Time_72h_E1_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "E1_96", "water_96"), alpha = 0.01),
            "Cont_vs_E1", "Time_96h_E1_vs_Cont.csv")

# 6. Control vs Q5 at each time point
save_de_res(results(dds, contrast = c("group", "Q5_2",  "water_2"),  alpha = 0.01),
            "Cont_vs_Q5", "Time_2h_Q5_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "Q5_4",  "water_4"),  alpha = 0.01),
            "Cont_vs_Q5", "Time_4h_Q5_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "Q5_8",  "water_8"),  alpha = 0.01),
            "Cont_vs_Q5", "Time_8h_Q5_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "Q5_12", "water_12"), alpha = 0.01),
            "Cont_vs_Q5", "Time_12h_Q5_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "Q5_24", "water_24"), alpha = 0.01),
            "Cont_vs_Q5", "Time_24h_Q5_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "Q5_48", "water_48"), alpha = 0.01),
            "Cont_vs_Q5", "Time_48h_Q5_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "Q5_72", "water_72"), alpha = 0.01),
            "Cont_vs_Q5", "Time_72h_Q5_vs_Cont.csv")
save_de_res(results(dds, contrast = c("group", "Q5_96", "water_96"), alpha = 0.01),
            "Cont_vs_Q5", "Time_96h_Q5_vs_Cont.csv")

# 6b. Baseline time-course (each timepoint vs the 2 hpi baseline, within group).
#     ADDITIVE block — the sequential contrasts above measure step-to-step change;
#     these cumulative-vs-baseline contrasts capture genes that ramp up gradually
#     (e.g. WGCNA hub genes) which sequential steps miss. Same group design, same
#     save_de_res() helper/thresholds; results go to separate *_vs_baseline folders.
#     NOTE: the mock/water baseline series is kept so infected-vs-baseline changes
#     can still be corrected for the circadian/developmental drift seen in mock.
# E1 vs 2 hpi
save_de_res(results(dds, contrast = c("group", "E1_4",  "E1_2"), alpha = 0.01),
            "E1_TimeCourse_vs_baseline", "E1_4h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "E1_8",  "E1_2"), alpha = 0.01),
            "E1_TimeCourse_vs_baseline", "E1_8h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "E1_12", "E1_2"), alpha = 0.01),
            "E1_TimeCourse_vs_baseline", "E1_12h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "E1_24", "E1_2"), alpha = 0.01),
            "E1_TimeCourse_vs_baseline", "E1_24h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "E1_48", "E1_2"), alpha = 0.01),
            "E1_TimeCourse_vs_baseline", "E1_48h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "E1_72", "E1_2"), alpha = 0.01),
            "E1_TimeCourse_vs_baseline", "E1_72h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "E1_96", "E1_2"), alpha = 0.01),
            "E1_TimeCourse_vs_baseline", "E1_96h_vs_2h.csv")
# Q5 vs 2 hpi
save_de_res(results(dds, contrast = c("group", "Q5_4",  "Q5_2"), alpha = 0.01),
            "Q5_TimeCourse_vs_baseline", "Q5_4h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_8",  "Q5_2"), alpha = 0.01),
            "Q5_TimeCourse_vs_baseline", "Q5_8h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_12", "Q5_2"), alpha = 0.01),
            "Q5_TimeCourse_vs_baseline", "Q5_12h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_24", "Q5_2"), alpha = 0.01),
            "Q5_TimeCourse_vs_baseline", "Q5_24h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_48", "Q5_2"), alpha = 0.01),
            "Q5_TimeCourse_vs_baseline", "Q5_48h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_72", "Q5_2"), alpha = 0.01),
            "Q5_TimeCourse_vs_baseline", "Q5_72h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "Q5_96", "Q5_2"), alpha = 0.01),
            "Q5_TimeCourse_vs_baseline", "Q5_96h_vs_2h.csv")
# Control (water/mock) vs 2 hpi
save_de_res(results(dds, contrast = c("group", "water_4",  "water_2"), alpha = 0.01),
            "Cont_TimeCourse_vs_baseline", "Cont_4h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "water_8",  "water_2"), alpha = 0.01),
            "Cont_TimeCourse_vs_baseline", "Cont_8h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "water_12", "water_2"), alpha = 0.01),
            "Cont_TimeCourse_vs_baseline", "Cont_12h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "water_24", "water_2"), alpha = 0.01),
            "Cont_TimeCourse_vs_baseline", "Cont_24h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "water_48", "water_2"), alpha = 0.01),
            "Cont_TimeCourse_vs_baseline", "Cont_48h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "water_72", "water_2"), alpha = 0.01),
            "Cont_TimeCourse_vs_baseline", "Cont_72h_vs_2h.csv")
save_de_res(results(dds, contrast = c("group", "water_96", "water_2"), alpha = 0.01),
            "Cont_TimeCourse_vs_baseline", "Cont_96h_vs_2h.csv")

# 7. Overall Q5 vs E1 (pooled across all timepoints, controlling for time; E1 = baseline)
design(dds) <- ~ Hours.post.inoculation + Isolate
dds <- DESeq(dds)
save_de_res(results(dds, contrast = c("Isolate", "Q5", "E1"), alpha = 0.01),
            "Between_Isolates", "Overall_Q5_vs_E1.csv")




