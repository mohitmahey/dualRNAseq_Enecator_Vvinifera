# Diverging GO + KEGG enrichment bar chart per Chardonnay (Vitis vinifera) module
rm(list = ls())

# loading libraries
library(ggplot2)
library(dplyr)
library(ggh4x)

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis"))

## CONFIG --------------------------------------------------------------------------

# Edit to list every module you want plotted (one figure per module).
# The 7 modules-of-interest in WGCNA_chardonnay.R
# (hpi_modules: darkgreen, cyan, blue, orangered4; isolate_modules: antiquewhite4,
#  darkturquoise, green).
# modules     <- c("darkgreen", "cyan","blue","orangered4","antiquewhite4","darkturquoise","green",
#                  # cross-species partners of eryne brown (|r| >= 0.6)
#                  "orange","yellowgreen","plum","skyblue2")

modules <- c("antiquewhite4", "green", "darkturquoise")
n_per_cat   <- 8        # top terms per category (by P)
out_dir     <- "WGCNA/chardonay/Figures/enrichment_barplots"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# category level set
cat_levels <- c("GO MF", "GO BP", "GO CC", "KEGG", "Number of genes")

# category colors to use
cat_cols   <- c("GO MF" = "#7FB3D5", "GO CC" = "#9B59B6", "GO BP" = "#E6B800",
                "KEGG"  = "#16A085", "Number of genes" = "#27408B")

## HELPERS -------------------------------------------------------------------------

# function reading GO terms
read_go <- function(mod, ont) {
  f <- sprintf("WGCNA/chardonay/GO-term_analysis/%s/%s_%s_significant_with_genes_and_padj.csv",
               mod, mod, ont)
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, stringsAsFactors = FALSE)
  if (!nrow(d)) return(NULL)
  data.frame(term = d$Term, count = d$Significant, p = d$p_raw,
             category = paste("GO", ont), stringsAsFactors = FALSE)
}

read_kegg <- function(mod) {
  f <- sprintf("WGCNA/chardonay/KEGG_analysis/%s/%s_KEGG_significant.csv", mod, mod)
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, stringsAsFactors = FALSE)
  if (!nrow(d)) return(NULL)
  data.frame(term = sub(" - Vitis vinifera \\(wine grape\\)$", "", d$Description),
             count = d$Count, p = d$p.adjust,
             category = "KEGG", stringsAsFactors = FALSE)
}

## PER-MODULE PLOTS ----------------------------------------------------------------

for (mod in modules) {
  df <- bind_rows(read_go(mod, "BP"), read_go(mod, "MF"), read_go(mod, "CC"),
                  read_kegg(mod))
  if (is.null(df) || !nrow(df)) { message("[", mod, "] no terms - skipping"); next }

  # top n per category, then order terms by category block + significance
  df <- df %>%
    mutate(p = pmax(p, 1e-300), neglogp = -log10(p),
           term = stringr::str_wrap(term, width = 45)) %>%
    group_by(category) %>% slice_min(p, n = n_per_cat, with_ties = FALSE) %>% ungroup() %>%
    mutate(category = factor(category, levels = cat_levels))
  # y axis order
  y_order <- c("KEGG", "GO CC", "GO BP", "GO MF")
  df <- df %>% arrange(factor(as.character(category), levels = y_order), neglogp)
  df$term <- factor(make.unique(as.character(df$term)),
                    levels = make.unique(as.character(df$term)))

  # long frame: each term twice, with REAL values (no rescaling)
  # left side = -log10P (colored by category), right side = gene count (navy)
  long <- bind_rows(
    mutate(df, side = "-log10(P)",  value = neglogp, fill = as.character(category)),
    mutate(df, side = "Gene count", value = count,   fill = "Number of genes"))
  long$side <- factor(long$side, levels = c("-log10(P)", "Gene count"))
  long$fill <- factor(long$fill, levels = cat_levels)

  # two facets with their own x scale; left one reversed so bars grow leftward
  p <- ggplot(long, aes(x = value, y = term, fill = fill)) +
    geom_col(width = 0.85) +
    geom_text(data = subset(long, side == "Gene count"), aes(label = value),
              hjust = -0.15, size = 11, color = "grey20", family = "Times New Roman") +
    facet_grid2(. ~ side, scales = "free_x", switch = "x") +
    facetted_pos_scales(x = list(
      scale_x_reverse(expand = expansion(mult = c(0.02, 0))),
      scale_x_continuous(expand = expansion(mult = c(0, 0.12))))) +
    scale_fill_manual(values = cat_cols, name = NULL,   # only categories present in this module
                      breaks = cat_levels[cat_levels %in% long$fill],
                      limits = cat_levels[cat_levels %in% long$fill]) +
    labs(x = NULL, y = NULL, title = paste0("VV", mod, " module: GO & KEGG enrichment")) +
    theme_classic(base_size = 20, base_family = "Times New Roman") +
    theme(axis.text.y      = element_text(size = 34, lineheight = 0.85),
          plot.title       = element_text(hjust = 0.5, size = 34),
          axis.text.x      = element_text(size = 32),          # numbers under the x-axis
          axis.ticks       = element_line(linewidth = 0.6),    # tick mark thickness
          axis.ticks.length = unit(5, "pt"),                   # tick mark length (default 2.75 pt)
          legend.position  = "bottom",
          legend.text      = element_text(size = 34),          # legend labels
          legend.key.size  = unit(0.8, "cm"),                  # colored squares
          legend.key.spacing.y = unit(4, "pt"),                # space between entries
          panel.spacing.x  = unit(0, "pt"),        # panels touch -> one figure, shared center line
          strip.placement  = "outside",            # strip labels sit below the axis as x titles
          strip.background = element_blank(),
          strip.text       = element_text(size = 34),
          panel.border     = element_rect(fill = NA, color = "black", linewidth = 0.5))

  n_terms <- sum(stringr::str_count(levels(df$term), "\n") + 1)   # label lines, incl. wrapped
  ggsave(file.path(out_dir, paste0(mod, "_GO_KEGG_barplot.pdf")), p,
         width = 24, height = max(12, n_terms * 0.75), units = "in",
         device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(mod, "_GO_KEGG_barplot.png")), p,
         width = 24, height = max(12, n_terms * 0.75), units = "in",
         dpi = 600, bg = "white")
  cat(sprintf("[%s] %d terms plotted\n", mod, n_terms))
}
