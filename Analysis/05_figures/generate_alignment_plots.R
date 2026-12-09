# script to geneerate alignment plots for fungal and host
rm(list=ls())

# loading libraries
library(readxl)
library(ggplot2)
library(tidyr)
library(dplyr)
library(scales)
library(stringr)
library(Cairo)

setwd(file.path(Sys.getenv("DUAL_RNASEQ_DIR", "."), "Analysis/Alignment_matrices"))

# Read the data. Alignment was sequential: all reads -> Chardonnay, then the
# host-unmapped reads ("Total Input Reads for EnFRAME") -> E. necator (EnFRAME).
df <- read_excel("alignement_matrices.xlsx") %>%
  filter(!is.na(Sample)) %>%
  mutate(
    Treatment        = str_extract(Sample, "^[^-_]+"),
    Treatment_Factor = factor(Treatment, levels = c("Cont", "E1", "Q5")),
    Time             = as.numeric(str_extract(Sample, "(\\d+)(?=hpi)")),
    Rep              = str_extract(Sample, "R\\d+$"),
    Short_Label      = paste0(Time, "hpi ", Rep)
  ) %>%
  arrange(Treatment_Factor, Time, Rep) %>%
  mutate(Short_Label = factor(Short_Label, levels = unique(Short_Label)))

# --- Data set 1: all reads (host / pathogen / rest) ---
# "Unmapped" = everything not uniquely mapped to either genome
all_long <- df %>%
  mutate(
    Chardonnay = `Uniquely Mapped Reads to Chardonay`,
    Eryne      = `Uniquely Mapped Reads to EnFRAME`,
    Unmapped   = `Total Input Reads` - (Chardonnay + Eryne)
  ) %>%
  pivot_longer(cols = c(Chardonnay, Eryne, Unmapped),
               names_to = "Category", values_to = "Reads") %>%
  filter(!is.na(Reads)) %>%
  mutate(Category = factor(Category,
                           levels = c("Unmapped", "Eryne", "Chardonnay"),
                           labels = c("Unmapped","E. necator (Pathogen)",
                                      "Chardonnay (Host)")))

all_long
# --- Data set 2: fungal step only (bar = reads input to EnFRAME) ---
fungal_long <- df %>%
  filter(!is.na(`Total Input Reads for EnFRAME`)) %>%
  mutate(
    Fungal_Aligned    = `Uniquely Mapped Reads to EnFRAME`,
    Fungal_NotAligned = `Total Input Reads for EnFRAME` - Fungal_Aligned
  ) %>%
  pivot_longer(cols = c(Fungal_Aligned, Fungal_NotAligned),
               names_to = "Category", values_to = "Reads") %>%
  filter(!is.na(Reads)) %>%
  mutate(Category = factor(Category,
                           levels = c("Fungal_NotAligned", "Fungal_Aligned"),
                           labels = c("Not aligned to E. necator", "Aligned to E. necator")))

# Colours
SPECIES_COLS <- c(
  "Chardonnay (Host)"     = "#2d6a4f",
  "E. necator (Pathogen)" = "#7b2d8b",
  "Unmapped"              = "#d0d0d0"
)
FUNGAL_COLS <- c(
  "Aligned to E. necator"     = "#7b2d8b",
  "Not aligned to E. necator" = "#d0d0d0"
)

# Treatment facet labels
treatment_labs <- c(Cont = "Control (water)", E1 = "EnFRAME01", Q5 = "BPPQ.5")

# Publication theme
pub_theme <- theme_classic(base_size = 30) +
  theme(
    text               = element_text(family = "Times New Roman"),
    strip.background  = element_rect(fill = "#f0f0f0", color = "black", linewidth = 0.6),
    strip.text         = element_text(face = "bold", size = 26),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks         = element_line(color = "black", linewidth = 0.6),
    axis.ticks.length  = unit(0.15, "cm"),
    axis.ticks.x       = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1, vjust = 1,
                                      size = 28, color = "black"),
    axis.text.y        = element_text(color = "black", size = 28),
    axis.title         = element_text(face = "bold", size = 40),
    legend.title       = element_text(face = "bold", size = 28),
    legend.text        = element_text(size = 28),
    legend.position    = "bottom",
    legend.key.size    = unit(0.4, "cm"),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    panel.spacing      = unit(0.6, "lines")
  )

# Italicize the species name in legend/title text with plotmath,
# e.g. "Aligned to E. necator" -> paste("Aligned to ", italic("E. necator"), "")
italic_sp <- function(x) {
  str2expression(paste0('paste("',
                        str_replace_all(x, "E\\. necator", '", italic("E. necator"), "'),
                        '")'))
}

# Stacked bar per sample; percent = TRUE stacks to 100%.
# Saves <prefix>.png (600 dpi), .svg and .pdf.
stacked_bar <- function(data, cols, legend, ylab, prefix, percent = FALSE, title = NULL) {
  y_scale <- if (percent) {
    scale_y_continuous(labels = label_percent(), breaks = seq(0, 1, by = 0.1), expand = c(0, 0))
  } else {
    scale_y_continuous(labels = label_comma(), breaks = pretty_breaks(n = 6),
                       expand = expansion(mult = c(0, 0.04)))
  }
  p <- ggplot(data, aes(x = Short_Label, y = Reads, fill = Category)) +
    geom_bar(stat = "identity", position = if (percent) "fill" else "stack",
             width = 0.85, color = NA) +
    facet_grid(~ Treatment_Factor, scales = "free_x", space = "free_x",
               labeller = labeller(Treatment_Factor = treatment_labs)) +
    scale_fill_manual(values = cols, name = legend, labels = italic_sp) +
    # label only the first replicate (R1) with its timepoint
    scale_x_discrete(labels = function(x) ifelse(grepl("R1$", x), sub(" R1$", "", x), "")) +
    y_scale +
    labs(x = NULL, y = ylab, title = if (!is.null(title)) italic_sp(title)) +
    pub_theme

  ggsave(paste0(prefix, ".png"), plot = p, width = 16, height = 8, dpi = 600)
  ggsave(paste0(prefix, ".svg"), plot = p, width = 16, height = 8)  # via svglite
  ggsave(paste0(prefix, ".pdf"), plot = p, width = 16, height = 8, device = cairo_pdf)
  invisible(p)
}

# All reads: host vs pathogen vs unmapped
stacked_bar(all_long, SPECIES_COLS, "Mapping category", "Number of reads",
            "alignment_stacked_bar_counts")
stacked_bar(all_long, SPECIES_COLS, "Mapping category", "Percentage of total reads",
            "alignment_stacked_bar_percentage", percent = TRUE)

# Fungal step only: share of host-unmapped reads that aligned to E. necator
stacked_bar(fungal_long, FUNGAL_COLS, "Mapping category", "Reads input to fungal alignment",
            "fungal_alignment_counts",
            title = "Fungal (E. necator) alignment per sample")
stacked_bar(fungal_long, FUNGAL_COLS, "Mapping category", "Percentage of input reads",
            "fungal_alignment_percentage", percent = TRUE)

message("All alignment plots saved.")

