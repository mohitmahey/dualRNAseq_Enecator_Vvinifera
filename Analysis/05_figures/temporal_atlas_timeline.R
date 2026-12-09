# =============================================================================
# temporal_atlas_timeline.R
#
# Dual-species TEMPORAL ATLAS for the Chardonnay x Erysiphe necator dual RNA-seq.
#
# This is a STANDALONE, read-only synthesis script. It does NOT touch the
# established WGCNA pipeline scripts. It reads the per-module eigengene objects
# already saved by WGCNA_eryne.R / WGCNA_chardonnay.R and the topGO outputs,
# and assembles them into a single "what happens when" view across the 8
# timepoints (2, 4, 8, 12, 24, 48, 72, 96 hpi) for host and pathogen together.
#
# Conceptual analog to Bonarota et al. 2025 (MPMI) dual single-nucleus atlas:
#   - Their axis is CELL TYPE (single-nucleus). Ours is TIME (bulk, 8 hpi).
#   - Their modules map to cell types; our modules map to temporal waves.
#
# Outputs (WGCNA/temporal_atlas/):
#   - temporal_atlas_timeline.{tiff,pdf,rds}  module eigengene trajectories
#   - temporal_atlas_heatmap.{tiff,pdf,rds}   modules x hpi, ordered by peak time
#   - module_trajectories.csv                 tidy mean +/- SE table
#   - module_peak_times.csv                   time-of-peak per module
#
# Run from the Analysis/ directory:  Rscript WGCNA/scripts/temporal_atlas_timeline.R
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ggrepel)
})

# --- locate the Analysis/ directory regardless of where R is launched ---------
if (file.exists("Analysis.Rproj")) {
  # already in Analysis/
} else if (file.exists("Analysis/Analysis.Rproj")) {
  setwd("Analysis")
}

HPI_LEVELS <- c(2, 4, 8, 12, 24, 48, 72, 96)
OUT_DIR    <- "WGCNA/temporal_atlas"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# 1. Loaders
# -----------------------------------------------------------------------------

# Extract the embedded per-sample data frame from a saved ggplot eigengene rds.
load_eigengene_rds <- function(path, species) {
  p <- readRDS(path)
  d <- if (inherits(p, "ggplot")) p$data else p
  d <- as.data.frame(d)

  # tolerate small naming differences across the two WGCNA scripts
  ev_col  <- grep("^Eigenvalue", names(d), ignore.case = TRUE, value = TRUE)[1]
  hpi_col <- grep("Hours.post", names(d), ignore.case = TRUE, value = TRUE)[1]
  mod_col <- grep("^Module",     names(d), ignore.case = TRUE, value = TRUE)[1]
  iso_col <- grep("^Isolate",    names(d), ignore.case = TRUE, value = TRUE)[1]

  module_name <- if (!is.na(mod_col)) {
    sub("^ME", "", as.character(d[[mod_col]]))
  } else {
    # fall back to the filename stem (e.g. "turquoise_eigenvalues.rds")
    sub("_eigenvalues.*", "", basename(path))
  }

  tibble(
    Species    = species,
    Module     = module_name,
    Isolate    = if (!is.na(iso_col)) as.character(d[[iso_col]]) else NA_character_,
    hpi        = as.numeric(as.character(d[[hpi_col]])),
    eigengene  = as.numeric(d[[ev_col]])
  )
}

gather_species <- function(dir, species) {
  files <- list.files(dir, pattern = "_eigenvalues\\.rds$", full.names = TRUE)
  if (length(files) == 0) {
    warning("No eigengene rds found in ", dir); return(tibble())
  }
  map_dfr(files, load_eigengene_rds, species = species)
}

# Top biological-process GO term per module -> a human-readable function label.
top_go_label <- function(module, go_root) {
  f <- file.path(go_root, module,
                 paste0(module, "_BP_significant_with_genes_and_padj.csv"))
  if (!file.exists(f)) return(NA_character_)
  go <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(go) || nrow(go) == 0) return(NA_character_)
  padj_col <- grep("p_adj|p\\.adj|padj|weightFisher|p_raw",
                   names(go), ignore.case = TRUE, value = TRUE)[1]
  term_col <- grep("^Term$", names(go), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(term_col)) return(NA_character_)
  if (!is.na(padj_col)) go <- go[order(suppressWarnings(as.numeric(go[[padj_col]]))), ]
  as.character(go[[term_col]][1])
}

# -----------------------------------------------------------------------------
# 2. Assemble the long table
# -----------------------------------------------------------------------------

eryne <- gather_species("WGCNA/eryne/Results/module_plots",
                        "Erysiphe necator (pathogen)")
# chardonnay per-module eigengenes live under the hpi/ subfolder
chard_dir <- "WGCNA/chardonay/Results/module_plots/hpi"
if (!dir.exists(chard_dir)) chard_dir <- "WGCNA/chardonay/Results/module_plots"
chard <- gather_species(chard_dir, "Chardonnay (host)")

raw <- bind_rows(eryne, chard) |>
  filter(hpi %in% HPI_LEVELS)

# -----------------------------------------------------------------------------
# 2b. Sign check on module eigengenes (advisor flag #2)
# WGCNA module-eigengene sign (PC1) is arbitrary: a sign-flipped ME turns a
# real peak into an apparent trough. Where per-module VST is available we
# correlate the eigengene with the mean expression of the module's genes and
# flip if negative. Modules without saved VST are reported as "unverified".
# -----------------------------------------------------------------------------
eryne_vst_dir <- "WGCNA/eryne/Results/heatmaps/module"
sign_for_module <- function(module, species, per_sample) {
  if (!grepl("necator", species)) return(c(sign = 1, status = "unverified"))
  f <- file.path(eryne_vst_dir, paste0(module, "_vst_heatmap.csv"))
  if (!file.exists(f)) return(c(sign = 1, status = "unverified"))
  v <- tryCatch(read.csv(f, check.names = FALSE), error = function(e) NULL)
  if (is.null(v)) return(c(sign = 1, status = "unverified"))
  num <- v[, sapply(v, is.numeric), drop = FALSE]            # gene x condition
  cond_mean <- colMeans(num, na.rm = TRUE)                   # mean module expr
  key <- tolower(gsub("\\s|hpi|h$", "", names(cond_mean)))   # "E1 2h" -> "e12"
  eg <- per_sample |>
    mutate(k = tolower(paste0(Isolate, hpi))) |>
    group_by(k) |> summarise(eg = mean(eigengene), .groups = "drop")
  m <- tibble(k = key, expr = as.numeric(cond_mean)) |> inner_join(eg, by = "k")
  if (nrow(m) < 4) return(c(sign = 1, status = "unverified"))
  r <- suppressWarnings(cor(m$expr, m$eg))
  c(sign = ifelse(is.na(r) || r >= 0, 1, -1),
    status = ifelse(is.na(r) || r >= 0, "verified+", "FLIPPED"))
}

sign_tbl <- raw |> distinct(Species, Module) |>
  rowwise() |>
  mutate(res = list(sign_for_module(Module, Species,
                                    filter(raw, Species == .env$Species,
                                           Module == .env$Module)))) |>
  mutate(sign = as.numeric(res["sign"]), sign_status = res["status"]) |>
  select(-res) |> ungroup()
message("\n--- eigengene sign check ---")
print(sign_tbl |> select(Species, Module, sign, sign_status), n = Inf)

raw <- raw |> left_join(sign_tbl |> select(Species, Module, sign),
                        by = c("Species", "Module")) |>
  mutate(eigengene = eigengene * sign)

# -----------------------------------------------------------------------------
# 2c. Infection signal per module per timepoint (advisor flag #1)
#   Host (Chardonnay) carries a "water" mock -> use INFECTED - MOCK so the
#     trajectory reflects the response to the pathogen, not the leaf's own
#     circadian/developmental drift over 96 h.
#   Pathogen (E. necator) has no mock (fungus only present in infected) -> use
#     the mean infected eigengene directly.
# -----------------------------------------------------------------------------
grp_summ <- function(df) df |>
  summarise(m = mean(eigengene, na.rm = TRUE),
            se = sd(eigengene, na.rm = TRUE) / sqrt(sum(!is.na(eigengene))),
            n = sum(!is.na(eigengene)), .groups = "drop")

inf <- raw |> filter(Isolate %in% c("E1", "Q5") | is.na(Isolate)) |>
  group_by(Species, Module, hpi) |> grp_summ() |>
  rename(m_inf = m, se_inf = se, n_inf = n)
mock <- raw |> filter(Isolate %in% "water") |>
  group_by(Species, Module, hpi) |> grp_summ() |>
  rename(m_mock = m, se_mock = se, n_mock = n)

traj <- left_join(inf, mock, by = c("Species", "Module", "hpi")) |>
  mutate(
    has_mock = !is.na(m_mock),
    value    = ifelse(has_mock, m_inf - m_mock, m_inf),       # infection signal
    se_eg    = ifelse(has_mock, sqrt(se_inf^2 + se_mock^2), se_inf),
    metric   = ifelse(has_mock, "infected - mock", "infected (no mock)")
  )

# z-score each module's trajectory across time so all modules share a y-axis
# and the figure reads as RELATIVE activation timing.
traj <- traj |>
  group_by(Species, Module) |>
  mutate(
    amplitude = max(value, na.rm = TRUE) - min(value, na.rm = TRUE),  # flag #3
    z       = as.numeric(scale(value)),
    se_z    = se_eg / sd(value, na.rm = TRUE)
  ) |>
  ungroup()

# Function label per module
go_roots <- c("Erysiphe necator (pathogen)" = "WGCNA/eryne/GO-term_analysis",
              "Chardonnay (host)"            = "WGCNA/chardonay/GO-term_analysis")
labels <- traj |>
  distinct(Species, Module) |>
  mutate(go_term = map2_chr(Module, Species, ~ top_go_label(.x, go_roots[[.y]]))) |>
  mutate(code  = paste0(ifelse(grepl("^Erysiphe", Species), "EN", "VV"), Module),
         label = ifelse(is.na(go_term), code, paste0(code, ": ", go_term))) |>
  select(-code)
traj <- left_join(traj, labels, by = c("Species", "Module"))

# Time-of-peak per module (for ordering + the heatmap)
peaks <- traj |>
  group_by(Species, Module) |>
  slice_max(z, n = 1, with_ties = FALSE) |>
  transmute(peak_hpi = hpi) |>
  ungroup()
traj <- left_join(traj, peaks, by = c("Species", "Module"))

write_csv(traj  |> arrange(Species, peak_hpi, Module, hpi),
          file.path(OUT_DIR, "module_trajectories.csv"))
write_csv(traj |> distinct(Species, Module, label, metric, peak_hpi, amplitude) |>
            arrange(Species, peak_hpi),
          file.path(OUT_DIR, "module_peak_times.csv"))

# -----------------------------------------------------------------------------
# 3. Figure A - module eigengene trajectories (line timeline)
# -----------------------------------------------------------------------------

# module name == valid R colour for every WGCNA module here
mod_colours <- traj |> distinct(Module) |> pull(Module)
names(mod_colours) <- mod_colours

end_labels <- traj |> group_by(Species, Module) |>
  slice_max(hpi, n = 1, with_ties = FALSE) |> ungroup()

make_timeline_panel <- function(df, ends, ttl) {
  ggplot(df, aes(hpi, z, colour = Module, group = Module)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey80") +
    geom_ribbon(aes(ymin = z - se_z, ymax = z + se_z, fill = Module),
                alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.6) +
    ggrepel::geom_text_repel(
      data = ends, aes(label = label), hjust = 0, direction = "y",
      size = 2.6, segment.size = 0.2, nudge_x = 0.06, xlim = c(NA, Inf),
      max.overlaps = Inf, show.legend = FALSE) +
    scale_colour_manual(values = mod_colours, guide = "none") +
    scale_fill_manual(values = mod_colours, guide = "none") +
    scale_x_continuous(trans = "log2", breaks = HPI_LEVELS,
                       expand = expansion(mult = c(0.02, 0.45))) +
    labs(title = ttl, x = "Hours post-inoculation (log scale)",
         y = "Module eigengene (z-scored over time)") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"))
}

p_path <- make_timeline_panel(
  filter(traj, Species == "Erysiphe necator (pathogen)"),
  filter(end_labels, Species == "Erysiphe necator (pathogen)"),
  "Pathogen  -  Erysiphe necator  (mean infected eigengene; no mock exists)")
p_host <- make_timeline_panel(
  filter(traj, Species == "Chardonnay (host)"),
  filter(end_labels, Species == "Chardonnay (host)"),
  "Host  -  Chardonnay  (infection signal = infected - mock eigengene)")

timeline <- p_path / p_host +
  plot_annotation(
    title = "Dual-species temporal atlas of the Chardonnay x E. necator interaction",
    subtitle = paste("Module activation timing across infection (z-scored over time).",
                     "Host = infected - water mock; pathogen = infected only."),
    theme = theme(plot.title = element_text(face = "bold", size = 13)))

ggsave(file.path(OUT_DIR, "temporal_atlas_timeline.pdf"), timeline,
       width = 10, height = 11)
ggsave(file.path(OUT_DIR, "temporal_atlas_timeline.tiff"), timeline,
       width = 10, height = 11, dpi = 600, compression = "lzw", type = "cairo")
saveRDS(timeline, file.path(OUT_DIR, "temporal_atlas_timeline.rds"))

# -----------------------------------------------------------------------------
# 4. Figure B - peak-timing heatmap (modules ordered by time-of-peak)
# -----------------------------------------------------------------------------

hm <- traj |>
  mutate(hpi_f = factor(hpi, levels = HPI_LEVELS)) |>
  arrange(Species, peak_hpi, Module) |>
  mutate(row = fct_inorder(paste0(label, "  [", Species, "]")))

heatmap <- ggplot(hm, aes(hpi_f, row, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  facet_grid(rows = vars(Species), scales = "free_y", space = "free_y",
             switch = "y") +
  scale_fill_gradient2(low = "#2c7bb6", mid = "grey95", high = "#d7191c",
                       midpoint = 0, name = "z-scored\neigengene") +
  labs(title = "Module activation order across infection",
       subtitle = "Rows ordered by time-of-peak within each species",
       x = "Hours post-inoculation", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(),
        strip.placement = "outside",
        strip.text.y.left = element_text(face = "bold", angle = 90),
        plot.title = element_text(face = "bold"),
        axis.text.y = element_text(size = 7))

ggsave(file.path(OUT_DIR, "temporal_atlas_heatmap.pdf"), heatmap,
       width = 9, height = 9)
ggsave(file.path(OUT_DIR, "temporal_atlas_heatmap.tiff"), heatmap,
       width = 9, height = 9, dpi = 600, compression = "lzw", type = "cairo")
saveRDS(heatmap, file.path(OUT_DIR, "temporal_atlas_heatmap.rds"))

# -----------------------------------------------------------------------------
message("Done. Wrote outputs to ", normalizePath(OUT_DIR))
message("Modules included: ",
        paste(sort(unique(traj$Module)), collapse = ", "))
print(peaks |> arrange(Species, peak_hpi), n = Inf)
