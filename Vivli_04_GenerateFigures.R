###############################################################################
# 04_GENERATE_FIGURES.R
# Generates manuscript Figures 1, 2, and 3.
#
# Figure 1: 2×4 panel grid — datasets with E > 1000 malaria episodes
# Figure 2: 2×4 panel grid — datasets with E ≤ 1000
# Figure 3: Overlay of 4-par VE(t) for all E > 1000 datasets
#
# Each panel (Figs 1/2) shows three curves:
#   Blue  / twodash : best parametric simple linear model (AIC among PH,t,sqrt,inv,log)
#   Black / solid   : 4-par model
#   Red   / dotted  : best spline model
# The best PARAMETRIC model (simple or 4-par) gets its CI ribbon drawn.
# Best = lowest AIC among the parametric family {PH, t, sqrt, inv, log, 4-par}.
#
# Requires:
#   Vivli_01_MasterFunctions.R
#   ./Analysis_Results/All_Coefficients.csv
#   ./Analysis_Results/All_Spline_Params.csv
#   ./Analysis_Results/All_Vcov.csv
#   ./Delta_CI_Results/All_DeltaCI.csv
# Run 02 then 03_DeltaBandCI before running this script.
###############################################################################

rm(list = ls())

library(tidyverse)
library(ggplot2)
library(ggpubr)

source("Vivli_01_MasterFunctions.R")

# ==============================================================================
# LOAD DATA
# ==============================================================================

coef_file    <- "./All_Coefficients.csv" # Modify directories if necessary
spline_file  <- "./All_Spline_Params.csv"
vcov_file    <- "./All_Vcov.csv"
ci_file      <- "./All_DeltaCI.csv"

if (!file.exists(coef_file))   stop("Run 02_RunAnalyses.R first.")
if (!file.exists(spline_file)) stop("Run 02_RunAnalyses.R first.")
if (!file.exists(vcov_file))   stop("Run 02_RunAnalyses.R first.")
if (!file.exists(ci_file))     stop("Run 03_DeltaBandCI.R first.")

all_coefs     <- read.csv(coef_file,   stringsAsFactors = FALSE)
spline_params <- read.csv(spline_file, stringsAsFactors = FALSE)
vcov_df       <- read.csv(vcov_file,   stringsAsFactors = FALSE)

all_fits <- rebuild_all_fits_from_csv(all_coefs, spline_params, vcov_df)
ci_list  <- ci_list_from_csv(ci_file)

output_dir <- "./Figures"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

t_grid <- seq(0.05, 17.5, by = 0.05)

SIMPLE_MODELS    <- c("ph", "t", "sqrt", "inv", "log")
SPLINE_MODELS    <- paste0("spline_k", 1:5)
PARAMETRIC_MODELS <- c("ph", "t", "sqrt", "inv", "log", "4par")

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

# Lowest-AIC model from a set
best_model_in <- function(aname, model_names, all_coefs) {
  rows <- all_coefs %>%
    filter(Analysis == aname, Model %in% model_names, !is.na(AIC)) %>%
    arrange(AIC)
  if (nrow(rows) == 0) return(NULL)
  rows$Model[1]
}

# Plotmath-syntax label for each model. These strings are passed through
# parse(text = ...) at the scale level so the legend renders √, 1/t, etc.
# as proper math notation. Non-math labels are wrapped in single quotes so
# parse() treats them as literal strings.
model_label <- function(m) {
  switch(m,
         ph         = "'PH'",
         t          = "t",
         sqrt       = "sqrt(t)",
         inv        = "1/t",
         log        = "log(t)",
         "4par"     = "'4-Par'",
         if (grepl("^spline_k", m))
           sprintf("'Spline %sk'", sub("spline_k", "", m))
         else m
  )
}

# Extract VE(t) curve from all_fits
get_ve_curve <- function(aname, model_type, all_fits, t_grid) {
  fits <- all_fits[[aname]]
  if (is.null(fits)) return(NULL)
  if (model_type == "4par") {
    r <- fits[["par4"]]
    if (is.null(r)) return(NULL)
    return(VE_func(t_grid, r$a, r$b, r$c, r$d))
  } else if (model_type %in% SIMPLE_MODELS) {
    r <- fits[["cox"]][[model_type]]
    if (is.null(r)) return(NULL)
    return(VE_linear(t_grid, r$beta0, r$beta1, transform = model_type))
  } else if (grepl("^spline_k", model_type)) {
    k <- sub("spline_", "", model_type)
    r <- fits[["splines"]][[k]]
    if (is.null(r)) return(NULL)
    return(VE_spline_vec(t_grid, r$beta_treat, r$beta_spline, r$spline_builder))
  }
  NULL
}

# ==============================================================================
# THEME
# ==============================================================================

ve_theme <- function(base = 13) {
  theme_minimal(base_size = base) +
    theme(
      panel.grid.major  = element_line(color = "gray90"),
      panel.grid.minor  = element_line(color = "gray95"),
      plot.title        = element_text(hjust = 0.5, face = "bold", size = base),
      axis.line         = element_line(color = "black", linewidth = 0.4),
      legend.position   = "bottom",
      legend.title      = element_blank(),
      legend.text       = element_text(size = base - 2)
    )
}

# ==============================================================================
# BUILD DISPLAY NAME TABLE
# From all_coefs: Analysis -> Display base and N_events (from 4par row, or any row)
# ==============================================================================

display_tbl <- all_coefs %>%
  group_by(Analysis) %>%
  summarise(
    Display_base = if ("Display" %in% names(all_coefs))
      first(Display[!is.na(Display)])
    else first(Analysis),
    N_events = max(N_events, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Display_full = paste0(Display_base, " (E = ", N_events, ")"))

get_display <- function(aname) {
  r <- display_tbl %>% filter(Analysis == aname)
  if (nrow(r) == 0) return(aname)
  r$Display_full[1]
}

get_n_events <- function(aname) {
  r <- display_tbl %>% filter(Analysis == aname)
  if (nrow(r) == 0) return(0)
  r$N_events[1]
}

# ==============================================================================
# SINGLE-PANEL PLOT FUNCTION
# ==============================================================================

make_panel <- function(aname, all_coefs, all_fits, ci_list, t_grid,
                       base_size = 11) {
  
  display_title <- get_display(aname)
  
  best_simple <- best_model_in(aname, SIMPLE_MODELS,    all_coefs)
  best_spline <- best_model_in(aname, SPLINE_MODELS,    all_coefs)
  best_param  <- best_model_in(aname, PARAMETRIC_MODELS, all_coefs)
  
  ve_4par   <- get_ve_curve(aname, "4par",        all_fits, t_grid)
  ve_simple <- if (!is.null(best_simple))
    get_ve_curve(aname, best_simple, all_fits, t_grid) else NULL
  ve_spl    <- if (!is.null(best_spline))
    get_ve_curve(aname, best_spline, all_fits, t_grid) else NULL
  
  if (is.null(ve_4par) && is.null(ve_simple) && is.null(ve_spl))
    return(NULL)
  
  # Build long-format curve data
  plot_df <- data.frame()
  if (!is.null(ve_4par))
    plot_df <- bind_rows(plot_df,
                         data.frame(t = t_grid, ve = ve_4par, curve = "4par"))
  if (!is.null(ve_simple))
    plot_df <- bind_rows(plot_df,
                         data.frame(t = t_grid, ve = ve_simple, curve = best_simple))
  if (!is.null(ve_spl))
    plot_df <- bind_rows(plot_df,
                         data.frame(t = t_grid, ve = ve_spl, curve = paste0("spline_", sub("spline_k", "k", best_spline))))
  
  # Force legend order to match insertion order: 4-par, best simple, best spline
  plot_df$curve <- factor(plot_df$curve, levels = unique(plot_df$curve))
  
  # Manuscript color / linetype scheme:
  #   4par:   black / solid (or dashed if not best parametric)
  #   simple: blue  / twodash (solid if best parametric)
  #   spline: red   / dotted
  curve_ids <- levels(plot_df$curve)
  col_map   <- character(length(curve_ids)); names(col_map)   <- curve_ids
  lt_map    <- character(length(curve_ids)); names(lt_map)    <- curve_ids
  lbl_map   <- character(length(curve_ids)); names(lbl_map)   <- curve_ids
  lw_map    <- numeric(length(curve_ids));   names(lw_map)    <- curve_ids
  
  for (cid in curve_ids) {
    is_best <- (!is.null(best_param) && (
      (cid == "4par"    && best_param == "4par") ||
        (cid == best_simple && best_param == best_simple)
    ))
    if (cid == "4par") {
      col_map[cid] <- "black"
      lt_map[cid]  <- if (is_best) "solid" else "dashed"
      lbl_map[cid] <- "'4-Par'"
      lw_map[cid]  <- if (is_best) 1.0 else 0.8
    } else if (cid %in% SIMPLE_MODELS) {
      col_map[cid] <- "blue"
      lt_map[cid]  <- if (is_best) "solid" else "twodash"
      lbl_map[cid] <- model_label(cid)
      lw_map[cid]  <- if (is_best) 1.0 else 0.8
    } else {
      col_map[cid] <- "red"
      lt_map[cid]  <- "dotted"
      lbl_map[cid] <- model_label(sub("spline_", "spline_", cid))
      lw_map[cid]  <- 0.8
    }
  }
  
  # Labeller: looks up each break in lbl_map and parses to a plotmath expression.
  # Used for all three manual scales so color / linetype / linewidth legends match.
  parsed_labels <- parse(text = lbl_map)
  breaks_vec    <- names(lbl_map)
  
  # CI ribbon: use delta band for the best parametric model
  ribbon_df <- NULL
  if (!is.null(best_param) && !is.null(ci_list[[aname]])) {
    # Map best_param key to ci_list key
    ci_key <- if (best_param %in% SIMPLE_MODELS) best_param else best_param  # "4par" or "t" etc.
    band    <- ci_list[[aname]][[ci_key]]
    if (!is.null(band)) {
      # Align band$t to t_grid (band computed on same tgrid in 03_DeltaBandCI.R)
      ribbon_df <- band %>% select(t, lower, upper)
      # Color matches the best-parametric curve
      ribbon_col <- if (best_param == "4par") "black" else "blue"
    }
  }
  
  p <- ggplot(plot_df, aes(x = t, y = ve, color = curve, linetype = curve, linewidth = curve))
  
  if (!is.null(ribbon_df)) {
    p <- p + geom_ribbon(
      data    = ribbon_df,
      mapping = aes(x = t, ymin = lower, ymax = upper),
      inherit.aes = FALSE,
      fill = ribbon_col, alpha = 0.15
    )
  }
  
  p <- p +
    geom_hline(yintercept = 0, color = "gray60", linetype = "dashed", linewidth = 0.4) +
    geom_line() +
    scale_color_manual(values = col_map, breaks = breaks_vec, labels = parsed_labels) +
    scale_linetype_manual(values = lt_map, breaks = breaks_vec, labels = parsed_labels) +
    scale_linewidth_manual(values = lw_map, breaks = breaks_vec, labels = parsed_labels) +
    scale_x_continuous(name = "Month since dose 3",
                       breaks = seq(0, 17, 3), limits = c(0, 17.5), expand = c(0, 0),
                       oob = scales::squish) +
    scale_y_continuous(name = "VE(t)",
                       breaks = seq(0, 1, 0.2), limits = c(-0.1, 1.05), expand = c(0, 0),
                       oob = scales::squish) +
    labs(title = display_title) +
    ve_theme(base = base_size) +
    guides(color    = guide_legend(nrow = 1),
           linetype = guide_legend(nrow = 1),
           linewidth = "none")
  
  p
}

# ==============================================================================
# GENERATE ALL INDIVIDUAL PANEL PLOTS
# ==============================================================================

cat("Generating individual panels...\n")

all_datasets <- display_tbl$Analysis

panel_list <- list()
for (aname in all_datasets) {
  cat(" ", aname, "... ")
  p <- tryCatch(
    make_panel(aname, all_coefs, all_fits, ci_list, t_grid),
    error = function(e) { cat("ERROR:", e$message, "\n"); NULL }
  )
  if (!is.null(p)) {
    panel_list[[aname]] <- p
    fname <- file.path(output_dir, paste0("VE_", aname, ".pdf"))
    ggsave(fname, plot = p, width = 6, height = 5)
    cat("saved\n")
  } else {
    cat("skipped\n")
  }
}

# ==============================================================================
# FIGURE 1 & 2: MULTI-PANEL GRIDS (sorted by E, split at 1000)
# ==============================================================================

cat("\nBuilding Figure 1 (E > 1000) and Figure 2 (E <= 1000)...\n")

# Split datasets by event count; sort each group descending by E
ev_order <- display_tbl %>%
  filter(Analysis %in% names(panel_list)) %>%
  arrange(desc(N_events))

high_e <- ev_order %>% filter(N_events > 1000) %>% pull(Analysis)
low_e  <- ev_order %>% filter(N_events <= 1000) %>% pull(Analysis)

make_figure_grid <- function(anames, label = "a") {
  plots <- lapply(anames, function(a) panel_list[[a]])
  plots <- Filter(Negate(is.null), plots)
  if (length(plots) == 0) return(NULL)
  
  n     <- length(plots)
  ncols <- 2
  nrows <- ceiling(n / ncols)
  
  labels <- paste0("(", letters[seq_len(n)], ")")
  
  ggarrange(
    plotlist    = plots,
    ncol        = ncols,
    nrow        = nrows,
    labels      = labels,
    font.label  = list(size = 10, face = "plain"),
    common.legend = FALSE
  )
}

fig1_plot <- make_figure_grid(high_e)
fig2_plot <- make_figure_grid(low_e)

if (!is.null(fig1_plot)) {
  n1 <- length(high_e)
  ggsave(file.path(output_dir, "Figure1_HighE.pdf"),
         plot = fig1_plot,
         width = 14, height = ceiling(n1 / 2) * 5 + 1)
  cat("Saved Figure1_HighE.pdf (", length(high_e), "datasets)\n")
}

if (!is.null(fig2_plot)) {
  n2 <- length(low_e)
  ggsave(file.path(output_dir, "Figure2_LowE.pdf"),
         plot = fig2_plot,
         width = 14, height = ceiling(n2 / 2) * 5 + 1)
  cat("Saved Figure2_LowE.pdf (", length(low_e), "datasets)\n")
}

# ==============================================================================
# FIGURE 3: 4-PAR OVERLAY (E > 1000 datasets only)
# ==============================================================================

cat("\nBuilding Figure 3 (4-par overlay, E > 1000)...\n")

par4_coefs <- all_coefs %>% filter(Model == "4par", !is.na(a))
overlay_df <- data.frame()

for (aname in high_e) {
  r <- par4_coefs %>% filter(Analysis == aname)
  if (nrow(r) == 0) next
  ve  <- VE_func(t_grid, r$a[1], r$b[1], r$c[1], r$d[1])
  lbl <- get_display(aname)
  overlay_df <- bind_rows(overlay_df,
                          data.frame(t = t_grid, ve = ve, Analysis = aname, Label = lbl))
}

if (nrow(overlay_df) > 0) {
  # Overall gets solid black; others get colored dashed lines
  datasets_in_fig3 <- unique(overlay_df$Analysis)
  colors_fig3      <- c("black", scales::hue_pal()(length(datasets_in_fig3) - 1))
  names(colors_fig3) <- c("Overall", setdiff(datasets_in_fig3, "Overall"))
  # Fall back if Overall not in the list
  if (!"Overall" %in% datasets_in_fig3) {
    colors_fig3 <- scales::hue_pal()(length(datasets_in_fig3))
    names(colors_fig3) <- datasets_in_fig3
  }
  
  linetypes_fig3 <- ifelse(datasets_in_fig3 == "Overall", "solid", "dashed")
  names(linetypes_fig3) <- datasets_in_fig3
  
  # Map Analysis -> Label for scale breaks/labels
  label_map <- overlay_df %>% distinct(Analysis, Label)
  label_vec <- setNames(label_map$Label, label_map$Analysis)
  
  p3 <- ggplot(overlay_df,
               aes(x = t, y = ve, color = Analysis, linetype = Analysis)) +
    geom_line(linewidth = 0.8) +
    geom_hline(yintercept = 0, color = "gray60", linetype = "dashed", linewidth = 0.3) +
    scale_color_manual(values = colors_fig3, labels = label_vec) +
    scale_linetype_manual(values = linetypes_fig3, labels = label_vec) +
    scale_x_continuous(name = "Month since dose 3",
                       breaks = seq(0, 17, 2), limits = c(0, 17.5), expand = c(0, 0),
                       oob = scales::squish) +
    scale_y_continuous(name = "VE(t)",
                       breaks = seq(0, 1, 0.1), limits = c(-0.05, 1.05), expand = c(0, 0),
                       oob = scales::squish) +
    ve_theme(base = 13) +
    theme(legend.position = "right",
          legend.text     = element_text(size = 10))
  
  ggsave(file.path(output_dir, "Figure3_4par_HighE_Overlay.pdf"),
         plot = p3, width = 10, height = 6)
  cat("Saved Figure3_4par_HighE_Overlay.pdf\n")
}

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("\n========== FIGURE GENERATION COMPLETE ==========\n")
cat("Output directory:", output_dir, "\n")
for (f in sort(list.files(output_dir))) cat(" -", f, "\n")