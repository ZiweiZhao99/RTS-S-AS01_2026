###############################################################################
# 07_REVIEWER_FIGURES.R
# Supplementary figures addressing reviewer comments.
#
# Fig S_KM:  Mean cumulative function (Nelson-Aalen) of recurrent malaria
#            episodes by arm for each site, with pointwise 95% CIs. Same
#            E > 1000 / E <= 1000 grid split as Figures 1 and 2.
#
# Fig S_IRR: One VE model trajectory (4-par, or best-fitting parametric by AIC)
#            overlaid with interval-specific observed VE = 1 - IRR and 95% CIs
#            computed per monthly follow-up interval. One panel per site.
#
# IRR CI method: log-normal approximation
#   log(IRR) ± 1.96 × sqrt(1/ev_v + 1/ev_c)
#
# Run order: 01 → 02 → 03 → 07
# Requires: All_Coefficients.csv, All_Spline_Params.csv, All_Vcov.csv,
#           Delta_CI_Results/All_DeltaCI.csv
###############################################################################

rm(list = ls())

library(tidyverse)
library(survival)
library(ggplot2)
library(ggpubr)

source("Vivli_01_MasterFunctions.R")

# ==============================================================================
# LOAD DATA
# ==============================================================================

data_file <- "./18mo_PP.csv"
if (!file.exists(data_file)) stop("Data file not found: ", data_file)
df_raw <- read.csv(data_file)

coef_file    <- "./Analysis_Results/All_Coefficients.csv"
spline_file  <- "./Analysis_Results/All_Spline_Params.csv"
vcov_file    <- "./Analysis_Results/All_Vcov.csv"
ci_file      <- "./Delta_CI_Results/All_DeltaCI.csv"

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

SIMPLE_MODELS     <- c("ph", "t", "sqrt", "inv", "log")
SPLINE_MODELS     <- paste0("spline_k", 1:5)
PARAMETRIC_MODELS <- c("ph", "t", "sqrt", "inv", "log", "4par")

ANALYSIS_SPECS <- list(
  list(name = "CENTER_2",  display = "Kenya center 3",    centers = 2),
  list(name = "CENTER_3",  display = "Gabon",             centers = 3),
  list(name = "CENTER_8",  display = "Ghana center 1",    centers = 8),
  list(name = "CENTER_9",  display = "Malawi",            centers = 9),
  list(name = "CENTER_10", display = "Tanzania center 1", centers = 10),
  list(name = "CENTER_11", display = "Burkina Faso",      centers = 11),
  list(name = "CENTER_13", display = "Kenya center 1",    centers = 13),
  list(name = "CENTER_15", display = "Kenya center 2",    centers = 15),
  list(name = "CENTER_16", display = "Tanzania center 2", centers = 16),
  list(name = "CENTER_19", display = "Ghana center 2",    centers = 19),
  list(name = "Ghana",     display = "Ghana",             centers = c(8, 19)),
  list(name = "Kenya",     display = "Kenya",             centers = c(2, 13, 15)),
  list(name = "Tanzania",  display = "Tanzania",          centers = c(10, 16)),
  list(name = "LowInc",   display = "Low incidence",     centers = c(3, 8, 9, 10, 13, 16)),
  list(name = "Overall",   display = "Overall",           centers = NULL)
)

centers_map <- setNames(lapply(ANALYSIS_SPECS, `[[`, "centers"),
                        sapply(ANALYSIS_SPECS, `[[`, "name"))
display_map <- setNames(sapply(ANALYSIS_SPECS, `[[`, "display"),
                        sapply(ANALYSIS_SPECS, `[[`, "name"))

# ==============================================================================
# SHARED HELPERS (mirror Vivli_03)
# ==============================================================================

best_model_in <- function(aname, model_names, all_coefs) {
  rows <- all_coefs %>%
    filter(Analysis == aname, Model %in% model_names, !is.na(AIC)) %>%
    arrange(AIC)
  if (nrow(rows) == 0) return(NULL)
  rows$Model[1]
}

model_label <- function(m) {
  switch(m,
    ph = "PH", t = "t", sqrt = "sqrt(t)", inv = "1/t", log = "log(t)",
    "4par" = "4-Par",
    if (grepl("^spline_k", m)) paste0("Spline ", sub("spline_k", "", m), "k") else m
  )
}

get_ve_curve <- function(aname, model_type, all_fits, t_grid) {
  fits <- all_fits[[aname]]
  if (is.null(fits)) return(NULL)
  if (model_type == "4par") {
    r <- fits[["par4"]]; if (is.null(r)) return(NULL)
    return(VE_func(t_grid, r$a, r$b, r$c, r$d))
  } else if (model_type %in% SIMPLE_MODELS) {
    r <- fits[["cox"]][[model_type]]; if (is.null(r)) return(NULL)
    return(VE_linear(t_grid, r$beta0, r$beta1, transform = model_type))
  } else if (grepl("^spline_k", model_type)) {
    k <- sub("spline_", "", model_type)
    r <- fits[["splines"]][[k]]; if (is.null(r)) return(NULL)
    return(VE_spline_vec(t_grid, r$beta_treat, r$beta_spline, r$spline_builder))
  }
  NULL
}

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

get_display   <- function(aname) {
  r <- display_tbl %>% filter(Analysis == aname)
  if (nrow(r) == 0) return(aname); r$Display_full[1]
}
get_n_events  <- function(aname) {
  r <- display_tbl %>% filter(Analysis == aname)
  if (nrow(r) == 0) return(0); r$N_events[1]
}

ve_theme <- function(base = 11) {
  theme_minimal(base_size = base) +
    theme(
      panel.grid.major = element_line(color = "gray90"),
      panel.grid.minor = element_line(color = "gray95"),
      plot.title       = element_text(hjust = 0.5, face = "bold", size = base),
      axis.line        = element_line(color = "black", linewidth = 0.4),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      legend.text      = element_text(size = base - 2)
    )
}

make_figure_grid <- function(anames, panel_list) {
  plots <- Filter(Negate(is.null), lapply(anames, function(a) panel_list[[a]]))
  if (length(plots) == 0) return(NULL)
  ggarrange(plotlist = plots, ncol = 2, nrow = ceiling(length(plots) / 2),
            labels = paste0("(", letters[seq_len(length(plots))], ")"),
            font.label = list(size = 10, face = "plain"),
            common.legend = FALSE)
}

# ==============================================================================
# HELPER: Interval-specific observed VE = 1 − IRR with 95% CI
# ==============================================================================

compute_interval_VE <- function(df, breaks = 0:12) {
  sub_v <- df %>% filter(treat == 1)
  sub_c <- df %>% filter(treat == 0)

  bind_rows(lapply(seq_len(length(breaks) - 1), function(i) {
    lo <- breaks[i]; hi <- breaks[i + 1]

    ev_v <- sum(sub_v$event == 1 & sub_v$endT > lo & sub_v$endT <= hi, na.rm = TRUE)
    ev_c <- sum(sub_c$event == 1 & sub_c$endT > lo & sub_c$endT <= hi, na.rm = TRUE)
    pt_v <- sum(risktime(sub_v$startT, sub_v$endT, lo, hi), na.rm = TRUE)
    pt_c <- sum(risktime(sub_c$startT, sub_c$endT, lo, hi), na.rm = TRUE)

    base_row <- data.frame(t_mid = (lo + hi) / 2,
                           ev_v = ev_v, ev_c = ev_c,
                           VE_obs = NA_real_, VE_lo = NA_real_, VE_hi = NA_real_)

    if (ev_v == 0 || ev_c == 0 || pt_v == 0 || pt_c == 0) return(base_row)

    irr       <- (ev_v / pt_v) / (ev_c / pt_c)
    se_log    <- sqrt(1 / ev_v + 1 / ev_c)
    irr_lo    <- exp(log(irr) - 1.96 * se_log)
    irr_hi    <- exp(log(irr) + 1.96 * se_log)

    base_row$VE_obs <- round(1 - irr,    4)
    base_row$VE_lo  <- round(1 - irr_hi, 4)   # invert: higher IRR → lower VE
    base_row$VE_hi  <- round(1 - irr_lo, 4)
    base_row
  }))
}

# ==============================================================================
# PANEL BUILDERS
# ==============================================================================

# --- Recurrent-event mean cumulative function (MCF) panel ---
make_km_panel <- function(aname, base_size = 11) {
  df <- tryCatch(
    prepare_data(df_raw, CENTER_filter = centers_map[[aname]]),
    error = function(e) NULL
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)

  # Recurrent-event mean cumulative function (Nelson-Aalen), by arm.
  # Uses the counting-process data directly (startT, endT, event); the
  # cumulative hazard from survfit is the mean cumulative number of episodes.
  fit <- tryCatch(
    survfit(Surv(startT, endT, event) ~ treat, data = df),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)

  km_df <- data.frame(
    time    = fit$time,
    cum_inc = fit$cumhaz,                    # mean cumulative episodes (MCF)
    se      = fit$std.err,                   # SE of the cumulative hazard
    strata  = rep(names(fit$strata), fit$strata)
  ) %>%
    mutate(
      ci_lo = pmax(0, cum_inc - 1.96 * se),
      ci_hi = cum_inc + 1.96 * se,
      arm   = ifelse(grepl("=1", strata), "Vaccine (RTS,S)", "Control")
    )

  ggplot(km_df, aes(x = time, y = cum_inc, color = arm, fill = arm)) +
    geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), alpha = 0.12, color = NA) +
    geom_step(linewidth = 0.7) +
    scale_color_manual(values = c("Vaccine (RTS,S)" = "steelblue",
                                  "Control"         = "black")) +
    scale_fill_manual(values  = c("Vaccine (RTS,S)" = "steelblue",
                                  "Control"         = "black")) +
    scale_x_continuous(name = "Month since dose 3",
      breaks = seq(0, 17, 3), limits = c(0, 17.5), expand = c(0, 0)) +
    scale_y_continuous(name = "Mean cumulative episodes",
      limits = c(0, NA), expand = c(0.02, 0)) +
    labs(title = get_display(aname)) +
    ve_theme(base = base_size) +
    guides(color = guide_legend(nrow = 1), fill = "none")
}

# --- IRR data points + single VE model curve panel ---
make_irr_panel <- function(aname, base_size = 11) {
  df <- tryCatch(
    prepare_data(df_raw, CENTER_filter = centers_map[[aname]]),
    error = function(e) NULL
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)

  # Interval observed VE
  irr_df <- compute_interval_VE(df, breaks = 0:12)
  irr_obs <- irr_df %>% filter(!is.na(VE_obs))

  # ---- VE model curve: show ONE curve only ----
  # MODEL_CHOICE = "4par" (four-parameter model) or "best" (best parametric by AIC)
  MODEL_CHOICE <- "4par"

  best_param <- best_model_in(aname, PARAMETRIC_MODELS, all_coefs)
  sel_model  <- if (MODEL_CHOICE == "best") best_param else "4par"

  ve_sel <- get_ve_curve(aname, sel_model, all_fits, t_grid)
  if (is.null(ve_sel)) return(NULL)
  curve_df  <- data.frame(t = t_grid, ve = ve_sel)
  curve_col <- if (sel_model == "4par") "black" else "blue"

  # CI ribbon for the selected model
  ribbon_df <- NULL
  if (!is.null(ci_list[[aname]])) {
    band <- ci_list[[aname]][[sel_model]]
    if (!is.null(band)) ribbon_df <- band %>% select(t, lower, upper)
  }

  p <- ggplot(curve_df, aes(x = t, y = ve))

  if (!is.null(ribbon_df))
    p <- p + geom_ribbon(data = ribbon_df,
                         aes(x = t, ymin = lower, ymax = upper),
                         inherit.aes = FALSE, fill = curve_col, alpha = 0.12)

  # Interval observed VE = 1 - IRR: points + error bars
  if (nrow(irr_obs) > 0)
    p <- p +
      geom_errorbar(data = irr_obs,
                    aes(x = t_mid, ymin = VE_lo, ymax = VE_hi),
                    inherit.aes = FALSE,
                    color = "gray30", width = 0.25, linewidth = 0.5) +
      geom_point(data = irr_obs,
                 aes(x = t_mid, y = VE_obs),
                 inherit.aes = FALSE,
                 shape = 18, size = 2.2, color = "gray30")

  p <- p +
    geom_hline(yintercept = 0, color = "gray60", linetype = "dashed",
               linewidth = 0.4) +
    geom_line(color = curve_col, linewidth = 1.0) +
    scale_x_continuous(name = "Month since dose 3",
      breaks = seq(0, 12, 3), limits = c(0, 12.5), expand = c(0, 0)) +
    scale_y_continuous(name = "Vaccine efficacy VE(t)",
      breaks = seq(-0.4, 1, 0.2), limits = c(NA, 1.05), expand = c(0, 0),
      oob = scales::squish) +
    labs(title = get_display(aname)) +
    ve_theme(base = base_size)

  p
}

# ==============================================================================
# GENERATE ALL PANELS
# ==============================================================================

cat("Generating KM panels...\n")
km_panels <- list()
for (spec in ANALYSIS_SPECS) {
  aname <- spec$name
  cat(" ", aname, "... ")
  p <- tryCatch(make_km_panel(aname),
                error = function(e) { cat("ERROR:", e$message, "\n"); NULL })
  if (!is.null(p)) {
    km_panels[[aname]] <- p
    ggsave(file.path(output_dir, paste0("KM_", aname, ".pdf")),
           plot = p, width = 6, height = 5)
    cat("saved\n")
  } else cat("skipped\n")
}

cat("\nGenerating IRR panels...\n")
irr_panels <- list()
for (spec in ANALYSIS_SPECS) {
  aname <- spec$name
  cat(" ", aname, "... ")
  p <- tryCatch(make_irr_panel(aname),
                error = function(e) { cat("ERROR:", e$message, "\n"); NULL })
  if (!is.null(p)) {
    irr_panels[[aname]] <- p
    ggsave(file.path(output_dir, paste0("IRR_", aname, ".pdf")),
           plot = p, width = 6, height = 5)
    cat("saved\n")
  } else cat("skipped\n")
}

# ==============================================================================
# MULTI-PANEL GRIDS (same E > 1000 / E ≤ 1000 split as Figs 1 & 2)
# ==============================================================================

ev_order <- display_tbl %>%
  filter(Analysis %in% names(km_panels)) %>%
  arrange(desc(N_events))

high_e <- ev_order %>% filter(N_events >  1000) %>% pull(Analysis)
low_e  <- ev_order %>% filter(N_events <= 1000) %>% pull(Analysis)

save_grid <- function(panel_list, anames, filename, width = 14) {
  fig <- make_figure_grid(anames, panel_list)
  if (is.null(fig)) return(invisible(NULL))
  n <- length(anames[anames %in% names(panel_list)])
  ggsave(file.path(output_dir, filename), plot = fig,
         width = width, height = ceiling(n / 2) * 5 + 1)
  cat("Saved:", filename, "\n")
}

# KM grids
save_grid(km_panels, high_e, "FigS_KM_HighE.pdf")
save_grid(km_panels, low_e,  "FigS_KM_LowE.pdf")

# IRR+VE grids
save_grid(irr_panels, high_e, "FigS_IRR_HighE.pdf")
save_grid(irr_panels, low_e,  "FigS_IRR_LowE.pdf")

# ==============================================================================
# SAVE INTERVAL IRR DATA
# ==============================================================================

cat("\nSaving interval IRR tables...\n")
irr_dir <- "./Tables"
if (!dir.exists(irr_dir)) dir.create(irr_dir, recursive = TRUE)

irr_all <- bind_rows(lapply(ANALYSIS_SPECS, function(spec) {
  aname <- spec$name
  df <- tryCatch(
    prepare_data(df_raw, CENTER_filter = centers_map[[aname]]),
    error = function(e) NULL
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)
  res <- compute_interval_VE(df, breaks = 0:12)
  res$Center   <- spec$display
  res$Analysis <- aname
  res
}))

write.csv(irr_all,
          file.path(irr_dir, "TableS_IntervalIRR.csv"),
          row.names = FALSE)
cat("Saved: TableS_IntervalIRR.csv\n")

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("\n========== REVIEWER FIGURE GENERATION COMPLETE ==========\n")
cat("Output directory:", output_dir, "\n")
cat("KM figures:  FigS_KM_HighE.pdf, FigS_KM_LowE.pdf\n")
cat("IRR figures: FigS_IRR_HighE.pdf, FigS_IRR_LowE.pdf\n")
cat("Data table:  Tables/TableS_IntervalIRR.csv\n")
