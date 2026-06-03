###############################################################################
# 02_RUN_ANALYSES.R
# Runs all 10 model types across all 15 datasets and saves results
# Models: PH, t, sqrt(t), 1/t, log(t), 4-par, spline 1–5 knots
# Datasets: 10 individual centers + 5 pooled (Ghana, Kenya, Tanzania, LowInc, Overall)
###############################################################################

rm(list = ls())

library(tidyverse)
library(survival)
library(splines)

source("Vivli_01_MasterFunctions.R")

# ==============================================================================
# LOAD DATA
# ==============================================================================

data_file <- "./18mo_PP.csv"
if (!file.exists(data_file)) stop("Data file not found: ", data_file)
df_raw <- read.csv(data_file)
cat("Data loaded:", nrow(df_raw), "rows,", ncol(df_raw), "columns\n")

output_dir <- "./Analysis_Results"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# ==============================================================================
# ANALYSIS SPECIFICATIONS
# Individual centers: non-stratified 4-par + no strata(CENTER) in coxph
# Pooled centers:    stratified 4-par   + strata(CENTER) in coxph
# ==============================================================================

ANALYSIS_SPECS <- list(
  # ---- Individual centers (single-center, non-stratified) ----
  list(name = "CENTER_2",  display = "Kenya center 3",    centers = 2,    stratified = FALSE),
  list(name = "CENTER_3",  display = "Gabon",             centers = 3,    stratified = FALSE),
  list(name = "CENTER_8",  display = "Ghana center 1",    centers = 8,    stratified = FALSE),
  list(name = "CENTER_9",  display = "Malawi",            centers = 9,    stratified = FALSE),
  list(name = "CENTER_10", display = "Tanzania center 1", centers = 10,   stratified = FALSE),
  list(name = "CENTER_11", display = "Burkina Faso",      centers = 11,   stratified = FALSE),
  list(name = "CENTER_13", display = "Kenya center 1",    centers = 13,   stratified = FALSE),
  list(name = "CENTER_15", display = "Kenya center 2",    centers = 15,   stratified = FALSE),
  list(name = "CENTER_16", display = "Tanzania center 2", centers = 16,   stratified = FALSE),
  list(name = "CENTER_19", display = "Ghana center 2",    centers = 19,   stratified = FALSE),
  # ---- Pooled multi-center (stratified) ----
  list(name = "Ghana",    display = "Ghana",           centers = c(8, 19),               stratified = TRUE),
  list(name = "Kenya",    display = "Kenya",           centers = c(2, 13, 15),           stratified = TRUE),
  list(name = "Tanzania", display = "Tanzania",        centers = c(10, 16),              stratified = TRUE),
  list(name = "LowInc",  display = "Low incidence",   centers = c(3, 8, 9, 10, 13, 16), stratified = TRUE),
  list(name = "Overall",  display = "Overall",         centers = NULL,                   stratified = TRUE)
)

# ==============================================================================
# RUN ALL ANALYSES
# ==============================================================================

all_fits          <- list()   # all model objects
coef_rows         <- list()   # one row per (dataset × model)
aic_rows          <- list()   # AIC comparison table
spline_param_rows <- list()   # spline-specific params (knots, beta_spline)
vcov_rows         <- list()   # variance-covariance matrices for all models

cat("\n========== STARTING ANALYSES ==========\n\n")

for (spec in ANALYSIS_SPECS) {
  aname  <- spec$name
  strat  <- spec$stratified
  df     <- prepare_data(df_raw, CENTER_filter = spec$centers)

  if (nrow(df) == 0) {
    cat("SKIP:", aname, "(no data)\n"); next
  }

  n_subj   <- length(unique(df$id))
  n_events <- sum(df$event)
  cat("----", aname, ": n =", n_subj, "subjects,", n_events, "events ----\n")

  fits_this <- list()

  # ---------- 4-parameter model ----------
  cat("  4-par... ")
  res4 <- tryCatch(
    fit_4par_model(df, stratified = strat, verbose = FALSE),
    error = function(e) { cat("ERROR:", e$message, "\n"); NULL }
  )
  display_base <- spec$display

  if (!is.null(res4)) {
    fits_this[["par4"]] <- res4
    coef_rows[[length(coef_rows) + 1]] <- data.frame(
      Analysis = aname, Display = display_base, Model = "4par",
      a = res4$a, b = res4$b, c = res4$c, d = res4$d,
      se_a = res4$se[1], se_b = res4$se[2], se_c = res4$se[3], se_d = res4$se[4],
      AIC = res4$aic, BIC = res4$bic, LogLik = res4$lik,
      N_subjects = res4$n_subjects, N_events = res4$n_events,
      Convergence = res4$convergence, stringsAsFactors = FALSE
    )
    if (!is.null(res4$par_raw) && !is.null(res4$cluster_vcov)) {
      vcov_rows[[length(vcov_rows) + 1]] <- data.frame(
        Analysis = aname, Model = "4par", n_params = 4L,
        par_raw  = vec_to_str(res4$par_raw),
        vcov     = mat_to_str(res4$cluster_vcov),
        stringsAsFactors = FALSE
      )
    }
    cat("AIC =", round(res4$aic, 1), "\n")
  }

  # ---------- Linear-in-parameter coxph models ----------
  cat("  coxph models (PH, t, sqrt, inv, log)... ")
  cox_fits <- fit_coxph_models(df, stratified = strat)
  fits_this[["cox"]] <- cox_fits

  for (mname in names(cox_fits)) {
    cf <- cox_fits[[mname]]
    if (is.null(cf)) next
    coef_rows[[length(coef_rows) + 1]] <- data.frame(
      Analysis = aname, Display = display_base, Model = mname,
      beta0 = cf$beta0, beta1 = cf$beta1,
      AIC = cf$aic, BIC = cf$bic, LogLik = cf$lik,
      N_subjects = cf$n_subjects, N_events = cf$n_events,
      stringsAsFactors = FALSE
    )
    if (!is.null(cf$fit) && !is.null(cf$fit$var)) {
      vcov_rows[[length(vcov_rows) + 1]] <- data.frame(
        Analysis = aname, Model = mname,
        n_params = nrow(cf$fit$var),
        par_raw  = "",
        vcov     = mat_to_str(cf$fit$var),
        stringsAsFactors = FALSE
      )
    }
  }
  aics_cox <- sapply(cox_fits, function(x) if (!is.null(x)) x$aic else NA)
  cat("AIC:", paste(round(aics_cox, 1), collapse = " "), "\n")

  # ---------- Spline models (1–5 interior knots) ----------
  cat("  splines (k=1..5)... ")
  spl_fits <- fit_spline_models(df, stratified = strat)
  fits_this[["splines"]] <- spl_fits

  for (kname in names(spl_fits)) {
    sf <- spl_fits[[kname]]
    if (is.null(sf)) next
    coef_rows[[length(coef_rows) + 1]] <- data.frame(
      Analysis = aname, Display = display_base, Model = paste0("spline_", kname),
      beta_treat = sf$beta_treat,
      n_knots = sf$n_knots,
      AIC = sf$aic, BIC = sf$bic, LogLik = sf$lik,
      N_subjects = sf$n_subjects, N_events = sf$n_events,
      stringsAsFactors = FALSE
    )
    if (!is.null(sf$fit) && !is.null(sf$fit$var)) {
      spline_param_rows[[length(spline_param_rows) + 1]] <- data.frame(
        Analysis       = aname,
        Model          = paste0("spline_", kname),
        n_knots        = sf$n_knots,
        beta_treat     = sf$beta_treat,
        beta_spline    = vec_to_str(sf$beta_spline),
        knots          = vec_to_str(sf$knots),
        boundary_knots = vec_to_str(sf$boundary_knots),
        AIC = sf$aic, BIC = sf$bic, LogLik = sf$lik,
        N_subjects = sf$n_subjects, N_events = sf$n_events,
        stringsAsFactors = FALSE
      )
      vcov_rows[[length(vcov_rows) + 1]] <- data.frame(
        Analysis = aname, Model = paste0("spline_", kname),
        n_params = nrow(sf$fit$var),
        par_raw  = "",
        vcov     = mat_to_str(sf$fit$var),
        stringsAsFactors = FALSE
      )
    }
  }
  aics_spl <- sapply(spl_fits, function(x) if (!is.null(x)) x$aic else NA)
  cat("AIC:", paste(round(aics_spl, 1), collapse = " "), "\n")

  all_fits[[aname]] <- fits_this
  cat("\n")
}

# ==============================================================================
# SAVE RESULTS
# ==============================================================================

cat("Saving results...\n")

# Combine all coefficient rows — use bind_rows to handle varying columns
all_coefs <- bind_rows(coef_rows)

# Save full coefficient table
write.csv(all_coefs, file.path(output_dir, "All_Coefficients.csv"), row.names = FALSE)

# Convenience: 4-par only
par4_coefs <- all_coefs %>% filter(Model == "4par") %>%
  select(Analysis, a, b, c, d, se_a, se_b, se_c, se_d,
         AIC, BIC, LogLik, N_subjects, N_events, Convergence)
write.csv(par4_coefs, file.path(output_dir, "Model_Coefficients.csv"), row.names = FALSE)

# AIC comparison table (wide format: one row per dataset, columns per model)
aic_wide <- all_coefs %>%
  select(Analysis, Model, AIC) %>%
  filter(!is.na(AIC)) %>%
  pivot_wider(names_from = Model, values_from = AIC, names_prefix = "AIC_")
write.csv(aic_wide, file.path(output_dir, "AIC_Comparison.csv"), row.names = FALSE)

# Spline parameters and variance-covariance matrices (replaces All_Model_Fits.rds)
all_spline_params <- bind_rows(spline_param_rows)
all_vcov          <- bind_rows(vcov_rows)
write.csv(all_spline_params,
          file.path(output_dir, "All_Spline_Params.csv"), row.names = FALSE)
write.csv(all_vcov,
          file.path(output_dir, "All_Vcov.csv"), row.names = FALSE)

cat("\n========== ANALYSIS COMPLETE ==========\n")
cat("Analyses completed:", length(all_fits), "\n")
cat("Coefficient rows saved:", nrow(all_coefs), "\n")
cat("Output:", output_dir, "\n\n")

cat("Model_Coefficients.csv  — 4-par coefficients\n")
cat("All_Coefficients.csv    — all models\n")
cat("AIC_Comparison.csv      — AIC by model × dataset\n")
cat("All_Spline_Params.csv   — spline knots and beta_spline vectors\n")
cat("All_Vcov.csv            — variance-covariance matrices (all models)\n\n")

cat("Next: Run 03_DeltaBandCI.R, then 04_GenerateFigures.R\n")
