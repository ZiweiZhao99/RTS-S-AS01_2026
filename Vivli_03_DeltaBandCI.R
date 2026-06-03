###############################################################################
# 03_DELTA_BAND_CI.R
# Computes pointwise 95% delta-method confidence bands for VE(t) from every
# fitted model (4-par, PH, t, sqrt, inv, log, spline k1-k5) across all 15
# analytical datasets.  Saves:
#   ./Delta_CI_Results/All_DeltaCI.csv    — combined long-format table
#
# Depends on: Vivli_01_MasterFunctions.R,
#             Analysis_Results/All_Coefficients.csv,
#             Analysis_Results/All_Spline_Params.csv,
#             Analysis_Results/All_Vcov.csv
# Run 02_RunAnalyses.R first.
###############################################################################

rm(list = ls())

library(tidyverse)
library(survival)
library(splines)

source("Vivli_01_MasterFunctions.R")

# ==============================================================================
# LOAD SAVED FITS
# ==============================================================================

coef_file    <- "./Analysis_Results/All_Coefficients.csv"
spline_file  <- "./Analysis_Results/All_Spline_Params.csv"
vcov_file    <- "./Analysis_Results/All_Vcov.csv"

if (!file.exists(coef_file))   stop("Run 02_RunAnalyses.R first.")
if (!file.exists(spline_file)) stop("Run 02_RunAnalyses.R first.")
if (!file.exists(vcov_file))   stop("Run 02_RunAnalyses.R first.")

all_coefs     <- read.csv(coef_file,   stringsAsFactors = FALSE)
spline_params <- read.csv(spline_file, stringsAsFactors = FALSE)
vcov_df       <- read.csv(vcov_file,   stringsAsFactors = FALSE)

all_fits <- rebuild_all_fits_from_csv(all_coefs, spline_params, vcov_df)

output_dir <- "./Delta_CI_Results"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

tgrid <- seq(0.05, 17.5, by = 0.05)

SIMPLE_MODELS  <- c("ph", "t", "sqrt", "inv", "log")
SPLINE_MODELS  <- paste0("spline_k", 1:5)
SPLINE_KEYS    <- paste0("k", 1:5)     # keys in all_fits[["splines"]]

# ==============================================================================
# COMPUTE DELTA BANDS
# ==============================================================================

cat("Computing delta-method CI bands...\n\n")

ci_list <- list()   # keyed by Analysis, then Model
ci_rows <- list()   # for combined CSV

for (aname in names(all_fits)) {
  cat(" ", aname, "... ")
  fits_this <- all_fits[[aname]]
  ci_list[[aname]] <- list()

  # --- 4-parameter model ---
  r4 <- fits_this[["par4"]]
  if (!is.null(r4) && !is.null(r4$par_raw) && !is.null(r4$cluster_vcov)) {
    band <- tryCatch(
      delta_band_4par(r4$par_raw, r4$cluster_vcov, tgrid),
      error = function(e) { warning("4par delta-band failed for ", aname, ": ", e$message); NULL }
    )
    if (!is.null(band)) {
      ci_list[[aname]][["4par"]] <- band
      ci_rows[[length(ci_rows) + 1]] <-
        data.frame(Analysis = aname, Model = "4par", band)
    }
  }

  # --- Linear coxph models ---
  cox_fits <- fits_this[["cox"]]
  if (!is.null(cox_fits)) {
    for (mname in SIMPLE_MODELS) {
      cf <- cox_fits[[mname]]
      if (is.null(cf) || is.null(cf$fit)) next
      band <- tryCatch(
        delta_band_linear(cf, tgrid),
        error = function(e) { warning(mname, " delta-band failed for ", aname, ": ", e$message); NULL }
      )
      if (!is.null(band)) {
        ci_list[[aname]][[mname]] <- band
        ci_rows[[length(ci_rows) + 1]] <-
          data.frame(Analysis = aname, Model = mname, band)
      }
    }
  }

  # --- Spline models ---
  spl_fits <- fits_this[["splines"]]
  if (!is.null(spl_fits)) {
    for (k in SPLINE_KEYS) {
      sf <- spl_fits[[k]]
      if (is.null(sf) || is.null(sf$fit)) next
      mname_full <- paste0("spline_", k)
      band <- tryCatch(
        delta_band_spline(sf, tgrid),
        error = function(e) { warning(mname_full, " delta-band failed for ", aname, ": ", e$message); NULL }
      )
      if (!is.null(band)) {
        ci_list[[aname]][[mname_full]] <- band
        ci_rows[[length(ci_rows) + 1]] <-
          data.frame(Analysis = aname, Model = mname_full, band)
      }
    }
  }

  n_done <- length(ci_list[[aname]])
  cat(n_done, "bands\n")
}

# ==============================================================================
# SAVE
# ==============================================================================

cat("\nSaving results...\n")

all_ci_df <- bind_rows(ci_rows)

write.csv(all_ci_df, file.path(output_dir, "All_DeltaCI.csv"), row.names = FALSE)

cat("\nDelta CI computation complete.\n")
cat("  All_DeltaCI.csv  (", nrow(all_ci_df), "rows )\n")
cat("Analyses processed:", length(ci_list), "\n")
