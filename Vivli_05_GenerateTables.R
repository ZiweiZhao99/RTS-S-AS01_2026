###############################################################################
# 05_GENERATE_TABLES.R
# Generates all manuscript and supplementary tables
# Table 1:  Dataset characteristics (N, events, incidence, follow-up)
# Table 2:  AIC comparison — best_parametric (PH/t/sqrt/inv/log/4par) and
#           best_spline (spline_k1…k5) shown separately; splines are NOT
#           candidates for the best-overall-parametric-model label
# Table S1: 4-par model coefficients (a, b, c, d ± SE)
# Table S2: Model selection summary (4-par vs best simple vs best spline)
###############################################################################

rm(list = ls())

library(tidyverse)

source("Vivli_01_MasterFunctions.R")

# ==============================================================================
# LOAD DATA AND RESULTS
# ==============================================================================

data_file <- "./18mo_PP.csv"
if (!file.exists(data_file)) stop("Data file not found: ", data_file)
df_raw <- read.csv(data_file)

coef_file <- "./Analysis_Results/All_Coefficients.csv"
if (!file.exists(coef_file)) stop("Run 02_RunAnalyses.R first.")
all_coefs <- read.csv(coef_file)

par4 <- all_coefs %>% filter(Model == "4par")

output_dir <- "./Tables"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ANALYSIS_SPECS <- list(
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
  list(name = "Ghana",    display = "Ghana",           centers = c(8, 19),               stratified = TRUE),
  list(name = "Kenya",    display = "Kenya",           centers = c(2, 13, 15),           stratified = TRUE),
  list(name = "Tanzania", display = "Tanzania",        centers = c(10, 16),              stratified = TRUE),
  list(name = "LowInc",  display = "Low incidence",   centers = c(3, 8, 9, 10, 13, 16), stratified = TRUE),
  list(name = "Overall",  display = "Overall",         centers = NULL,                   stratified = TRUE)
)

# ==============================================================================
# TABLE 1: DATASET CHARACTERISTICS
# ==============================================================================

cat("========== TABLE 1: DATASET CHARACTERISTICS ==========\n\n")

t1_rows <- list()
for (spec in ANALYSIS_SPECS) {
  df <- prepare_data(df_raw, CENTER_filter = spec$centers)
  if (nrow(df) == 0) next

  ctrl <- df %>% filter(treat == 0)
  intv <- df %>% filter(treat == 1)
  total_py <- sum(df$endT - df$startT, na.rm = TRUE) / 12
  inc_1000py <- round(sum(df$event) / total_py * 1000, 1)

  id_first    <- df %>% group_by(id) %>% slice(1) %>% ungroup()
  pct_complete <- if ("follow_up" %in% names(id_first))
    round(100 * mean(id_first$follow_up >= 16, na.rm = TRUE), 1) else NA_real_

  t1_rows[[spec$name]] <- data.frame(
    Center             = spec$display,
    N_subjects         = length(unique(df$id)),
    N_events           = sum(df$event),
    N_subjects_control = length(unique(ctrl$id)),
    N_events_control   = sum(ctrl$event),
    N_subjects_vaccine = length(unique(intv$id)),
    N_events_vaccine   = sum(intv$event),
    TotalPY_months     = round(total_py * 12, 0),
    Incidence_1000py   = inc_1000py,
    PctComplete_16mo   = pct_complete,
    stringsAsFactors   = FALSE
  )
}

table1 <- bind_rows(t1_rows)
cat("Dataset Characteristics:\n"); print(table1); cat("\n")
write.csv(table1, file.path(output_dir, "Table1_DatasetCharacteristics.csv"), row.names = FALSE)
cat("Saved: Table1_DatasetCharacteristics.csv\n\n")

# ==============================================================================
# TABLE 2: AIC COMPARISON
# Parametric models: PH, t, sqrt, inv, log, 4par  (best_parametric)
# Spline models: spline_k1..k5                    (best_spline)
# Splines are NOT considered for the "best overall" parametric choice.
# ==============================================================================

cat("========== TABLE 2: AIC COMPARISON ==========\n\n")

SIMPLE_MODELS    <- c("ph", "t", "sqrt", "inv", "log")
SPLINE_MODELS    <- paste0("spline_k", 1:5)
PARAMETRIC_MODELS <- c("ph", "t", "sqrt", "inv", "log", "4par")

model_order <- c(SIMPLE_MODELS, "4par", SPLINE_MODELS)

aic_long <- all_coefs %>%
  filter(Model %in% model_order, !is.na(AIC)) %>%
  select(Analysis, Model, AIC) %>%
  mutate(AIC = round(AIC, 1))

table2_wide <- aic_long %>%
  pivot_wider(names_from = Model, values_from = AIC) %>%
  select(Analysis, any_of(model_order))

# Add readable display name
disp_map <- setNames(
  sapply(ANALYSIS_SPECS, `[[`, "display"),
  sapply(ANALYSIS_SPECS, `[[`, "name")
)
table2_wide <- table2_wide %>%
  mutate(Center = disp_map[Analysis]) %>%
  select(-Analysis) %>%
  select(Center, everything())

# Best parametric model (excludes splines)
param_cols   <- PARAMETRIC_MODELS[PARAMETRIC_MODELS %in% names(table2_wide)]
spline_cols  <- SPLINE_MODELS[SPLINE_MODELS %in% names(table2_wide)]

table2_wide <- table2_wide %>%
  rowwise() %>%
  mutate(
    Best_Parametric = {
      vals <- c_across(all_of(param_cols))
      if (all(is.na(vals))) NA_character_
      else param_cols[which.min(vals)]
    },
    Best_Spline = {
      vals <- c_across(all_of(spline_cols))
      if (all(is.na(vals))) NA_character_
      else spline_cols[which.min(vals)]
    }
  ) %>%
  ungroup()

cat("AIC Comparison Table:\n"); print(table2_wide); cat("\n")
write.csv(table2_wide, file.path(output_dir, "Table2_AIC_Comparison.csv"), row.names = FALSE)
cat("Saved: Table2_AIC_Comparison.csv\n\n")

# ==============================================================================
# TABLE S1: 4-PAR COEFFICIENTS
# ==============================================================================

cat("========== TABLE S1: 4-PAR COEFFICIENTS ==========\n\n")

# Merge display name into par4
par4_disp <- par4 %>%
  mutate(Center = disp_map[Analysis])

tableS1 <- par4_disp %>%
  select(Center,
         a, se_a, b, se_b, c, se_c, d, se_d,
         AIC, BIC, N_subjects, N_events) %>%
  mutate(
    a    = round(a,    4), se_a = round(se_a, 4),
    b    = round(b,    6), se_b = round(se_b, 6),
    c    = round(c,    4), se_c = round(se_c, 4),
    d    = round(d,    4), se_d = round(se_d, 4),
    AIC  = round(AIC,  1), BIC  = round(BIC,  1)
  )

cat("4-par Coefficients:\n"); print(tableS1); cat("\n")
write.csv(tableS1, file.path(output_dir, "TableS1_4par_Coefficients.csv"), row.names = FALSE)
cat("Saved: TableS1_4par_Coefficients.csv\n\n")

# ==============================================================================
# TABLE S2: MODEL SELECTION SUMMARY
# Compares 4-par AIC vs. best simple (parametric) AIC vs. best spline AIC.
# Winner is determined among the three PARAMETRIC families only
# (4par vs. best simple); spline is shown for reference.
# ==============================================================================

cat("========== TABLE S2: MODEL SELECTION ==========\n\n")

best_in <- function(sub_df, models) {
  rows <- sub_df[sub_df$Model %in% models & !is.na(sub_df$AIC), ]
  if (nrow(rows) == 0) return(list(model = NA_character_, aic = NA_real_))
  list(model = rows$Model[which.min(rows$AIC)], aic = min(rows$AIC))
}

tableS2 <- lapply(unique(all_coefs$Analysis), function(aname) {
  sub  <- all_coefs[all_coefs$Analysis == aname & !is.na(all_coefs$AIC), ]
  r4   <- sub[sub$Model == "4par", ]
  bs   <- best_in(sub, SIMPLE_MODELS)
  bsp  <- best_in(sub, SPLINE_MODELS)

  aic_4par  <- if (nrow(r4) > 0) r4$AIC[1] else NA_real_
  param_aics <- c(aic_4par, bs$aic)
  winner     <- c("4par", bs$model)[which.min(param_aics)]

  data.frame(
    Center         = disp_map[aname],
    AIC_4par       = round(aic_4par,   1),
    AIC_BestSimple = round(bs$aic,     1),
    Best_Simple    = bs$model,
    Winner_Param   = winner,
    AIC_BestSpline = round(bsp$aic,    1),
    Best_Spline    = bsp$model,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

cat("Model Selection Summary:\n"); print(tableS2); cat("\n")
write.csv(tableS2, file.path(output_dir, "TableS2_ModelSelection.csv"), row.names = FALSE)
cat("Saved: TableS2_ModelSelection.csv\n\n")

# ==============================================================================
# SUMMARY
# ==============================================================================

cat("========== TABLE GENERATION COMPLETE ==========\n\n")
cat("Tables saved to:", output_dir, "\n")
for (f in list.files(output_dir)) cat(" -", f, "\n")
