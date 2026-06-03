###############################################################################
# 01_MASTER_FUNCTIONS.R
# All functions for RTS,S analysis pipeline
# Sections: (1A) non-stratified 4-par, (1B) stratified 4-par,
#           (2) coxph/spline models, (3) NCA, (4) data prep, (5) bootstrap
###############################################################################

library(tidyverse)
library(survival)
library(splines)

# ==============================================================================
# SECTION 1A: Non-stratified 4-parameter model functions
# Use for individual single-center analyses
# Exact code from Functions4ParG1.R
# ==============================================================================

gfun <- function(t, a, b, c, d)
  ifelse(is.na(t), 0, (a * exp(-b * t^c) + d) * (t > 0))

dicp.dose <- function(data, doseX = NULL) {
  id     <- data$id
  event  <- data$event
  startT <- data$startT
  endT   <- data$endT
  sort.t <- sort(unique(endT[event == 1]))
  treat  <- data$treat

  if (length(doseX) > 1) {
    Dmatrix <- as.matrix(data[, doseX])
  } else {
    Dmatrix <- matrix(0, nrow(data))
  }

  dic.list <- vector("list", length(sort.t))
  for (i in seq_along(sort.t)) {
    f.sub <- which((endT == sort.t[i]) & (event == 1))
    Rset  <- which((startT < sort.t[i]) & (endT >= sort.t[i]))
    dis.matrix <- apply(Dmatrix, 2,
      function(w) (sort.t[i] - w) * ((sort.t[i] - w) > 0) * (treat == 1))
    dic.list[[i]] <- list(sort.t = sort.t[i], f.sub = f.sub,
                          Rset = Rset, dis.matrix = dis.matrix)
  }
  dic.list
}

likpd.dose <- function(parvec, fX = NULL, data, diclst, fun = gfun) {
  a.iter <- parvec[1]; b.iter <- exp(parvec[2])
  c.iter <- exp(parvec[3]); d.iter <- parvec[4]

  if (!is.null(fX)) {
    X0 <- data[, fX, drop = FALSE]
    for (j in seq_along(fX))
      if (is.factor(X0[[j]])) {
        repX <- model.matrix(~ X0[[j]])[, -1, drop = FALSE]
        X0   <- cbind(X0[, -j, drop = FALSE], repX)
      }
    X0 <- as.matrix(X0)
    beta.iter <- parvec[-c(1:4)]
  } else {
    X0 <- matrix(0, nrow(data), 1); beta.iter <- 0
  }

  lik <- 0
  for (i in seq_along(diclst)) {
    Rset  <- diclst[[i]]$Rset; f.sub <- diclst[[i]]$f.sub
    EX    <- X0 %*% beta.iter
    gt    <- apply(diclst[[i]]$dis.matrix, 2, fun,
                   a = a.iter, b = b.iter, c = c.iter, d = d.iter)
    Gt    <- rowSums(gt)
    A     <- sum(EX[f.sub] + Gt[f.sub])
    B     <- sum(exp(EX[Rset] + Gt[Rset]))
    lik   <- lik + A - length(f.sub) * log(B)
  }
  -lik
}

dicp.dose.robust <- function(data, doseX = NULL) {
  event  <- data$event; startT <- data$startT
  endT   <- data$endT;  tt     <- endT; treat  <- data$treat

  if (length(doseX) > 1) {
    Dmatrix <- as.matrix(data[, doseX])
  } else {
    Dmatrix <- matrix(0, nrow(data))
  }

  dic.robust.list <- vector("list", length(tt))
  for (i in seq_along(tt)) {
    Rset   <- which((startT < tt[i]) & (endT >= tt[i]))
    Rofset <- which((tt > startT[i]) & (tt <= endT[i]) & (event == 1))
    dis.matrix <- apply(Dmatrix, 2,
      function(w) (tt[i] - w) * ((tt[i] - w) > 0) * (treat == 1))
    dic.robust.list[[i]] <- list(f.sub = i, Rset = Rset,
                                 Rofset = Rofset, dis.matrix = dis.matrix)
  }
  dic.robust.list
}

gr.pd.robust <- function(parvec, fX = NULL, data, diclst, fun = gfun) {
  a.iter <- parvec[1]; b.iter <- exp(parvec[2])
  c.iter <- exp(parvec[3]); d.iter <- parvec[4]

  if (!is.null(fX)) {
    X0 <- data[, fX, drop = FALSE]
    for (j in seq_along(fX))
      if (is.factor(X0[[j]])) {
        repX <- model.matrix(~ X0[[j]])[, -1, drop = FALSE]
        X0   <- cbind(X0[, -j, drop = FALSE], repX)
      }
    X0 <- as.matrix(X0); beta.iter <- parvec[-c(1:4)]
  } else {
    X0 <- matrix(0, nrow(data), 1); beta.iter <- 0
  }

  n <- nrow(data); np <- length(parvec)
  U    <- matrix(0, length(diclst), np)
  Gt   <- matrix(0, length(diclst), n)
  part1 <- matrix(0, length(diclst), length(beta.iter))
  part2 <- matrix(0, length(diclst), length(beta.iter))
  dGda  <- matrix(0, length(diclst), n)
  dGdb  <- matrix(0, length(diclst), n)
  dGdc  <- matrix(0, length(diclst), n)
  dGdd  <- matrix(0, length(diclst), n)
  S0    <- numeric(length(diclst))
  S1a   <- numeric(length(diclst)); S1b <- numeric(length(diclst))
  S1c   <- numeric(length(diclst)); S1d <- numeric(length(diclst))

  for (i in seq_along(diclst)) {
    f.sub <- diclst[[i]]$f.sub; Rset <- diclst[[i]]$Rset
    gt <- apply(diclst[[i]]$dis.matrix, 2, fun,
                a = a.iter, b = b.iter, c = c.iter, d = d.iter)
    Gt[i, ] <- rowSums(gt)
    Xt <- as.vector(as.matrix(X0[Rset, ]) %*% beta.iter)
    S0[i] <- sum(exp(Xt + Gt[i, Rset]))
    part1[i, ] <- X0[f.sub, ]
    if (length(Rset) == 1 | length(beta.iter) == 1)
      part2[i, ] <- sum(exp(Xt + Gt[i, Rset]) * X0[Rset, ])
    else
      part2[i, ] <- colSums(exp(Xt + Gt[i, Rset]) * X0[Rset, ])
    if (np > 4) U[i, 5:np] <- part1[i, ] - part2[i, ] / S0[i]

    dGda[i, ] <- rowSums(apply(diclst[[i]]$dis.matrix, 2,
      function(w) ifelse(is.na(w), 0, exp(-b.iter * w^c.iter) * (w > 0))))
    dGdb[i, ] <- rowSums(apply(diclst[[i]]$dis.matrix, 2,
      function(w) ifelse(is.na(w), 0, -w^c.iter * a.iter * exp(-b.iter * w^c.iter) * b.iter)))
    dGdc[i, ] <- rowSums(apply(diclst[[i]]$dis.matrix, 2,
      function(w) ifelse(!is.na(w) & (w > 0),
        -a.iter * exp(-b.iter * w^c.iter) * b.iter * w^c.iter * log(w) * c.iter, 0)))
    dGdd[i, ] <- rowSums(apply(diclst[[i]]$dis.matrix, 2,
      function(w) ifelse(is.na(w), 0, (w > 0) * 1)))

    S1a[i] <- sum(exp(Xt + Gt[i, Rset]) * dGda[i, Rset])
    S1b[i] <- sum(exp(Xt + Gt[i, Rset]) * dGdb[i, Rset])
    S1c[i] <- sum(exp(Xt + Gt[i, Rset]) * dGdc[i, Rset])
    S1d[i] <- sum(exp(Xt + Gt[i, Rset]) * dGdd[i, Rset])
    U[i, 1] <- dGda[i, f.sub] - S1a[i] / S0[i]
    U[i, 2] <- dGdb[i, f.sub] - S1b[i] / S0[i]
    U[i, 3] <- dGdc[i, f.sub] - S1c[i] / S0[i]
    U[i, 4] <- dGdd[i, f.sub] - S1d[i] / S0[i]
  }

  V <- matrix(0, length(diclst), np)
  for (i in seq_along(diclst)) {
    f.sub  <- diclst[[i]]$f.sub
    Rofset <- diclst[[i]]$Rofset
    Xt     <- as.vector(as.matrix(part1[Rofset, ]) %*% beta.iter)
    wt     <- exp(Xt + as.vector(Gt[Rofset, f.sub])) / S0[Rofset]
    if (np > 4)
      V[i, 5:np] <- U[i, 5:np] -
        sum((part1[Rofset, ] - part2[Rofset, ] / S0[Rofset]) * wt)
    V[i, 1] <- U[i, 1] - sum((dGda[Rofset, f.sub] - S1a[Rofset] / S0[Rofset]) * wt)
    V[i, 2] <- U[i, 2] - sum((dGdb[Rofset, f.sub] - S1b[Rofset] / S0[Rofset]) * wt)
    V[i, 3] <- U[i, 3] - sum((dGdc[Rofset, f.sub] - S1c[Rofset] / S0[Rofset]) * wt)
    V[i, 4] <- U[i, 4] - sum((dGdd[Rofset, f.sub] - S1d[Rofset] / S0[Rofset]) * wt)
  }
  V
}

Robust.error <- function(coefficients, Hess, clusterID = NULL, data,
                          fX = NULL, doseX = NULL, fun = gfun) {
  dic.pd.plus <- dicp.dose.robust(data = data, doseX = doseX)
  U <- gr.pd.robust(coefficients, fX = fX, data = data,
                    diclst = dic.pd.plus, fun = fun)
  score <- colSums(U[data$event == 1, , drop = FALSE])
  if (is.null(clusterID)) clusterID <- unique(data$id)
  else clusterID <- unique(clusterID)

  clusterM <- matrix(0, length(coefficients), length(coefficients))
  for (id_i in clusterID) {
    pos <- which(data$id == id_i & data$event == 1)
    if (length(pos) == 1)
      clusterM <- clusterM + (U[pos, ]) %*% t(U[pos, ])
    else if (length(pos) > 1)
      clusterM <- clusterM + (colSums(U[pos, ])) %*% t(colSums(U[pos, ]))
  }
  clusterH <- solve(Hess) %*% clusterM %*% solve(Hess)
  list(Score = score, ClusterH = clusterH)
}

# ==============================================================================
# SECTION 1B: Stratified 4-parameter model functions
# Use for pooled multi-center analyses (stratified partial likelihood)
# Exact code from Functions4ParG1_stratified.R
# ==============================================================================

dicp.dose.stratified <- function(data, doseX = NULL, strata = "CENTER") {
  data[[strata]] <- factor(data[[strata]])
  strata_levels  <- levels(data[[strata]])
  dic.all <- list()

  for (s in strata_levels) {
    data_s <- data[data[[strata]] == s, ]
    sort.t <- sort(unique(data_s$endT[data_s$event == 1]))
    treat  <- data_s$treat

    if (!is.null(doseX) && length(doseX) > 0)
      Dmatrix <- as.matrix(data_s[, doseX, drop = FALSE])
    else
      Dmatrix <- matrix(0, nrow(data_s), 1)

    dic.list <- vector("list", length(sort.t))
    for (i in seq_along(sort.t)) {
      f.sub <- which((data_s$endT == sort.t[i]) & (data_s$event == 1))
      Rset  <- which((data_s$startT < sort.t[i]) & (data_s$endT >= sort.t[i]))
      dis.matrix <- apply(Dmatrix, 2,
        function(w) (sort.t[i] - w) * ((sort.t[i] - w) > 0) * (treat == 1))
      dic.list[[i]] <- list(f.sub = f.sub, Rset = Rset, dis.matrix = dis.matrix)
    }
    dic.all[[s]] <- dic.list
  }
  dic.all
}

dicp.dose.robust.stratified <- function(data, doseX = NULL, strata = "CENTER") {
  data[[strata]] <- factor(data[[strata]])
  strata_levels  <- levels(data[[strata]])
  dic.robust.all <- list()

  for (s in strata_levels) {
    data_s <- data[data[[strata]] == s, ]
    tt     <- data_s$endT; treat <- data_s$treat

    if (!is.null(doseX) && length(doseX) > 0)
      Dmatrix <- as.matrix(data_s[, doseX, drop = FALSE])
    else
      Dmatrix <- matrix(0, nrow(data_s), 1)

    dic.robust.list <- vector("list", length(tt))
    for (i in seq_along(tt)) {
      Rset   <- which((data_s$startT < tt[i]) & (data_s$endT >= tt[i]))
      Rofset <- which((tt > data_s$startT[i]) & (tt <= data_s$endT[i]) & (data_s$event == 1))
      dis.matrix <- apply(Dmatrix, 2,
        function(w) (tt[i] - w) * ((tt[i] - w) > 0) * (treat == 1))
      dic.robust.list[[i]] <- list(f.sub = i, Rset = Rset,
                                   Rofset = Rofset, dis.matrix = dis.matrix)
    }
    dic.robust.all[[s]] <- dic.robust.list
  }
  dic.robust.all
}

likpd.dose.stratified <- function(parvec, fX = NULL, data, diclst, fun = gfun) {
  a.iter <- parvec[1]; b.iter <- exp(parvec[2])
  c.iter <- exp(parvec[3]); d.iter <- parvec[4]

  if (!is.null(fX) && length(fX) > 0) {
    X0 <- data[, fX, drop = FALSE]
    for (j in seq_along(fX))
      if (is.factor(X0[[j]])) {
        dX <- data.frame(X0[[j]])
        repX <- model.matrix(~ X0[[j]], dX)[, -1, drop = FALSE]
        X0   <- cbind(X0[, -j, drop = FALSE], repX)
      }
    X0 <- as.matrix(X0); beta.iter <- parvec[-(1:4)]
  } else {
    X0 <- NULL; beta.iter <- NULL
  }

  lik <- 0
  for (s in names(diclst)) {
    dic_s  <- diclst[[s]]
    data_s <- data[data$CENTER == s, ]

    for (i in seq_along(dic_s)) {
      Rset  <- dic_s[[i]]$Rset; f.sub <- dic_s[[i]]$f.sub
      if (length(Rset) == 0 || length(f.sub) == 0) next

      gt <- apply(dic_s[[i]]$dis.matrix, 2, fun,
                  a = a.iter, b = b.iter, c = c.iter, d = d.iter)
      Gt <- rowSums(gt)
      EX <- if (!is.null(X0)) as.vector(as.matrix(data_s[, fX]) %*% beta.iter)
            else rep(0, nrow(data_s))

      A <- sum(EX[f.sub] + Gt[f.sub])
      B <- sum(exp(EX[Rset] + Gt[Rset]))
      if (B <= 0 || is.nan(B)) B <- 1e-12
      lik <- lik + A - length(f.sub) * log(B)
    }
  }
  as.numeric(-lik)
}

gr.pd.robust.stratified <- function(parvec, fX = NULL, data, diclst, fun = gfun) {
  a.iter <- parvec[1]; b.iter <- exp(parvec[2])
  c.iter <- exp(parvec[3]); d.iter <- parvec[4]

  if (!is.null(fX) && length(fX) > 0) {
    X0 <- data[, fX, drop = FALSE]
    for (j in seq_along(fX))
      if (is.factor(X0[[j]])) {
        dX <- data.frame(X0[[j]])
        repX <- model.matrix(~ X0[[j]], dX)[, -1, drop = FALSE]
        X0   <- cbind(X0[, -j, drop = FALSE], repX)
      }
    X0 <- as.matrix(X0); beta.iter <- parvec[-(1:4)]
  } else {
    X0 <- NULL; beta.iter <- NULL
  }

  np    <- length(parvec)
  U_all <- matrix(0, nrow = 0, ncol = np)

  for (s in names(diclst)) {
    dic_s  <- diclst[[s]]
    data_s <- data[data$CENTER == s, ]
    ns     <- nrow(data_s)
    U      <- matrix(0, length(dic_s), np)
    Gt     <- matrix(0, length(dic_s), ns)

    for (i in seq_along(dic_s)) {
      f.sub <- dic_s[[i]]$f.sub; Rset <- dic_s[[i]]$Rset
      gt    <- apply(dic_s[[i]]$dis.matrix, 2, fun,
                     a = a.iter, b = b.iter, c = c.iter, d = d.iter)
      Gt[i, ] <- rowSums(gt)
      EX <- if (!is.null(X0)) as.vector(X0 %*% beta.iter)
            else rep(0, ns)

      S0  <- sum(exp(EX[Rset] + Gt[i, Rset]))
      dGda <- rowSums(apply(dic_s[[i]]$dis.matrix, 2,
        function(w) ifelse(is.na(w), 0, exp(-b.iter * w^c.iter) * (w > 0))))
      dGdb <- rowSums(apply(dic_s[[i]]$dis.matrix, 2,
        function(w) ifelse(is.na(w), 0, -w^c.iter * a.iter * exp(-b.iter * w^c.iter) * b.iter)))
      dGdc <- rowSums(apply(dic_s[[i]]$dis.matrix, 2,
        function(w) ifelse(!is.na(w) & (w > 0),
          -a.iter * exp(-b.iter * w^c.iter) * b.iter * w^c.iter * log(w) * c.iter, 0)))
      dGdd <- rowSums(apply(dic_s[[i]]$dis.matrix, 2,
        function(w) ifelse(is.na(w), 0, (w > 0) * 1)))

      S1a <- sum(exp(EX[Rset] + Gt[i, Rset]) * dGda[Rset])
      S1b <- sum(exp(EX[Rset] + Gt[i, Rset]) * dGdb[Rset])
      S1c <- sum(exp(EX[Rset] + Gt[i, Rset]) * dGdc[Rset])
      S1d <- sum(exp(EX[Rset] + Gt[i, Rset]) * dGdd[Rset])

      U[i, 1] <- dGda[f.sub] - S1a / S0
      U[i, 2] <- dGdb[f.sub] - S1b / S0
      U[i, 3] <- dGdc[f.sub] - S1c / S0
      U[i, 4] <- dGdd[f.sub] - S1d / S0

      if (!is.null(X0) && np > 4) {
        part1 <- X0[f.sub, ]; part2 <- colSums(exp(EX[Rset] + Gt[i, Rset]) * X0[Rset, , drop = FALSE])
        U[i, 5:np] <- part1 - part2 / S0
      }
    }
    U_all <- rbind(U_all, U)
  }
  U_all
}

Robust.error.stratified <- function(coefficients, Hess, clusterID = NULL, data,
                                     fX = NULL, doseX = NULL, fun = gfun,
                                     strata = "CENTER") {
  dic.pd.plus <- dicp.dose.robust.stratified(data = data, doseX = doseX, strata = strata)
  U <- gr.pd.robust.stratified(coefficients, fX = fX, data = data,
                                diclst = dic.pd.plus, fun = fun)
  if (is.null(clusterID)) clusterID <- unique(data$id)
  else clusterID <- unique(clusterID)

  clusterM <- matrix(0, length(coefficients), length(coefficients))
  for (id_i in clusterID) {
    pos <- which(data$id == id_i & data$event == 1)
    if (length(pos) == 1)
      clusterM <- clusterM + (U[pos, ]) %*% t(U[pos, ])
    else if (length(pos) > 1) {
      Ui <- colSums(U[pos, , drop = FALSE])
      clusterM <- clusterM + (Ui %*% t(Ui))
    }
  }
  clusterH <- solve(Hess) %*% clusterM %*% solve(Hess)
  score    <- colSums(U[data$event == 1, , drop = FALSE])
  list(Score = score, ClusterH = clusterH)
}

# ==============================================================================
# SECTION 2: Model fitting wrappers
# ==============================================================================

# Fit 4-par model — set stratified=TRUE for pooled multi-center analyses
fit_4par_model <- function(data, stratified = FALSE, verbose = FALSE) {
  par0 <- c(0, 0, 0, 0)  # a, log_b, log_c, d

  if (!stratified) {
    dic.pd <- dicp.dose(data = data, doseX = NULL)
    fit <- optim(par0, likpd.dose, fX = NULL, data = data, diclst = dic.pd, fun = gfun,
                 method = "BFGS", hessian = TRUE,
                 control = list(maxit = 2000, trace = as.integer(verbose)))

    lik <- -likpd.dose(fit$par, fX = NULL, data = data, diclst = dic.pd, fun = gfun)
    SEs <- Robust.error(fit$par, Hess = fit$hessian, clusterID = unique(data$id),
                        data = data, fX = NULL, doseX = NULL, fun = gfun)
  } else {
    data$CENTER <- factor(data$CENTER)
    dic.pd <- dicp.dose.stratified(data = data, doseX = NULL, strata = "CENTER")
    fit <- optim(par0, likpd.dose.stratified, fX = NULL, data = data, diclst = dic.pd, fun = gfun,
                 method = "BFGS", hessian = TRUE,
                 control = list(maxit = 2000, trace = as.integer(verbose)))

    lik <- -likpd.dose.stratified(fit$par, fX = NULL, data = data, diclst = dic.pd, fun = gfun)
    SEs <- Robust.error.stratified(fit$par, Hess = fit$hessian, clusterID = unique(data$id),
                                    data = data, fX = NULL, doseX = NULL, fun = gfun,
                                    strata = "CENTER")
  }

  if (fit$convergence != 0 && verbose)
    warning("4-par model did not converge. Message: ", fit$message)

  a <- fit$par[1]; b <- exp(fit$par[2]); c_par <- exp(fit$par[3]); d <- fit$par[4]
  n_obs <- nrow(data)
  aic <- -2 * lik + 2 * 4
  bic <- -2 * lik + log(n_obs) * 4

  errors <- sqrt(diag(SEs$ClusterH))
  se <- numeric(4)
  se[1] <- errors[1]; se[2] <- b * errors[2]; se[3] <- c_par * errors[3]; se[4] <- errors[4]

  list(a = a, b = b, c = c_par, d = d, se = se,
       par_raw = fit$par, lik = lik, aic = aic, bic = bic,
       hessian = fit$hessian, cluster_vcov = SEs$ClusterH,
       convergence = fit$convergence,
       n_subjects = length(unique(data$id)),
       n_events = sum(data$event), n_obs = n_obs)
}

# Fit all linear-in-parameter coxph models (PH, t, sqrt, 1/t, log)
# strata(CENTER) is included when stratified=TRUE (for pooled analyses)
fit_coxph_models <- function(data, stratified = FALSE) {
  strata_part <- if (stratified) " + strata(CENTER)" else ""

  safe_cox <- function(transform_name) {
    tryCatch({
      if (transform_name == "ph") {
        fml <- as.formula(paste0(
          "Surv(startT, endT, event) ~ treat + cluster(id)", strata_part))
        fit <- coxph(fml, data = data, method = "breslow", robust = TRUE,
                     control = coxph.control(timefix = FALSE))
        beta0 <- fit$coefficients["treat"]; beta1 <- 0
      } else {
        fml <- as.formula(paste0(
          "Surv(startT, endT, event) ~ treat + tt(treat) + cluster(id)", strata_part))
        tt_fn <- switch(transform_name,
          "t"    = function(x, t, ...) x * t,
          "sqrt" = function(x, t, ...) x * sqrt(t),
          "inv"  = function(x, t, ...) x * (1 / t),
          "log"  = function(x, t, ...) x * log(t)
        )
        fit   <- coxph(fml, data = data, tt = tt_fn, method = "breslow", robust = TRUE)
        coefs <- fit$coefficients
        beta0 <- coefs["treat"]; beta1 <- coefs["tt(treat)"]
      }

      list(fit = fit, beta0 = beta0, beta1 = beta1,
           transform = transform_name,
           aic = AIC(fit), bic = BIC(fit), lik = fit$loglik[2],
           n_subjects = length(unique(data$id)), n_events = sum(data$event))
    }, error = function(e) {
      warning("coxph ", transform_name, " failed: ", e$message); NULL
    })
  }

  list(ph = safe_cox("ph"), t = safe_cox("t"), sqrt = safe_cox("sqrt"),
       inv = safe_cox("inv"), log = safe_cox("log"))
}

# Helper function for spline models (matching PP_*.Rmd exactly)
fit_tve_spline <- function(data, knots, boundary_knots = NULL,
                            stratified = FALSE) {
  if (is.null(boundary_knots))
    boundary_knots <- c(0, max(data$endT))

  spline_builder <- function(t)
    ns(t, knots = knots, Boundary.knots = boundary_knots)

  strata_term <- if (stratified) "+ strata(CENTER)" else ""
  fml <- as.formula(paste0(
    "Surv(startT, endT, event) ~ treat + tt(treat) + cluster(id) ", strata_term))

  fit <- coxph(fml, data = data,
               tt = function(x, t, ...) x * spline_builder(t),
               method = "breslow", robust = TRUE)
  attr(fit, "spline_builder")   <- spline_builder
  attr(fit, "knots")            <- knots
  attr(fit, "boundary_knots")   <- boundary_knots
  fit
}

# Fit splines with 1–5 interior knots; knots at event-time quantiles
fit_spline_models <- function(data, stratified = FALSE) {
  event_times <- data$endT[data$event == 1]
  t_max <- max(data$endT)
  bk <- c(0, t_max)

  knot_list <- list(
    k1 = quantile(event_times, c(0.5)),
    k2 = quantile(event_times, c(1/3, 2/3)),
    k3 = quantile(event_times, c(0.25, 0.5, 0.75)),
    k4 = quantile(event_times, c(0.2, 0.4, 0.6, 0.8)),
    k5 = quantile(event_times, c(1/6, 2/6, 3/6, 4/6, 5/6))
  )

  results <- list()
  for (k in names(knot_list)) {
    tryCatch({
      fit <- fit_tve_spline(data, knots = knot_list[[k]],
                             boundary_knots = bk, stratified = stratified)
      coefs  <- fit$coefficients
      b_treat  <- coefs["treat"]
      b_spline <- coefs[grep("tt\\(treat\\)", names(coefs))]
      builder  <- attr(fit, "spline_builder")

      results[[k]] <- list(
        fit          = fit,
        beta_treat   = b_treat,
        beta_spline  = b_spline,
        knots        = knot_list[[k]],
        boundary_knots = bk,
        spline_builder = builder,
        aic          = AIC(fit),
        bic          = BIC(fit),
        lik          = fit$loglik[2],
        n_knots      = as.integer(sub("k", "", k)),
        n_subjects   = length(unique(data$id)),
        n_events     = sum(data$event)
      )
    }, error = function(e) {
      warning("Spline ", k, " failed: ", e$message)
    })
  }
  results
}

# ==============================================================================
# SECTION 2B: VE(t) evaluation functions
# ==============================================================================

VE_func <- function(t, a, b, c, d)
  1 - exp(a * exp(-b * t^c) + d)

VE_linear <- function(t, beta0, beta1, transform = "t") {
  ft <- switch(transform,
    "ph"   = 0,
    "t"    = t,
    "sqrt" = sqrt(t),
    "inv"  = ifelse(t > 0, 1 / t, NA_real_),
    "log"  = ifelse(t > 0, log(t), NA_real_)
  )
  1 - exp(beta0 + beta1 * ft)
}

VE_spline_vec <- function(t_vec, beta_treat, beta_spline, spline_builder) {
  sapply(t_vec, function(t) {
    basis_t <- as.vector(spline_builder(t))
    log_hr  <- beta_treat + sum(beta_spline * basis_t)
    1 - exp(log_hr)
  })
}

# ==============================================================================
# SECTION 3: NCA calculation (CORRECT formula)
# cases_averted = events_c / risktime_c × ∫VE(t)dt × 1000
# ==============================================================================

risktime <- function(start, end, start.t, end.t) {
  case_when(
    end <= start.t                              ~ 0,
    start <= start.t & end <= end.t            ~ end - start.t,
    start <= start.t & end > end.t             ~ end.t - start.t,
    start > start.t & end <= end.t             ~ end - start,
    start > start.t & start < end.t & end > end.t ~ end.t - start,
    TRUE                                        ~ 0
  )
}

calculate_NCA <- function(data, ve_func_integrable, breaks = seq(0, 17, by = 1)) {
  control <- filter(data, treat == 0)
  n_months <- length(breaks) - 1

  events_c   <- integer(n_months)
  risktime_c <- numeric(n_months)

  for (i in seq_len(n_months)) {
    lo <- breaks[i]; hi <- breaks[i + 1]
    events_c[i]   <- sum(control$event == 1 & control$endT > lo & control$endT <= hi,
                         na.rm = TRUE)
    risktime_c[i] <- sum(risktime(control$startT, control$endT, lo, hi), na.rm = TRUE)
  }

  # Integral of VE(t) over each monthly interval
  ve_auc <- sapply(seq_len(n_months), function(i) {
    lo <- breaks[i]; hi <- breaks[i + 1]
    lo_adj <- if (lo == 0) 1e-6 else lo  # avoid singularity for inv/log models
    tryCatch(
      integrate(ve_func_integrable, lower = lo_adj, upper = hi)$value,
      error = function(e) NA_real_
    )
  })

  incidence_c   <- events_c / risktime_c
  cases_averted <- incidence_c * ve_auc * 1000
  cases_averted[is.nan(cases_averted) | is.infinite(cases_averted)] <- 0
  cases_averted[risktime_c == 0] <- 0

  data.frame(
    month         = seq_len(n_months),
    events_c      = events_c,
    risktime_c    = risktime_c,
    incidence_c   = incidence_c,
    ve_auc        = ve_auc,
    cases_averted = cases_averted
  )
}

# ==============================================================================
# SECTION 4: Data preparation
# ==============================================================================

prepare_data <- function(df_raw, CENTER_filter = NULL) {
  df <- df_raw %>%
    filter(end > start) %>%
    mutate(
      id     = PID,
      event  = as.integer(event),
      startT = start,
      endT   = end,
      treat  = GROUP_NB,
      CENTER = as.factor(CENTER)
    ) %>%
    filter(!is.na(id), !is.na(event), !is.na(startT), !is.na(endT), !is.na(treat))

  if (!is.null(CENTER_filter))
    df <- df %>% filter(CENTER %in% CENTER_filter)

  # Re-factor CENTER to drop unused levels
  df$CENTER <- droplevels(df$CENTER)
  df
}

# ==============================================================================
# SECTION 5: Block bootstrap (efficient — lapply + bind_rows)
# ==============================================================================

block_bootstrap_sample <- function(data, B = 1000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  unique_ids <- unique(data$id)
  n_subjects <- length(unique_ids)

  lapply(seq_len(B), function(b) {
    sampled_ids <- sample(unique_ids, size = n_subjects, replace = TRUE)
    new_id      <- seq_along(sampled_ids)
    parts <- lapply(seq_along(sampled_ids), function(k) {
      rows <- data[data$id == sampled_ids[k], ]
      rows$id <- new_id[k]
      rows
    })
    bind_rows(parts)
  })
}

# ==============================================================================
# SECTION 6: Center name mapping and display label builder
# ==============================================================================

# Static mapping: analysis name → readable base name
CENTER_BASE_NAMES <- c(
  CENTER_2  = "Kenya center 3",
  CENTER_3  = "Gabon",
  CENTER_8  = "Ghana center 1",
  CENTER_9  = "Malawi",
  CENTER_10 = "Tanzania center 1",
  CENTER_11 = "Burkina Faso",
  CENTER_13 = "Kenya center 1",
  CENTER_15 = "Kenya center 2",
  CENTER_16 = "Tanzania center 2",
  CENTER_19 = "Ghana center 2",
  Ghana     = "Ghana",
  Kenya     = "Kenya",
  Tanzania  = "Tanzania",
  LowInc    = "Low incidence",
  Overall   = "Overall"
)

# Build a named vector: analysis_name -> "Base name (E = nnnn)"
# Pass df_raw (raw CSV) and the same ANALYSIS_SPECS list used in 02_RunAnalyses
build_center_labels <- function(df_raw, analysis_specs) {
  labels <- character(length(analysis_specs))
  names(labels) <- sapply(analysis_specs, `[[`, "name")

  for (spec in analysis_specs) {
    aname <- spec$name
    df    <- prepare_data(df_raw, CENTER_filter = spec$centers)
    n_ev  <- sum(df$event, na.rm = TRUE)
    base  <- CENTER_BASE_NAMES[aname]
    if (is.na(base)) base <- aname
    labels[aname] <- paste0(base, " (E = ", n_ev, ")")
  }
  labels
}

# ==============================================================================
# SECTION 7: Delta-method confidence bands
# ==============================================================================

# 4-parameter model: parameters on optimization scale (a, log_b, log_c, d)
# V: 4x4 sandwich variance (ClusterH from Robust.error / Robust.error.stratified)
delta_band_4par <- function(par_raw, V, tgrid, alpha = 0.05) {
  a     <- par_raw[1]; log_b <- par_raw[2]
  log_c <- par_raw[3]; d     <- par_raw[4]
  b     <- exp(log_b); cc    <- exp(log_c)
  z     <- qnorm(1 - alpha / 2)

  tc       <- tgrid ^ cc
  exp_term <- exp(-b * tc)
  log_t    <- log(pmax(tgrid, 1e-12))
  g        <- a * exp_term + d

  J <- cbind(
    dg_da    =  exp_term,
    dg_dlogb = -a * b  * tc * exp_term,
    dg_dlogc = -a * b * cc * tc * log_t * exp_term,
    dg_dd    =  rep(1, length(tgrid))
  )

  var_g <- rowSums((J %*% V) * J)
  se_g  <- sqrt(pmax(var_g, 0))
  g_lo  <- g - z * se_g
  g_hi  <- g + z * se_g

  data.frame(t = tgrid, ve = 1 - exp(g),
             lower = 1 - exp(g_hi), upper = 1 - exp(g_lo), se_g = se_g)
}

# Linear coxph models (PH, t, sqrt, inv, log)
# fit_obj: element of the list returned by fit_coxph_models()
# V comes from fit_obj$fit$var (robust variance stored in coxph object)
delta_band_linear <- function(fit_obj, tgrid, alpha = 0.05) {
  beta0 <- fit_obj$beta0
  beta1 <- fit_obj$beta1
  tr    <- fit_obj$transform
  V     <- fit_obj$fit$var
  z     <- qnorm(1 - alpha / 2)

  ft <- switch(tr,
    ph   = rep(0, length(tgrid)),
    t    = tgrid,
    sqrt = sqrt(tgrid),
    inv  = ifelse(tgrid > 0, 1 / tgrid, NA_real_),
    log  = ifelse(tgrid > 0, log(tgrid), NA_real_)
  )

  g <- beta0 + beta1 * ft

  if (tr == "ph") {
    # Only one coefficient; V is 1x1
    se_g <- rep(sqrt(pmax(V[1, 1], 0)), length(tgrid))
  } else {
    J    <- cbind(1, ft)
    var_g <- rowSums((J %*% V) * J)
    se_g  <- sqrt(pmax(var_g, 0))
  }

  g_lo <- g - z * se_g
  g_hi <- g + z * se_g

  data.frame(t = tgrid, ve = 1 - exp(g),
             lower = 1 - exp(g_hi), upper = 1 - exp(g_lo), se_g = se_g)
}

# Natural-spline coxph models (k1–k5)
# fit_obj: element of the list returned by fit_spline_models()
# V comes from fit_obj$fit$var (robust variance)
delta_band_spline <- function(fit_obj, tgrid, alpha = 0.05) {
  builder <- fit_obj$spline_builder
  V       <- fit_obj$fit$var
  z       <- qnorm(1 - alpha / 2)

  # Jacobian: row for each t is [1, B_1(t), ..., B_k(t)]
  J <- t(sapply(tgrid, function(t) c(1, as.vector(builder(t)))))

  g <- as.vector(J %*% c(fit_obj$beta_treat, fit_obj$beta_spline))

  var_g <- rowSums((J %*% V) * J)
  se_g  <- sqrt(pmax(var_g, 0))
  g_lo  <- g - z * se_g
  g_hi  <- g + z * se_g

  data.frame(t = tgrid, ve = 1 - exp(g),
             lower = 1 - exp(g_hi), upper = 1 - exp(g_lo), se_g = se_g)
}

# ==============================================================================
# SECTION 8: CSV SERIALIZATION HELPERS
# Save/reconstruct model fit objects from CSV (no RDS required)
# ==============================================================================

# Serialize / deserialize numeric vectors to semicolon-delimited strings
vec_to_str <- function(v) paste(unname(v), collapse = ";")
str_to_vec <- function(s) as.numeric(strsplit(as.character(s), ";")[[1]])

# Serialize / deserialize n×n matrices (column-major, R default)
mat_to_str <- function(m) paste(as.vector(m), collapse = ";")
str_to_mat <- function(s, n) matrix(str_to_vec(s), nrow = as.integer(n))

# Reconstruct a spline builder closure from serialized knot strings
reconstruct_spline_builder <- function(knots_str, bk_str) {
  kn <- str_to_vec(knots_str)
  bk <- str_to_vec(bk_str)
  function(t) splines::ns(t, knots = kn, Boundary.knots = bk)
}

# Reconstruct a minimal spline fit_obj compatible with delta_band_spline()
spline_fit_from_csv <- function(sp_row, vc_row) {
  n_p     <- as.integer(vc_row$n_params)
  vcov_m  <- str_to_mat(vc_row$vcov, n_p)
  builder <- reconstruct_spline_builder(sp_row$knots, sp_row$boundary_knots)
  list(
    fit            = list(var = vcov_m),
    beta_treat     = as.numeric(sp_row$beta_treat),
    beta_spline    = str_to_vec(sp_row$beta_spline),
    spline_builder = builder,
    n_knots        = as.integer(sp_row$n_knots),
    aic            = as.numeric(sp_row$AIC)
  )
}

# Reconstruct a minimal linear coxph fit_obj compatible with delta_band_linear()
linear_fit_from_csv <- function(coef_row, vc_row) {
  n_p    <- as.integer(vc_row$n_params)
  vcov_m <- str_to_mat(vc_row$vcov, n_p)
  list(
    fit       = list(var = vcov_m),
    beta0     = as.numeric(coef_row$beta0),
    beta1     = as.numeric(coef_row$beta1),
    transform = as.character(coef_row$Model),
    aic       = as.numeric(coef_row$AIC)
  )
}

# Reconstruct the full nested all_fits list from three CSV files.
#   all_coefs:     data.frame from All_Coefficients.csv
#   spline_params: data.frame from All_Spline_Params.csv
#   vcov_df:       data.frame from All_Vcov.csv
rebuild_all_fits_from_csv <- function(all_coefs, spline_params, vcov_df) {
  SIMPLE_MODELS <- c("ph", "t", "sqrt", "inv", "log")
  SPLINE_KEYS   <- paste0("k", 1:5)
  analyses      <- unique(all_coefs$Analysis)
  all_fits      <- list()

  for (aname in analyses) {
    fits_this <- list()
    sub_coef  <- all_coefs[all_coefs$Analysis == aname, ]
    sub_vcov  <- vcov_df[vcov_df$Analysis == aname, ]

    # 4-parameter model
    r4c <- sub_coef[sub_coef$Model == "4par", ]
    r4v <- sub_vcov[sub_vcov$Model == "4par", ]
    if (nrow(r4c) > 0 && nrow(r4v) > 0 &&
        !is.na(r4v$par_raw[1]) && nchar(trimws(r4v$par_raw[1])) > 0) {
      fits_this[["par4"]] <- list(
        par_raw      = str_to_vec(r4v$par_raw[1]),
        cluster_vcov = str_to_mat(r4v$vcov[1], r4v$n_params[1]),
        a = r4c$a[1], b = r4c$b[1], c = r4c$c[1], d = r4c$d[1],
        aic = r4c$AIC[1]
      )
    }

    # Linear coxph models
    cox_fits <- list()
    for (mname in SIMPLE_MODELS) {
      rc <- sub_coef[sub_coef$Model == mname, ]
      rv <- sub_vcov[sub_vcov$Model == mname, ]
      if (nrow(rc) > 0 && nrow(rv) > 0)
        cox_fits[[mname]] <- linear_fit_from_csv(rc[1, ], rv[1, ])
    }
    fits_this[["cox"]] <- cox_fits

    # Spline models
    sub_spl  <- spline_params[spline_params$Analysis == aname, ]
    spl_fits <- list()
    for (k in SPLINE_KEYS) {
      mname_full <- paste0("spline_", k)
      sr <- sub_spl[sub_spl$Model == mname_full, ]
      rv <- sub_vcov[sub_vcov$Model == mname_full, ]
      if (nrow(sr) > 0 && nrow(rv) > 0)
        spl_fits[[k]] <- spline_fit_from_csv(sr[1, ], rv[1, ])
    }
    fits_this[["splines"]] <- spl_fits

    all_fits[[aname]] <- fits_this
  }
  all_fits
}

# Rebuild the nested ci_list from All_DeltaCI.csv
ci_list_from_csv <- function(ci_csv_path) {
  ci_df   <- read.csv(ci_csv_path, stringsAsFactors = FALSE)
  ci_list <- list()
  for (aname in unique(ci_df$Analysis)) {
    ci_list[[aname]] <- list()
    sub <- ci_df[ci_df$Analysis == aname, ]
    for (mname in unique(sub$Model))
      ci_list[[aname]][[mname]] <-
        sub[sub$Model == mname, c("t", "ve", "lower", "upper", "se_g")]
  }
  ci_list
}

cat("Vivli_01_MasterFunctions.R loaded\n")
