
### Functions4ParG1.R with stratification support ###

# 4-parameter function g(t) = a * exp(-b * t^c) + d
gfun <- function(t, a, b, c, d) {
  ifelse(is.na(t), 0, (a * exp(-b * t^c) + d) * (t > 0))
}

# Dictionary for stratified likelihood (partial likelihood, non-robust)
dicp.dose.stratified <- function(data, doseX = NULL, strata) {
  data[[strata]] <- factor(data[[strata]])
  strata_levels <- levels(data[[strata]])
  dic.all <- list()

  for (s in strata_levels) {
    data_s <- data[data[[strata]] == s, ]

    sort.t <- sort(unique(data_s$endT[data_s$event == 1]))
    treat <- data_s$treat

    if (!is.null(doseX) && length(doseX) > 0) {
      Dmatrix <- as.matrix(data_s[, doseX, drop = FALSE])
    } else {
      Dmatrix <- matrix(0, nrow = nrow(data_s), ncol = 1)
    }

    dic.list <- vector("list", length(sort.t))

    for (i in seq_along(sort.t)) {
      f.sub <- which((data_s$endT == sort.t[i]) & (data_s$event == 1))
      Rset <- which((data_s$startT < sort.t[i]) & (data_s$endT >= sort.t[i]))

      dis.matrix <- apply(Dmatrix, 2, function(w) (sort.t[i] - w) * ((sort.t[i] - w) > 0) * (treat == 1))

      dic.list[[i]] <- list(
        f.sub = f.sub,
        Rset = Rset,
        dis.matrix = dis.matrix
      )
    }

    dic.all[[s]] <- dic.list
  }

  return(dic.all)
}

# Robust risk set list by strata
dicp.dose.robust.stratified <- function(data, doseX = NULL, strata) {
  data[[strata]] <- factor(data[[strata]])
  strata_levels <- levels(data[[strata]])
  dic.robust.all <- list()

  for (s in strata_levels) {
    data_s <- data[data[[strata]] == s, ]
    tt <- data_s$endT
    treat <- data_s$treat

    if (!is.null(doseX) && length(doseX) > 0) {
      Dmatrix <- as.matrix(data_s[, doseX, drop = FALSE])
    } else {
      Dmatrix <- matrix(0, nrow = nrow(data_s), ncol = 1)
    }

    dic.robust.list <- vector("list", length(tt))

    for (i in seq_along(tt)) {
      f.sub <- i
      Rset <- which((data_s$startT < tt[i]) & (data_s$endT >= tt[i]))
      Rofset <- which((tt > data_s$startT[i]) & (tt <= data_s$endT[i]) & (data_s$event == 1))

      dis.matrix <- apply(Dmatrix, 2, function(w) (tt[i] - w) * ((tt[i] - w) > 0) * (treat == 1))

      dic.robust.list[[i]] <- list(
        f.sub = f.sub,
        Rset = Rset,
        Rofset = Rofset,
        dis.matrix = dis.matrix
      )
    }

    dic.robust.all[[s]] <- dic.robust.list
  }

  return(dic.robust.all)
}

# Log-likelihood for stratified model
likpd.dose <- function(parvec, fX = NULL, data, diclst, fun = gfun) {
  a.iter <- parvec[1]
  b.iter <- exp(parvec[2])
  c.iter <- exp(parvec[3])
  d.iter <- parvec[4]

  if (!is.null(fX) && length(fX) > 0) {
    X0 <- data[, fX, drop = FALSE]
    for (j in seq_along(fX)) {
      if (is.factor(X0[[j]])) {
        dX <- data.frame(X0[[j]])
        repX <- model.matrix(~ X0[[j]], dX)[, -1, drop = FALSE]
        X0 <- cbind(X0[, -j, drop = FALSE], repX)
      }
    }
    X0 <- as.matrix(X0)
    beta.iter <- parvec[-(1:4)]
  } else {
    X0 <- NULL
    beta.iter <- NULL
  }

  lik <- 0
  strata_names <- names(diclst)
  if (is.null(strata_names)) strata_names <- "1"

  for (s in strata_names) {
    dic_s <- diclst[[s]]
    data_s <- data[data$CENTER == s, ]  # assumes stratification by CENTER

    for (i in seq_along(dic_s)) {
      Rset <- dic_s[[i]]$Rset
      f.sub <- dic_s[[i]]$f.sub

      if (length(Rset) == 0 || length(f.sub) == 0) next

      gt <- apply(dic_s[[i]]$dis.matrix, 2, fun, a = a.iter, b = b.iter, c = c.iter, d = d.iter)
      Gt <- rowSums(gt)

      if (!is.null(X0)) {
        EX <- as.vector(as.matrix(data_s[, fX]) %*% beta.iter)
      } else {
        EX <- rep(0, nrow(data_s))
      }

      A <- sum(EX[f.sub] + Gt[f.sub])
      B <- sum(exp(EX[Rset] + Gt[Rset]))
      if (B <= 0 || is.nan(B)) B <- 1e-12

      lik <- lik + A - length(f.sub) * log(B)
    }
  }

  return(as.numeric(-lik))
}



# Gradient of log-likelihood with stratification
gr.pd.robust <- function(parvec, fX = NULL, data, diclst, fun = gfun) {
  a.iter <- parvec[1]
  b.iter <- exp(parvec[2])
  c.iter <- exp(parvec[3])
  d.iter <- parvec[4]

  if (!is.null(fX) && length(fX) > 0) {
    X0 <- data[, fX, drop = FALSE]
    for (j in seq_along(fX)) {
      if (is.factor(X0[[j]])) {
        dX <- data.frame(X0[[j]])
        repX <- model.matrix(~ X0[[j]], dX)[, -1, drop = FALSE]
        X0 <- cbind(X0[, -j, drop = FALSE], repX)
      }
    }
    X0 <- as.matrix(X0)
    beta.iter <- parvec[-(1:4)]
  } else {
    X0 <- NULL
    beta.iter <- NULL
  }

  npar <- length(parvec)
  U_all <- matrix(0, nrow = 0, ncol = npar)

  strata_names <- names(diclst)
  if (is.null(strata_names)) strata_names <- "1"

  for (s in strata_names) {
    dic_s <- diclst[[s]]
    data_s <- data[data$CENTER == s, ]
    ns <- nrow(data_s)

    U <- matrix(0, nrow = length(dic_s), ncol = npar)
    Gt <- matrix(0, nrow = length(dic_s), ncol = ns)

    for (i in seq_along(dic_s)) {
      f.sub <- dic_s[[i]]$f.sub
      Rset <- dic_s[[i]]$Rset

      gt <- apply(dic_s[[i]]$dis.matrix, 2, fun, a = a.iter, b = b.iter, c = c.iter, d = d.iter)
      Gt[i, ] <- rowSums(gt)

      if (!is.null(X0)) {
        EX <- as.vector(X0 %*% beta.iter)
      } else {
        EX <- rep(0, ns)
      }

      S0 <- sum(exp(EX[Rset] + Gt[i, Rset]))

      dGda <- rowSums(apply(dic_s[[i]]$dis.matrix, 2,
        function(w) ifelse(is.na(w), 0, exp(-b.iter * w^c.iter) * (w > 0))))
      dGdb <- rowSums(apply(dic_s[[i]]$dis.matrix, 2,
        function(w) ifelse(is.na(w), 0, -w^c.iter * a.iter * exp(-b.iter * w^c.iter) * b.iter)))
      dGdc <- rowSums(apply(dic_s[[i]]$dis.matrix, 2,
        function(w) ifelse(!is.na(w) & (w > 0), -a.iter * exp(-b.iter * w^c.iter) * b.iter * w^c.iter * log(w) * c.iter, 0)))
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

      if (!is.null(X0)) {
        X <- X0
        part1 <- X[f.sub, ]
        part2 <- colSums(exp(EX[Rset] + Gt[i, Rset]) * X[Rset, , drop = FALSE])
        U[i, 5:npar] <- part1 - part2 / S0
      }
    }

    U_all <- rbind(U_all, U)
  }

  return(U_all)
}

# Robust sandwich variance estimator with stratification
Robust.error <- function(coefficients, Hess, clusterID = NULL, data, fX = NULL, doseX = NULL, fun = gfun, strata = "CENTER") {
  dic.pd.plus <- dicp.dose.robust.stratified(data = data, doseX = doseX, strata = strata)
  U <- gr.pd.robust(coefficients, fX = fX, data = data, diclst = dic.pd.plus, fun = fun)

  if (is.null(clusterID)) {
    clusterID <- unique(data$id)
  } else {
    clusterID <- unique(clusterID)
  }

  clusterM <- matrix(0, ncol = length(coefficients), nrow = length(coefficients))

  for (i in clusterID) {
    pos <- which(data$id == i & data$event == 1)
    if (length(pos) == 1) {
      clusterM <- clusterM + (U[pos, ] %*% t(U[pos, ]))
    } else if (length(pos) > 1) {
      Ui <- colSums(U[pos, , drop = FALSE])
      clusterM <- clusterM + (Ui %*% t(Ui))
    }
  }

  clusterH <- solve(Hess) %*% clusterM %*% solve(Hess)
  score <- colSums(U[data$event == 1, , drop = FALSE])

  return(list(Score = score, ClusterH = clusterH))
}
