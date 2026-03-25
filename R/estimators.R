## ============================================================
## Paper 2 Simulation — R/estimators.R
## SA-TMLE (SW-CRT, continuous Y) and AIPW (i.i.d.)
##
## TMLE uses LINEAR fluctuation for continuous Y:
##   eps = argmin_eps E[(Y - QY - eps*H)^2]
##       = Cov(Y-QY, H) / Var(H)   (OLS on residual)
## This is the correct targeting step for unbounded continuous outcomes.
## ============================================================

# ---- Utilities ----

clev_H <- function(A, gA) {
  # H(A, gA) = A/gA - (1-A)/(1-gA);  gA = P(A=1|t)
  A / pmax(gA, 1e-9) - (1 - A) / pmax(1 - gA, 1e-9)
}

cr_var <- function(ej) {
  J <- length(ej)
  sum((ej - mean(ej))^2) / (J * (J - 1))
}


# ============================================================
# SA-TMLE for SW-CRT  (linear fluctuation, continuous Y)
# ============================================================

#' SA-TMLE for stepped-wedge CRT
#'
#' gA is KNOWN (design-based plug-in).
#' Stage 1: linear fluctuation of QY toward Y among complete cases.
#' Stage 2: linear fluctuation of Qint toward QY_star, arm by arm.
#' Cluster-level EIC = mean (not sum) over observations in cluster.
#' V_sand = (1/J(J-1)) * sum_j (e_j - e_bar)^2.
#'
#' @param dat SW-CRT dataset from generate_swcrt()
#' @param V   CV folds (default 10)
#' @return list with psi_hat, V_sand, EIC_j
sa_tmle_swcrt <- function(dat, V = 10) {

  J   <- attr(dat, "J")
  TT  <- attr(dat, "TT")
  N   <- nrow(dat)
  cls <- sort(unique(dat$cluster_id))
  V   <- min(V, J)

  # Deterministic fold assignment per (J, V)
  set.seed(as.integer(J * 1000 + V))
  fa       <- rep_len(seq_len(V), J)[sample(J)]
  cf       <- setNames(fa, as.character(cls))
  dat$fold <- cf[as.character(dat$cluster_id)]

  QY_hat   <- rep(NA_real_, N)
  gD_hat   <- rep(0.5,      N)   # default
  Qi1_hat  <- rep(NA_real_, N)
  Qi0_hat  <- rep(NA_real_, N)

  for (v in seq_len(V)) {
    vi    <- which(dat$fold == v)
    tr    <- dat[dat$fold != v, ]
    tr_cc <- tr[tr$Delta == 1L & !is.na(tr$Y_obs), ]
    vd    <- dat[vi, ]
    if (nrow(tr_cc) < 10L) next

    # Nuisance: censoring propensity
    fit_gD <- tryCatch(
      glm(Delta ~ S + A + W3 + late1 + late2,
          family = binomial, data = tr),
      error = function(e) NULL)
    if (!is.null(fit_gD))
      gD_hat[vi] <- pmax(0.025, pmin(0.975,
        predict(fit_gD, vd, type = "response")))

    # Nuisance: outcome regression on complete cases
    fit_QY <- tryCatch(
      lm(Y_obs ~ A * S + W1 + W2 + W3 + factor(time), data = tr_cc),
      error = function(e) NULL)
    if (is.null(fit_QY)) next
    QY_hat[vi] <- predict(fit_QY, newdata = vd)

    # Second-stage integration regression (marginalise over S)
    QY_tr <- predict(fit_QY, newdata = tr)
    fit_Qi <- tryCatch(
      lm(QY_tr ~ A + W1 + W2 + W3 + factor(time), data = tr),
      error = function(e) NULL)
    if (is.null(fit_Qi)) next

    nd1 <- nd0 <- vd; nd1$A <- 1L; nd0$A <- 0L
    Qi1_hat[vi] <- predict(fit_Qi, newdata = nd1)
    Qi0_hat[vi] <- predict(fit_Qi, newdata = nd0)
  }

  # Fallback for any NA from failed folds
  ybar <- mean(dat$Y_obs, na.rm = TRUE)
  QY_hat[is.na(QY_hat)]  <- ybar
  Qi1_hat[is.na(Qi1_hat)] <- ybar
  Qi0_hat[is.na(Qi0_hat)] <- ybar

  # gA = P(A=1|t) — design-known plug-in
  gA_vec <- pmax(0.025, pmin(0.975, dat$gA_true))

  # ---- Stage 1: linear fluctuation of QY ----
  # eps1 = OLS of (Y - QY) on H_Y among complete cases
  # H_Y = H(A, gA) * Delta / gD
  H_Y   <- clev_H(dat$A, gA_vec) * dat$Delta / gD_hat
  H_Y[!is.finite(H_Y)] <- 0
  cc    <- dat$Delta == 1L & !is.na(dat$Y_obs)
  resid <- dat$Y_obs[cc] - QY_hat[cc]
  h_cc  <- H_Y[cc]
  denom <- sum(h_cc^2, na.rm = TRUE)
  eps1  <- if (denom > 1e-12) sum(h_cc * resid, na.rm = TRUE) / denom else 0
  if (!is.finite(eps1)) eps1 <- 0
  QY_star <- QY_hat + eps1 * H_Y

  # ---- Stage 2: arm-specific linear fluctuation of Qint ----
  # eps2_a = OLS of (QY_star - Qi_a) on H_S among arm-a obs
  # H_S(a, gA) = 1/gA for a=1, -1/(1-gA) for a=0
  QY_star_1 <- QY_star_0 <- rep(NA_real_, N)
  for (a in 0:1) {
    ma   <- dat$A == a
    Qi_a <- if (a == 1L) Qi1_hat else Qi0_hat
    gA_a <- if (a == 1L) gA_vec else (1 - gA_vec)
    H_S  <- 1 / pmax(gA_a, 1e-9) * ifelse(a == 1L, 1, -1)
    H_S[!is.finite(H_S)] <- 0
    res_a <- QY_star[ma] - Qi_a[ma]
    h_a   <- H_S[ma]
    den_a <- sum(h_a^2, na.rm = TRUE)
    eps_a <- if (den_a > 1e-12) sum(h_a * res_a, na.rm = TRUE) / den_a else 0
    if (!is.finite(eps_a)) eps_a <- 0
    targeted <- Qi_a + eps_a * H_S
    if (a == 1L) QY_star_1 <- targeted else QY_star_0 <- targeted
  }

  psi_hat <- mean(QY_star_1 - QY_star_0, na.rm = TRUE)

  # ---- Cluster-level EIC (mean over observations in cluster) ----
  Y_fill  <- ifelse(is.na(dat$Y_obs), 0, dat$Y_obs)
  Qi_obs  <- ifelse(dat$A == 1L, QY_star_1, QY_star_0)
  H_S_all <- clev_H(dat$A, gA_vec)
  H_S_all[!is.finite(H_S_all)] <- 0
  H_Y_eic <- H_Y   # already computed above
  H_Y_eic[!is.finite(H_Y_eic)] <- 0

  D_Y  <- H_Y_eic * (Y_fill - QY_star)
  D_S  <- H_S_all * (QY_star - Qi_obs)
  D_W  <- QY_star_1 - QY_star_0 - psi_hat

  EIC_i <- D_Y + D_S + D_W
  EIC_i[!is.finite(EIC_i)] <- 0

  # Mean per cluster (not sum)
  EIC_j <- as.numeric(tapply(EIC_i, dat$cluster_id, mean))
  V_sand <- cr_var(EIC_j)

  list(psi_hat = psi_hat, V_sand = V_sand, EIC_j = EIC_j)
}


# ============================================================
# AIPW for i.i.d. data (no cross-fitting, V=1)
# ============================================================

#' Non-cross-fitted AIPW for i.i.d. data
aipw_iid <- function(dat) {
  n <- nrow(dat)

  fit_Q  <- lm(Y ~ A * W, data = dat)
  fit_gA <- glm(A ~ W + I(W^2), family = binomial, data = dat)
  gA_hat <- pmax(0.025, pmin(0.975,
    predict(fit_gA, type = "response")))

  nd1 <- nd0 <- dat; nd1$A <- 1; nd0$A <- 0
  Q1  <- predict(fit_Q, nd1)
  Q0  <- predict(fit_Q, nd0)
  psi_hat <- mean(Q1 - Q0)

  H_i   <- clev_H(dat$A, gA_hat)
  Q_obs <- ifelse(dat$A == 1L, Q1, Q0)
  EIC_i <- H_i * (dat$Y - Q_obs) + (Q1 - Q0 - psi_hat)
  EIC_i[!is.finite(EIC_i)] <- 0

  V_sand <- sum((EIC_i - mean(EIC_i))^2) / (n * (n - 1))

  list(psi_hat = psi_hat, V_sand = V_sand, EIC_i = EIC_i)
}
