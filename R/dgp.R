## ============================================================
## Paper 2 Simulation — R/dgp.R
## Two Data-Generating Processes
## ============================================================
##
## Primary: SA-TMLE in SW-CRT (from Li 2026a, Section 6.1)
##   J clusters, T=7 steps, n_j=40 per cluster-step
##   Secular trend: 0.5*sin(pi*(t-1)/(T-1)) + 0.3*((t-1)/(T-1))^2
##   Administrative + stochastic censoring (~28%), Psi*=0.12
##   ICC tunable via sigma2_b
##
## Secondary: AIPW in i.i.d. observational (strong-decay regime)
##   W ~ N(0,1); A ~ Bern(expit(0.3W))
##   Y = 0.5 + 0.4A + 0.3W + 0.15AW + eps, eps ~ N(0,0.25)
##   Psi* = 0.4
## ============================================================

#' Secular time trend (matches Paper 1, Section 5.1)
#' lambda(t) = 0.5*sin(pi*(t-1)/(T-1)) + 0.3*((t-1)/(T-1))^2
secular <- function(t, TT = 7) {
  0.5 * sin(pi * (t - 1) / (TT - 1)) + 0.3 * ((t - 1) / (TT - 1))^2
}

#' Generate one SW-CRT dataset (Paper 2 primary simulation)
#'
#' DGP exactly matches Li (2026a), Section 5.1:
#'   S = 0.8A + 0.4W1 - 0.3W2 + 0.5lam + 0.6b_j + eps_S
#'   Y = Psi0*A + 0.5S + 0.4W1 - 0.2W2 + 0.6W3 + 0.8lam + b_j + eps_Y
#'   logit P(Delta=1) = 3 - 2.5*late1 - 0.8*late2 + 0.4S + 0.3A - 0.2W3
#'   Delta = Delta_stoch * Delta_admin
#'   Delta_admin = 1(t <= tau_j + tlag + t_grace)
#'
#' True ATE: Psi* = Psi0 + 0.5*0.8 = -0.28 + 0.40 = 0.12
#'   (surrogate bridge: E[S|A=1] - E[S|A=0] = 0.8 at each t)
#'
#' @param J        Number of clusters
#' @param TT       Number of time steps (default 7)
#' @param m        Individuals per cluster-step (default 40)
#' @param Psi0     Direct treatment effect (default -0.28)
#' @param sigma2_b Cluster RE variance (ICC = sigma2_b/(sigma2_b+sigma2_eps))
#' @param sigma2_eps Individual noise variance (default 0.64)
#' @param tlag     Outcome observation delay (default 2)
#' @param t_grace  Administrative grace period (default 1)
#' @param seed     RNG seed
#' @return data.frame with attributes psi_star, J, m, TT, censoring_rate, ICC
generate_swcrt <- function(J = 30, TT = 7, m = 40,
                           Psi0 = -0.28,
                           sigma2_b = 0.034, sigma2_eps = 0.64,
                           tlag = 2L, t_grace = 1L,
                           seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  psi_star <- Psi0 + 0.5 * 0.8  # = 0.12 at defaults

  # Cluster random effects
  b <- rnorm(J, 0, sqrt(sigma2_b))

  # Crossover times: each cluster crosses over at a uniformly random step in 2:TT
  tau <- sample(2L:TT, J, replace = TRUE)

  # Pre-compute secular trend
  lam <- secular(1:TT, TT)

  rows <- vector("list", J * TT * m)
  idx  <- 1L
  for (j in seq_len(J)) {
    for (tt in seq_len(TT)) {
      A_jt <- as.integer(tt >= tau[j])

      # Late-step censoring indicators
      late1 <- as.integer(tt >= TT - 1L)
      late2 <- as.integer(tt == TT)

      # Known treatment propensity: g_A(1|t) = (t-1)/(T-1)
      # This is P(A=1) — NOT conditional on observed A
      gA_true <- (tt - 1L) / (TT - 1L)

      # Administrative censoring: Delta_admin = 1 iff t <= tau_j + tlag + t_grace
      delta_admin <- as.integer(tt <= tau[j] + tlag + t_grace)

      W1 <- rnorm(m)
      W2 <- rbinom(m, 1, 0.4)
      W3 <- runif(m)

      # Surrogate (matches Paper 1 exactly)
      eps_S <- rnorm(m, 0, sqrt(0.25))
      S <- 0.8 * A_jt + 0.4 * W1 - 0.3 * W2 +
           0.5 * lam[tt] + 0.6 * b[j] + eps_S

      # Stochastic censoring
      lp_delta <- 3.0 - 2.5 * late1 - 0.8 * late2 +
                  0.4 * S + 0.3 * A_jt - 0.2 * W3
      gDelta    <- plogis(lp_delta)
      delta_stoch <- rbinom(m, 1, gDelta)

      # Combined censoring
      Delta <- delta_admin * delta_stoch

      # Outcome (matches Paper 1 exactly, no A*W1 interaction)
      eps_Y  <- rnorm(m, 0, sqrt(sigma2_eps))
      Y_full <- Psi0 * A_jt + 0.5 * S + 0.4 * W1 - 0.2 * W2 +
                0.6 * W3 + 0.8 * lam[tt] + b[j] + eps_Y
      Y_obs  <- ifelse(Delta == 1L, Y_full, NA_real_)

      for (i in seq_len(m)) {
        rows[[idx]] <- data.frame(
          cluster_id = j, time = tt, ind = i,
          W1 = W1[i], W2 = W2[i], W3 = W3[i],
          A = A_jt, S = S[i], Delta = Delta[i],
          Y_obs = Y_obs[i],
          gA_true = gA_true,    # P(A=1|t) — same for all obs at time t
          gDelta_true = gDelta[i],
          tau = tau[j], lam = lam[tt],
          late1 = late1, late2 = late2
        )
        idx <- idx + 1L
      }
    }
  }

  dat <- do.call(rbind, rows)
  attr(dat, "psi_star")       <- psi_star
  attr(dat, "J")              <- J
  attr(dat, "m")              <- m
  attr(dat, "TT")             <- TT
  attr(dat, "censoring_rate") <- 1 - mean(dat$Delta)
  attr(dat, "ICC")            <- sigma2_b / (sigma2_b + sigma2_eps)
  dat
}


#' Generate one i.i.d. observational dataset (Paper 2 secondary simulation)
#'
#' @param n    Sample size
#' @param seed RNG seed
#' @return data.frame with psi_star attribute
generate_iid <- function(n = 1000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  W   <- rnorm(n)
  gA  <- plogis(0.3 * W)
  A   <- rbinom(n, 1, gA)
  eps <- rnorm(n, 0, sqrt(0.25))
  Y   <- 0.5 + 0.4 * A + 0.3 * W + 0.15 * A * W + eps
  dat <- data.frame(W = W, A = A, Y = Y, gA_true = gA)
  attr(dat, "psi_star") <- 0.4
  attr(dat, "n")        <- n
  dat
}
