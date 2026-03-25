## ============================================================
## Paper 2 Simulation — R/variance.R
## Five variance/CI methods:
##   i.   Cluster sandwich Wald (t_{J-1})
##   ii.  Cluster jackknife Wald (t_{J-1})
##   iii. Cluster bootstrap Wald (t_{J-1}, B resamples)
##   iv.  BCa bootstrap (acceleration from jackknife influence)
##   v.   HC-corrected sandwich (= jackknife numerically)
## ============================================================


# ---- Cluster jackknife ----

#' Leave-one-cluster-out jackknife for SW-CRT
jackknife_swcrt <- function(dat, V = 5) {
  J   <- attr(dat, "J")
  TT  <- attr(dat, "TT")
  m   <- attr(dat, "m")
  cls <- sort(unique(dat$cluster_id))

  psi_loo <- vapply(seq_len(J), function(j) {
    d_j <- dat[dat$cluster_id != cls[j], , drop = FALSE]
    # Re-index clusters contiguously so sa_tmle_swcrt works correctly
    old_ids      <- sort(unique(d_j$cluster_id))
    id_map       <- setNames(seq_along(old_ids), as.character(old_ids))
    d_j$cluster_id <- id_map[as.character(d_j$cluster_id)]
    J_m <- length(old_ids)
    attr(d_j, "J")        <- J_m
    attr(d_j, "m")        <- m
    attr(d_j, "TT")       <- TT
    attr(d_j, "psi_star") <- attr(dat, "psi_star")
    tryCatch({
      r <- sa_tmle_swcrt(d_j, V = min(V, J_m))
      r$psi_hat
    }, error = function(e) NA_real_)
  }, numeric(1))

  ok   <- is.finite(psi_loo)
  J_ok <- sum(ok)
  pl   <- psi_loo[ok]
  V_JK <- (J_ok - 1L) / J_ok * sum((pl - mean(pl))^2)
  list(V_JK = V_JK, psi_loo = psi_loo, n_valid = J_ok)
}


#' Leave-one-out jackknife for i.i.d. AIPW
jackknife_iid <- function(dat) {
  n   <- nrow(dat)
  ps  <- attr(dat, "psi_star")

  psi_loo <- vapply(seq_len(n), function(i) {
    d_i <- dat[-i, , drop = FALSE]
    attr(d_i, "psi_star") <- ps
    attr(d_i, "n")        <- n - 1L
    tryCatch(aipw_iid(d_i)$psi_hat, error = function(e) NA_real_)
  }, numeric(1))

  ok   <- is.finite(psi_loo)
  n_ok <- sum(ok)
  pl   <- psi_loo[ok]
  V_JK <- (n_ok - 1L) / n_ok * sum((pl - mean(pl))^2)
  list(V_JK = V_JK, psi_loo = psi_loo, n_valid = n_ok)
}


# ---- Cluster bootstrap ----

#' Pairs cluster bootstrap for SW-CRT
#'
#' Uses t_{J-1} critical values for Wald CI (consistent with sandwich and JK).
#' BCa uses jackknife acceleration from EIC_j.
#'
#' @param dat      SW-CRT data
#' @param fit_orig Original sa_tmle_swcrt() result (for EIC_j and psi_hat)
#' @param B        Number of bootstrap resamples
#' @param V        CV folds inside each bootstrap resample
bootstrap_swcrt <- function(dat, fit_orig, B = 200, V = 5) {
  J    <- attr(dat, "J")
  m    <- attr(dat, "m")
  TT   <- attr(dat, "TT")
  ps   <- attr(dat, "psi_star")
  cls  <- sort(unique(dat$cluster_id))
  ph   <- fit_orig$psi_hat

  psi_boot <- vapply(seq_len(B), function(bb) {
    idx    <- sample(J, J, replace = TRUE)
    dlist  <- lapply(seq_along(idx), function(k) {
      d_k <- dat[dat$cluster_id == cls[idx[k]], , drop = FALSE]
      d_k$cluster_id <- k
      d_k
    })
    d_boot <- do.call(rbind, dlist)
    attr(d_boot, "J")        <- J
    attr(d_boot, "m")        <- m
    attr(d_boot, "TT")       <- TT
    attr(d_boot, "psi_star") <- ps
    tryCatch(
      sa_tmle_swcrt(d_boot, V = min(V, J))$psi_hat,
      error = function(e) NA_real_)
  }, numeric(1))

  ok <- is.finite(psi_boot)
  pb <- psi_boot[ok]
  B_ok <- length(pb)

  # Bootstrap variance
  V_boot <- var(pb)

  # Bootstrap Wald CI: use t_{J-1} (consistent with sandwich/jackknife)
  t_cr   <- qt(0.975, df = J - 1L)
  ci_boot_wald <- ph + c(-1, 1) * t_cr * sqrt(V_boot)

  # BCa: acceleration from jackknife influence values (EIC_j)
  # a_hat = sum(L_j^3) / (6 * (sum(L_j^2))^(3/2))
  # where L_j = (J-1) * (psi_bar_loo - psi_hat) approx -(J-1)/J * EIC_j
  EIC_j <- fit_orig$EIC_j
  # Use the LOO influence approximation: L_j = -(J-1) * EIC_j / J
  L     <- -(J - 1L) * (EIC_j - mean(EIC_j))
  denom <- (sum(L^2))^(3/2)
  a_hat <- if (denom > 1e-12) sum(L^3) / (6 * denom) else 0

  alpha  <- 0.05
  z0     <- if (B_ok > 0) qnorm(mean(pb < ph)) else 0
  if (!is.finite(z0)) z0 <- 0
  if (!is.finite(a_hat)) a_hat <- 0

  make_alpha <- function(z_q) {
    pnorm(z0 + (z0 + z_q) / (1 - a_hat * (z0 + z_q)))
  }
  a1    <- make_alpha(qnorm(alpha / 2))
  a2    <- make_alpha(qnorm(1 - alpha / 2))
  a1    <- pmax(0.001, pmin(0.499, a1))
  a2    <- pmax(0.501, pmin(0.999, a2))
  ci_bca <- if (B_ok >= 10)
    as.numeric(quantile(pb, probs = c(a1, a2), na.rm = TRUE))
  else c(NA_real_, NA_real_)

  list(V_boot = V_boot, psi_boot = psi_boot,
       ci_boot = ci_boot_wald, ci_bca = ci_bca)
}


# ---- Full inference for one SW-CRT replicate ----

#' All five inference methods for one SW-CRT replicate
inference_swcrt <- function(dat, do_jk = TRUE, do_boot = FALSE, B = 200) {
  J    <- attr(dat, "J")
  psi0 <- attr(dat, "psi_star")
  t_cr <- qt(0.975, df = J - 1L)

  # Point estimate + sandwich
  res  <- sa_tmle_swcrt(dat, V = 10)
  ph   <- res$psi_hat
  vs   <- res$V_sand
  ci_s <- ph + c(-1, 1) * t_cr * sqrt(vs)

  out <- list(
    psi_hat    = ph,
    bias       = ph - psi0,
    V_sand     = vs,
    cover_sand = (psi0 >= ci_s[1]) & (psi0 <= ci_s[2]),
    width_sand = diff(ci_s)
  )

  if (do_jk) {
    jk   <- jackknife_swcrt(dat, V = 5)
    vj   <- jk$V_JK
    ci_j <- ph + c(-1, 1) * t_cr * sqrt(vj)
    out$V_JK      <- vj
    out$cover_JK  <- (psi0 >= ci_j[1]) & (psi0 <= ci_j[2])
    out$width_JK  <- diff(ci_j)
    out$rho       <- vj / vs
  }

  if (do_boot && B > 0) {
    bt     <- bootstrap_swcrt(dat, res, B = B, V = 5)
    ci_bw  <- bt$ci_boot
    ci_bca <- bt$ci_bca
    out$V_boot     <- bt$V_boot
    out$cover_boot <- !anyNA(ci_bw)  && (psi0 >= ci_bw[1])  & (psi0 <= ci_bw[2])
    out$cover_bca  <- !anyNA(ci_bca) && (psi0 >= ci_bca[1]) & (psi0 <= ci_bca[2])
    out$width_boot <- diff(ci_bw)
    out$width_bca  <- if (!anyNA(ci_bca)) diff(ci_bca) else NA_real_
  }
  out
}


# ---- i.i.d. AIPW inference ----

#' Inference for one i.i.d. AIPW replicate (z critical values)
inference_iid <- function(dat, do_jk = TRUE) {
  n    <- attr(dat, "n")
  psi0 <- attr(dat, "psi_star")
  z_cr <- qnorm(0.975)

  res  <- aipw_iid(dat)
  ph   <- res$psi_hat
  vs   <- res$V_sand
  ci_s <- ph + c(-1, 1) * z_cr * sqrt(vs)

  out <- list(
    psi_hat    = ph,
    bias       = ph - psi0,
    V_sand     = vs,
    cover_sand = (psi0 >= ci_s[1]) & (psi0 <= ci_s[2]),
    width_sand = diff(ci_s)
  )

  if (do_jk) {
    jk   <- jackknife_iid(dat)
    vj   <- jk$V_JK
    ci_j <- ph + c(-1, 1) * z_cr * sqrt(vj)
    out$V_JK     <- vj
    out$cover_JK <- (psi0 >= ci_j[1]) & (psi0 <= ci_j[2])
    out$width_JK <- diff(ci_j)
    out$rho      <- vj / vs
  }
  out
}


# ---- Summarizer ----

summarize_results <- function(rl) {
  R  <- length(rl)
  ph <- sapply(rl, `[[`, "psi_hat")
  bi <- sapply(rl, `[[`, "bias")
  cs <- sapply(rl, `[[`, "cover_sand")
  ws <- sapply(rl, `[[`, "width_sand")

  out <- data.frame(R = R, Bias = mean(bi, na.rm = TRUE),
                    MCSD = sd(ph, na.rm = TRUE),
                    CP_sand = mean(cs, na.rm = TRUE),
                    Width_sand = mean(ws, na.rm = TRUE))

  has_jk <- sapply(rl, function(x) !is.null(x$V_JK))
  if (any(has_jk)) {
    jl         <- rl[has_jk]
    out$R_JK   <- sum(has_jk)
    out$CP_JK  <- mean(sapply(jl, `[[`, "cover_JK"), na.rm = TRUE)
    out$Width_JK <- mean(sapply(jl, `[[`, "width_JK"), na.rm = TRUE)
    out$rho    <- mean(sapply(jl, `[[`, "rho"), na.rm = TRUE)
  }

  has_boot <- sapply(rl, function(x) !is.null(x$cover_boot))
  if (any(has_boot)) {
    bl         <- rl[has_boot]
    out$CP_boot <- mean(sapply(bl, `[[`, "cover_boot"), na.rm = TRUE)
    out$CP_bca  <- mean(sapply(bl, `[[`, "cover_bca"),  na.rm = TRUE)
  }
  out
}
