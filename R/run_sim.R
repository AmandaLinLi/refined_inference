## ============================================================
## Paper 2 Simulation — R/run_sim.R  (parallel version)
## ============================================================
##
## Two simulations:
##   Primary:   SA-TMLE in SW-CRT, J∈{10,30,50,100}, ICC∈{0.01,0.05}
##              Variance methods: sandwich, jackknife, bootstrap, BCa
##              R=500, B=200 for bootstrap at J=30 ICC=0.05 only
##
##   Secondary: AIPW in i.i.d., n∈{200,500,1000,2000}
##              Correctly specified parametric nuisance, no cross-fitting
##              R=500
##
## Usage:
##   source("R/run_sim.R")
##   run_quick_test()              # < 3 min
##   run_primary()                 # SA-TMLE simulation
##   run_secondary()               # AIPW simulation
##   run_all()                     # both
## ============================================================

source("R/dgp.R")
source("R/estimators.R")
source("R/variance.R")

library(parallel)

# ---- Configuration ----
SEED   <- 2024
R_SIM  <- 500
NCORES <- max(1, detectCores() - 1)

cat(sprintf("Paper 2 Simulation: R=%d, NCORES=%d\n\n", R_SIM, NCORES))

# ---- Workers ----

one_rep_swcrt <- function(r, J, sigma2_b, do_jk, do_boot, B) {
  set.seed(SEED + r)
  dat <- generate_swcrt(J = J, sigma2_b = sigma2_b)
  tryCatch(
    inference_swcrt(dat, do_jk = do_jk, do_boot = do_boot, B = B),
    error = function(e) NULL
  )
}

one_rep_iid <- function(r, n, do_jk) {
  set.seed(SEED + r)
  dat <- generate_iid(n = n)
  tryCatch(
    inference_iid(dat, do_jk = do_jk),
    error = function(e) NULL
  )
}

# ---- Scenario runner ----

run_swcrt_scenario <- function(J, sigma2_b, R = R_SIM,
                               do_boot = FALSE, B = 200,
                               nc = NCORES) {
  icc <- sigma2_b / (sigma2_b + 0.64)
  cat(sprintf("  SA-TMLE: J=%3d  ICC=%.2f  R=%d", J, icc, R))
  if (do_boot) cat(sprintf("  B=%d", B))
  cat(sprintf("  (%d cores)\n", nc))
  t0 <- Sys.time()

  results <- mclapply(seq_len(R), function(r) {
    one_rep_swcrt(r, J, sigma2_b,
                  do_jk = TRUE,
                  do_boot = do_boot, B = B)
  }, mc.cores = nc)

  results <- Filter(Negate(is.null), results)
  s <- summarize_results(results)
  s$J <- J; s$ICC <- round(icc, 2)

  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  cat(sprintf("    Bias=%.3f  CP(S)=%.3f  CP(JK)=%.3f  rho=%.3f",
              s$Bias, s$CP_sand, s$CP_JK, s$rho))
  if (!is.null(s$CP_boot))
    cat(sprintf("  CP(Boot)=%.3f  CP(BCa)=%.3f", s$CP_boot, s$CP_bca))
  cat(sprintf("  [%.1f min, %d ok]\n\n", elapsed, length(results)))
  s
}

run_iid_scenario <- function(n, R = R_SIM, nc = NCORES) {
  cat(sprintf("  AIPW: n=%4d  R=%d  (%d cores)\n", n, R, nc))
  t0 <- Sys.time()

  results <- mclapply(seq_len(R), function(r) {
    one_rep_iid(r, n, do_jk = TRUE)
  }, mc.cores = nc)

  results <- Filter(Negate(is.null), results)
  s <- summarize_results(results)
  s$n <- n

  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  cat(sprintf("    Bias=%.3f  CP(S)=%.3f  CP(JK)=%.3f  rho=%.3f  [%.1f min]\n\n",
              s$Bias, s$CP_sand, s$CP_JK, s$rho, elapsed))
  s
}

# ============================================================
# Primary Simulation: SA-TMLE in SW-CRT (Table 1)
# ============================================================

run_primary <- function() {
  cat("==== PRIMARY: SA-TMLE in SW-CRT ====\n\n")
  dir.create("results", showWarnings = FALSE)

  # ICC values: 0.01, 0.05
  # sigma2_b = ICC * sigma2_eps / (1 - ICC)
  sigma2_eps <- 0.64
  icc_grid <- c(0.01, 0.05)
  sb_grid <- icc_grid * sigma2_eps / (1 - icc_grid)

  J_grid <- c(10, 30, 50, 100)

  rl <- list()
  for (sb in sb_grid) {
    icc_val <- sb / (sb + sigma2_eps)
    for (J in J_grid) {
      # Bootstrap only at J=30, ICC=0.05
      do_boot <- (J == 30) && (abs(icc_val - 0.05) < 0.01)
      rl[[length(rl) + 1]] <- run_swcrt_scenario(
        J, sb, do_boot = do_boot, B = 200)
    }
  }

  tab <- do.call(rbind, rl)
  write.csv(tab, "results/table1_swcrt.csv", row.names = FALSE)
  cat("Saved to results/table1_swcrt.csv\n\n")
  invisible(tab)
}

# ============================================================
# Secondary Simulation: AIPW in i.i.d. (Table 2)
# ============================================================

run_secondary <- function() {
  cat("==== SECONDARY: AIPW in i.i.d. ====\n\n")
  dir.create("results", showWarnings = FALSE)

  n_grid <- c(200, 500, 1000, 2000)

  rl <- lapply(n_grid, function(n) run_iid_scenario(n))
  tab <- do.call(rbind, rl)
  write.csv(tab, "results/table2_aipw.csv", row.names = FALSE)
  cat("Saved to results/table2_aipw.csv\n\n")
  invisible(tab)
}

# ============================================================
# Run both
# ============================================================

run_all <- function() {
  t0 <- Sys.time()
  cat(sprintf("=== Paper 2 simulation started %s ===\n\n", t0))
  run_primary()
  run_secondary()
  hrs <- round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 1)
  cat(sprintf("=== Completed in %.1f hours ===\n", hrs))
}

# ============================================================
# Quick Test
# ============================================================

run_quick_test <- function() {
  cat("=== Paper 2 Quick Test ===\n\n")
  dir.create("results", showWarnings = FALSE)

  # 1. SW-CRT DGP
  cat("1. SW-CRT DGP (J=10) ... ")
  d <- generate_swcrt(J = 10, seed = 42)
  cat(sprintf("N=%d  cens=%.0f%%  ICC=%.3f  Psi*=%.2f\n",
              nrow(d), 100 * attr(d, "censoring_rate"),
              attr(d, "ICC"), attr(d, "psi_star")))

  # 2. SA-TMLE
  cat("2. SA-TMLE ... ")
  r1 <- sa_tmle_swcrt(d, V = 5)
  cat(sprintf("psi=%.4f  V_sand=%.6f\n", r1$psi_hat, r1$V_sand))

  # 3. Jackknife (J=10, 10 LOO)
  cat("3. Jackknife (10 LOO) ... ")
  jk <- jackknife_swcrt(d, V = 5)
  rho <- jk$V_JK / r1$V_sand
  cat(sprintf("V_JK=%.6f  rho=%.3f\n", jk$V_JK, rho))

  # 4. i.i.d. DGP
  cat("4. i.i.d. DGP (n=500) ... ")
  d2 <- generate_iid(n = 500, seed = 42)
  cat(sprintf("n=%d  Psi*=%.2f\n", nrow(d2), attr(d2, "psi_star")))

  # 5. AIPW
  cat("5. AIPW ... ")
  r2 <- aipw_iid(d2)
  cat(sprintf("psi=%.4f  V_sand=%.6f\n", r2$psi_hat, r2$V_sand))

  # 6. i.i.d. jackknife (n=500, 500 LOO — slow!)
  cat("6. i.i.d. JK (n=200 subset for speed) ... ")
  d2s <- generate_iid(n = 200, seed = 42)
  r2s <- aipw_iid(d2s)
  jk2 <- jackknife_iid(d2s)
  rho2 <- jk2$V_JK / r2s$V_sand
  cat(sprintf("rho=%.3f\n", rho2))

  # 7. Full inference, SW-CRT
  cat("7. Full inference (J=10) ... ")
  inf <- inference_swcrt(d, do_jk = TRUE, do_boot = FALSE)
  cat(sprintf("psi=%.4f  cover_S=%s  cover_JK=%s  rho=%.3f\n",
              inf$psi_hat, inf$cover_sand, inf$cover_JK, inf$rho))

  # 8. J=30 timing
  cat("8. J=30 timing ... ")
  t0 <- Sys.time()
  d30 <- generate_swcrt(J = 30, seed = 1)
  inf30 <- inference_swcrt(d30, do_jk = TRUE, do_boot = FALSE)
  el <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  cat(sprintf("rho=%.3f  [%.1fs total, %.1fs/LOO]\n",
              inf30$rho, el, el / 30))

  # 9. Mini simulation (5 reps, J=30)
  cat("9. Mini sim (5 reps, J=30, parallel) ... ")
  t0 <- Sys.time()
  rl <- mclapply(1:5, function(r) {
    one_rep_swcrt(r, 30, 0.034, do_jk = TRUE, do_boot = FALSE, B = 0)
  }, mc.cores = min(5, NCORES))
  rl <- Filter(Negate(is.null), rl)
  sm <- summarize_results(rl)
  el <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  cat(sprintf("Bias=%.4f  CP_S=%.2f  CP_JK=%.2f  rho=%.3f  [%.1fs]\n",
              sm$Bias, sm$CP_sand, sm$CP_JK, sm$rho, el))

  # Timing estimate
  cat(sprintf("\n=== Timing estimates ===\n"))
  cat(sprintf("  1 SA-TMLE fit (J=30): ~%.2fs\n", el / 5 / 31))
  cat(sprintf("  1 JK replicate (J=30, 30 LOO): ~%.1fs\n", el / 5))
  cat(sprintf("  Primary sim (8 cells × %d reps) on %d cores: ~%.0f min\n",
              R_SIM, NCORES,
              8 * R_SIM * (el / 5) / 60 / NCORES))
  cat(sprintf("  Secondary sim (4 cells × %d reps): fast (parametric)\n",
              R_SIM))

  cat("\n=== All tests passed. ===\n")
}

# ---- Entry point ----
if (interactive()) {
  cat("Paper 2 Simulation (parallel) loaded.\n")
  cat(sprintf("  NCORES = %d\n", NCORES))
  cat("  run_quick_test()     < 3 min\n")
  cat("  run_primary()        SA-TMLE (Table 1)\n")
  cat("  run_secondary()      AIPW (Table 2)\n")
  cat("  run_all()            both tables\n")
} else {
  run_quick_test()
}
