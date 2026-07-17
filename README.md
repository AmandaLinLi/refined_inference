# Variance Inference for Asymptotically Linear Estimators with Second-Order Remainders Simulation Code

**Refined Inference for Asymptotically Linear Estimators with Non-Negligible Second-Order Remainders**

## Structure

```
paper2_sim/
├── R/
│   ├── dgp.R           # Two DGPs: SW-CRT (primary) and i.i.d. (secondary)
│   ├── estimators.R    # SA-TMLE (logistic fluctuation) and AIPW
│   ├── variance.R      # 5 methods: sandwich, JK, bootstrap, BCa, HC
│   └── run_sim.R       # Main runner with parallel replicates
├── test_minimal.R      # Quick test (< 3 min)
├── results/            # Output CSVs
└── README.md
```

## Quick start

```r
setwd("paper2_sim")
source("R/run_sim.R")

run_quick_test()     # < 3 min
run_primary()        # Table 1: SA-TMLE in SW-CRT
run_secondary()      # Table 2: AIPW in i.i.d.
run_all()            # both tables
```

## Primary simulation (Table 1)

SA-TMLE in stepped-wedge CRT. DGP from Li (2026a), Section 6.1:
- T=7 time steps, n_j=40 individuals per cluster-step
- Non-linear secular trend, ~28% censoring, Ψ*=0.12
- gA known (design-based), gΔ and QY estimated

Grid: J ∈ {10, 30, 50, 100} × ICC ∈ {0.01, 0.05}

Variance methods compared:
- Cluster sandwich Wald (t_{J-1})
- Cluster jackknife Wald (t_{J-1})
- Cluster bootstrap Wald (B=200, at J=30 ICC=0.05 only)
- BCa bootstrap (B=200, at J=30 ICC=0.05 only)
- HC-corrected sandwich (= jackknife, by Definition 5.3)

R=500 replicates per cell.

## Secondary simulation (Table 2)

Non-cross-fitted AIPW in i.i.d. observational data (strong-decay regime):
- W ~ N(0,1); A ~ Bern(expit(0.3W))
- Y = 0.5 + 0.4A + 0.3W + 0.15AW + ε, ε ~ N(0,0.25)
- Ψ* = 0.4
- Correctly specified parametric nuisance, no cross-fitting (V=1)

Grid: n ∈ {200, 500, 1000, 2000}

R=500 replicates. Uses z_{α/2} critical values (not t).

## Expected results

**Table 1 (near-boundary regime):**
- Sandwich CP: 0.86–0.93 (undercovers, especially at small J)
- Jackknife CP: 0.93–0.96 (near-nominal throughout)
- ρ̂ = V_JK/V_sand: 1.14–1.38 (above 1, confirming near-boundary)
- Bootstrap CP slightly below jackknife at J=30

**Table 2 (strong-decay regime):**
- Sandwich CP: 0.94–0.96 (near-nominal)
- Jackknife CP: 0.94–0.97 (matches sandwich)
- ρ̂ decreasing from ~1.04 to ~1.00 as n grows

## Dependencies

- Base R ≥ 4.3
- `parallel` (included in base R)
