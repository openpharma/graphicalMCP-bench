# Equal marginal power, k = 3: one of a series over the correlation.
scenario <- list(
  title       = "Equal marginal power 0.90, k = 3, equicorrelation 0.25",
  author      = "Dong Xi",
  date        = "2026-12-01",
  description = paste(
    "Three hypotheses with equal marginal power 0.90, equicorrelated test",
    "statistics (rho = 0.25) and no constraints on the graph. One of the series",
    "equal_k3_mp90_rho00 to equal_k3_mp90_rho90 (rho = 0, 0.25, 0.5, 0.6, 0.65,",
    "0.7, 0.75, 0.8, 0.85, 0.9), which shows how the optimal graph changes with",
    "the correlation. Holm (equal weights, all transitions 0.5) and every fixed",
    "sequence are on the grid; the weight step 1/30 puts the equal weights on it."
  ),

  alpha = 0.025,
  mp    = c(0.90, 0.90, 0.90),
  corr  = 0.25,

  w_step     = 1 / 30,
  sim_n      = 1e5,
  validate_n = 1e6
)
