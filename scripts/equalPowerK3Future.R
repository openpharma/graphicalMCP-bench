#!/usr/bin/env Rscript
# =============================================================================
# Equal marginal power, k = 3, across correlations -- grid search with future
# =============================================================================
#
# Three hypotheses with the same marginal power and equicorrelated test
# statistics. For every correlation in `rhos`, the full (w, G) grid is searched
# and the best graph per metric is re-evaluated on independent simulations. The
# search is parallelized with future / future.apply instead of the PSOCK
# cluster of gridSearchGraph.R.
#
# OBJECTIVES  (each maximized separately; BENCH_METRICS in R/gridCore.R)
#   er  expected number of rejections
#   dp  disjunctive power, P(reject at least one)
#   cp  conjunctive power, P(reject all three)
#
# ENGINE
#   engine=fast (default): the repository's vectorised engine (R/gridCore.R)
#     on p-values drawn once per correlation by graphicalMCP, with seed `seed`.
#   engine=graphicalMCP: every candidate is simulated and tested by
#     graphicalMCP::graph_calculate_power() itself, after set.seed(seed). Same
#     results, roughly 30 times slower; useful for spot checks on a small grid.
#   Either way, one graph_calculate_power() call with that seed reproduces any
#   single candidate.
#
# USAGE
#     Rscript scripts/equalPowerK3Future.R [key=value ...]
#   Keys: engine, backend, alpha, mp, rhos (comma list), w_step, g_step, sim_n,
#   seed, top_n, validate_n (0 = skip), workers, out_dir. Examples:
#     Rscript scripts/equalPowerK3Future.R workers=8
#     Rscript scripts/equalPowerK3Future.R rhos=0,0.5 w_step=0.1 g_step=0.25
#     Rscript scripts/equalPowerK3Future.R w_step=1/60 sim_n=1e5
#   Numeric values may be fractions (w_step=1/30); 1/w_step and 1/g_step must
#   be integers. The default w_step = 1/30 puts equal weights on the grid.
#     Rscript scripts/equalPowerK3Future.R engine=graphicalMCP w_step=0.25 g_step=0.5
#
# PARALLEL BACKEND  (one machine; `workers` = all available cores by default)
#   backend=auto (default): multicore where forking is supported (Linux and
#     macOS from Rscript, so also an AWS EC2 instance), otherwise multisession
#     (Windows, RStudio). If the R_FUTURE_PLAN environment variable or the
#     `future.plan` option is set (a cluster plan, future.batchtools, ...),
#     that plan is used instead.
#   backend=multicore: forked workers. They share the parent's memory, so there
#     is no worker start-up and nothing is copied to them.
#   backend=multisession: separate R sessions; works everywhere.
#   backend=sequential: no parallelism (debugging).
#   The backend does not change the results.
#
# AWS EC2 (Linux)
#     OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
#       nohup Rscript scripts/equalPowerK3Future.R > equal_power_k3.log 2>&1 &
#   - The thread variables keep a multi-threaded BLAS (OpenBLAS, MKL) at one
#     thread per worker. For forked workers they must be set before R starts.
#   - On Intel / AMD instances two vCPUs share one physical core; workers=<n>
#     with n = vCPUs / 2 uses the physical cores only. On Graviton, vCPU = core.
#   - Results are written after each correlation, so an interrupted run keeps
#     the correlations that finished.
#
# OUTPUT  (out_dir, default results/equal_power_k3/, not committed)
#   <stem>.rds / _top.csv / _best.csv per correlation, with
#   stem = equal_k3_mp<mp>_rho<rho>, in the format of scripts/README.md, and
#   equal_k3_mp<mp>_summary.csv: the best graph per metric for every rho.
#
# These are ad-hoc results. A committed reference must come from
# `scripts/gridSearchGraph.R scenario=<id>` (see CONTRIBUTING.md).
#
# REQUIRES graphicalMCP, future, future.apply (parallelly comes with future).
# =============================================================================

# --- Bootstrap: locate the repo root, then load the shared code --------------
local({
  this <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  root <- if (length(this)) {
    dirname(dirname(normalizePath(sub("^--file=", "", this[1]), winslash = "/")))
  } else {
    getwd()
  }
  source(file.path(root, "R", "rootPath.R"), local = globalenv())
})
bench_source("R", "analytic.R")
bench_source("R", "gridCore.R")
bench_source("R", "gridRunner.R")   # bench_corr(), verify_*()

for (pkg in c("graphicalMCP", "future", "future.apply")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required. Install it with install.packages('",
         pkg, "').")
  }
}


# =============================================================================
# PARAMETERS  (edit defaults here; any of them can be overridden from the CLI)
# =============================================================================
cfg <- list(
  engine     = "fast",                        # or "graphicalMCP"; see ENGINE above
  backend    = "auto",                        # auto, multicore, multisession, sequential
  alpha      = 0.025,
  mp         = 0.90,                          # marginal power of H1, H2 and H3
  rhos       = c(0, 0.25, 0.5, 0.75, 0.9),    # equicorrelation of the statistics
  w_step     = 1 / 30,                        # puts equal weights (1/3 each) on the grid
  g_step     = 0.05,
  sim_n      = 1e5,                           # simulations shared by all candidates
  seed       = 2024,                          # same seed for every rho
  top_n      = 50,
  validate_n = 1e6,                           # fresh simulations for the kept graphs
  workers    = NA,                            # NA = all available cores
  out_dir    = "results/equal_power_k3"
)
# =============================================================================

for (arg in commandArgs(trailingOnly = TRUE)) {
  kv <- strsplit(arg, "=", fixed = TRUE)[[1]]
  if (length(kv) != 2L || !kv[1] %in% names(cfg)) {
    stop("Unknown argument '", arg, "'. Keys: ", paste(names(cfg), collapse = ", "))
  }
  val <- if (kv[1] %in% c("engine", "backend", "out_dir")) {
    kv[2]
  } else {
    # Numbers or fractions such as 1/30, comma-separated.
    vapply(strsplit(strsplit(kv[2], ",")[[1]], "/", fixed = TRUE), function(x) {
      x <- suppressWarnings(as.numeric(x))
      if (length(x) == 2L) x[1] / x[2] else if (length(x) == 1L) x else NA_real_
    }, numeric(1))
  }
  if (anyNA(val) || (kv[1] != "rhos" && length(val) != 1L)) {
    stop("Cannot parse '", arg, "'.")
  }
  cfg[[kv[1]]] <- val
}

if (!cfg$engine %in% c("graphicalMCP", "fast")) {
  stop("engine must be 'graphicalMCP' or 'fast'; got '", cfg$engine, "'.")
}
if (!cfg$backend %in% c("auto", "multicore", "multisession", "sequential")) {
  stop("backend must be auto, multicore, multisession or sequential; got '",
       cfg$backend, "'.")
}
fast    <- cfg$engine == "fast"
k       <- 3L
alpha   <- cfg$alpha
mp      <- rep(cfg$mp, k)
metrics <- BENCH_METRICS
nm      <- names(metrics)
out_dir <- cfg$out_dir
if (!grepl("^(/|\\\\|[A-Za-z]:)", out_dir)) out_dir <- file.path(bench_root(), out_dir)


# --- Parallel backend --------------------------------------------------------
# One BLAS / OpenMP thread per worker, unless the caller set these. This
# reaches multisession workers; forked (multicore) workers inherit the BLAS of
# this process, so there the variables must be set before R starts.
for (v in c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")) {
  if (!nzchar(Sys.getenv(v))) do.call(Sys.setenv, stats::setNames(list("1"), v))
}

# supportsMulticore() / availableCores() come from parallelly, which future is
# built on (always installed with it); future's re-exports are deprecated.
user_plan <- nzchar(Sys.getenv("R_FUTURE_PLAN")) || !is.null(getOption("future.plan"))
if (cfg$backend != "auto" || !user_plan) {
  backend <- cfg$backend
  if (backend == "auto") {
    backend <- if (parallelly::supportsMulticore()) "multicore" else "multisession"
  }
  if (backend == "multicore" && !parallelly::supportsMulticore()) {
    stop("backend=multicore: forking is not supported here (Windows or RStudio); ",
         "use backend=multisession.")
  }
  workers <- if (is.na(cfg$workers)) parallelly::availableCores() else cfg$workers
  switch(backend,
    multicore    = future::plan(future::multicore, workers = workers),
    multisession = future::plan(future::multisession, workers = workers),
    sequential   = future::plan(future::sequential))
}
n_workers <- future::nbrOfWorkers()
if (!is.finite(n_workers)) n_workers <- 64L   # backends without a fixed size
cat(sprintf("engine: %s; future backend: %s, %d worker(s)\n", cfg$engine,
            setdiff(class(future::plan()), c("FutureStrategy", "tweaked"))[1],
            n_workers))

#' Batches of transition-matrix ids, one per worker.
g_batches <- function(G_rows) {
  n_G   <- n_transitions(G_rows)
  g_ids <- seq_len(n_G)
  split(g_ids, ceiling(g_ids * min(n_G, n_workers) / n_G))
}

#' Rejection matrix of one graph, simulated and tested by graphicalMCP.
#'
#' set.seed(seed) before every call gives all graphs the same p-values.
#'
#' @return sim_n x k logical matrix (columns H1..Hk)
gmcp_rejections <- function(w, G, alpha, mp, corr, sim_n, seed) {
  set.seed(seed)
  graphicalMCP::graph_calculate_power(
    graph          = graphicalMCP::graph_create(unname(w), G),
    alpha          = alpha,
    power_marginal = mp,
    sim_n          = sim_n,
    sim_corr       = corr,
    verbose        = TRUE
  )$details$test_results
}

#' search_chunk() with graph_calculate_power() as the engine.
#'
#' @return numeric matrix with columns g_id, w_id and one per metric
search_chunk_gmcp <- function(g_ids, G_rows, W, alpha, mp, corr, sim_n, seed,
                              metrics, top_n) {
  nm   <- names(metrics)
  best <- NULL
  for (g in g_ids) {
    G <- transition_matrix(G_rows, g)
    vals <- vapply(seq_len(nrow(W)), function(a) {
      R <- gmcp_rejections(W[a, ], G, alpha, mp, corr, sim_n, seed)
      vapply(metrics, function(f) f(R), numeric(1))
    }, numeric(length(nm)))
    rows <- cbind(g_id = g, w_id = seq_len(nrow(W)),
                  matrix(vals, ncol = length(nm), byrow = TRUE,
                         dimnames = list(NULL, nm)))
    best <- top_union(rbind(best, rows), nm, top_n)
  }
  best
}

#' Search the whole grid for one correlation, one future per batch of
#' transition matrices. Each batch returns only its top_n union.
#'
#' The workers of the graphicalMCP engine call set.seed() themselves, so
#' future.seed = NULL (no parallel RNG streams, no RNG check).
#'
#' @return candidate matrix (g_id, w_id, metrics), as in grid_search_k()$cand
search_future <- function(corr, W, G_rows) {
  tasks <- g_batches(G_rows)
  parts <- if (fast) {
    p <- simulate_pvalues(k, alpha, mp, cfg$sim_n, cfg$seed, corr)
    future.apply::future_lapply(
      tasks, search_chunk, G_rows = G_rows, W = W, p = p, alpha = alpha,
      metrics = metrics, top_n = cfg$top_n,
      future.packages = "graphicalMCP")
  } else {
    future.apply::future_lapply(
      tasks, search_chunk_gmcp, G_rows = G_rows, W = W, alpha = alpha, mp = mp,
      corr = corr, sim_n = cfg$sim_n, seed = cfg$seed, metrics = metrics,
      top_n = cfg$top_n,
      future.packages = "graphicalMCP", future.seed = NULL)
  }
  top_union(do.call(rbind, parts), nm, cfg$top_n)
}

#' validate_top() with graph_calculate_power() as the engine: re-score the kept
#' graphs on validate_n fresh simulations (seed + 1), SEs from batch means.
validate_gmcp <- function(res, corr, n_batch = 20L) {
  n       <- cfg$validate_n
  batches <- split(seq_len(n), ceiling(seq_len(n) * n_batch / n))
  W       <- as.matrix(res$top[paste0("w", seq_len(k))])
  score <- function(i, W, Gs, alpha, mp, corr, n, seed, metrics, batches) {
    R    <- gmcp_rejections(W[i, ], Gs[[i]], alpha, mp, corr, n, seed)
    by_b <- vapply(batches, function(r) {
      Rb <- R[r, , drop = FALSE]
      vapply(metrics, function(f) f(Rb), numeric(1))
    }, numeric(length(metrics)))
    c(vapply(metrics, function(f) f(R), numeric(1)),
      apply(matrix(by_b, length(metrics)), 1, stats::sd) / sqrt(length(batches)))
  }
  vals <- do.call(cbind, future.apply::future_lapply(
    seq_len(nrow(W)), score, W = W, Gs = res$top$G, alpha = alpha, mp = mp,
    corr = corr, n = n, seed = cfg$seed + 1, metrics = metrics,
    batches = batches,
    future.packages = "graphicalMCP", future.seed = NULL))

  top <- res$top
  for (j in seq_along(nm)) {
    top[[paste0(nm[j], "_val")]] <- vals[j, ]
    top[[paste0(nm[j], "_se")]]  <- vals[length(nm) + j, ]
  }
  lead <- c(paste0("w", seq_len(k)),
            as.vector(rbind(nm, paste0(nm, "_val"), paste0(nm, "_se"))))
  res$top <- top[c(lead, setdiff(names(top), lead))]
  res$validation <- list(sim_n = n, n_batch = n_batch)
  res
}


# --- Run ---------------------------------------------------------------------
check_metrics(metrics, k)
verify_engine(k, alpha, mp)

grids <- build_grids(k, cfg$w_step, cfg$g_step)
n_all <- nrow(grids$W) * n_transitions(grids$G_rows)
cat(sprintf("grid: %s weight vectors x %s transition matrices = %s candidates per rho\n",
            format(nrow(grids$W), big.mark = ","),
            format(n_transitions(grids$G_rows), big.mark = ","),
            format(n_all, big.mark = ",")))

mp_tag  <- sprintf("equal_k3_mp%02d", round(cfg$mp * 100))
summary <- list()
for (rho in cfg$rhos) {
  cat(sprintf("\n######## rho = %g ########\n", rho))
  corr <- bench_corr(rho, k)
  stem <- sprintf("%s_rho%02d", mp_tag, round(rho * 100))

  verify_zero_transition(simulate_pvalues(k, alpha, mp, cfg$sim_n, cfg$seed, corr),
                         alpha, mp, metrics, indep = rho == 0)

  t0   <- Sys.time()
  cand <- search_future(corr, grids$W, grids$G_rows)
  search_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("[rho=%g] search time: %.1f s\n", rho, search_s))

  res <- list(
    top = assemble_top(cand, grids$W, grids$G_rows, nm, cfg$top_n),
    k = k, metrics = nm, n_candidates = n_all, cand = cand,
    settings = list(engine = cfg$engine, alpha = alpha, mp = mp, corr = corr,
                    rho = rho, sim_n = cfg$sim_n, seed = cfg$seed, w_step = cfg$w_step,
                    g_step = cfg$g_step, top_n = cfg$top_n),
    search_s = search_s)

  if (cfg$validate_n > 0) {
    res <- if (fast) {
      p_val <- simulate_pvalues(k, alpha, mp, cfg$validate_n, cfg$seed + 1, corr)
      validate_top(res, p_val, alpha, metrics)
    } else {
      validate_gmcp(res, corr)
    }
    res$validation$seed <- cfg$seed + 1
  }

  save_best(res, out_dir, stem)
  report_best(res)

  best   <- best_per_metric(res)
  best$G <- vapply(best$G, g_string, character(1))
  summary[[stem]] <- cbind(rho = rho, best)
}

future::plan(future::sequential)   # shut the workers down

summary_file <- file.path(out_dir, paste0(mp_tag, "_summary.csv"))
utils::write.csv(do.call(rbind, summary), summary_file, row.names = FALSE)
cat(sprintf("\nResults written to %s/ (summary: %s)\n", out_dir,
            basename(summary_file)))
