# Somewhat globally used variables, functions and packages

# For argument parsing
library(optparse)

# For plotting
library(ggplot2)

# Simulation setting -----------------------------------------------------------

# Process, approximation method and regularity r of the process:
# fbm: r is the Hurst index (larger r = smoother paths)
# poisson: r is the rate lambda (larger r = more jumps)
processes <- tibble::tribble(
  ~process,  ~method,   ~r,
  "fbm",     "riemann", 0.1,
  "fbm",     "riemann", 0.9,
  "fbm",     "mc",      0.1,
  "fbm",     "mc",      0.9,
  "poisson", "mc",      1,
  "poisson", "mc",      20
)

# Sample size and tail sample size
sample_sizes <- tibble::tribble(
  ~n,   ~k,
  1000, 50,
  1000, 200,
  4000, 200,
  4000, 800
)

params <- tidyr::expand_grid(
  processes,
  sample_sizes,
  m = c(4, 10, 100),
  gamma = c(0.2, 1),
  p = 0:1
)

# Reference grid for the fBm path, m_interval_ref + 1 points on [0,1]
# True norms use the first m_interval_ref points
m_interval_ref <- 2000
if (!all(m_interval_ref %% unique(params$m) == 0)) {
  err <- "For all discretizations m, one must have {m_interval_ref} %% m == 0"
  rlang::abort(stringr::str_glue(err))
}


# Fractional Brownian motion ---------------------------------------------------

#' Cholesky factor of the fractional Brownian motion covariance
#'
#' Number of used intervals is m_interval_ref.
#'
#' @param h Hurst index
#'
#' @returns Upper triangular matrix U such that t(U) %*% U is the covariance
fbm_chol <- function(h) {
  if (h <= 0 || h >= 1) rlang::abort("Invalid Hurst index.")

  t_grid <- seq(0, 1, length.out = m_interval_ref + 1)[-1]
  cov_mat <- 0.5 * (outer(t_grid^(2 * h), t_grid^(2 * h), "+") -
                      abs(outer(t_grid, t_grid, "-"))^(2 * h))
  chol(cov_mat)
}


#' Simulate fractional Brownian motion paths
#'
#' Each row represents one observation.
#'
#' @param n Number of paths
#' @param chol_factor Output of fbm_chol()
#'
#' @returns Matrix with n rows and m_interval_ref + 1 columns
sim_fbm_paths <- function(n, chol_factor) {
  z <- matrix(stats::rnorm(n *  ncol(chol_factor)), nrow = n, byrow = FALSE)
  cbind(0, z %*% chol_factor)
}


#' Positions of the coarse grid with m points on the reference grid
#'
#' Reference grid is created with sim_fbm_paths().
#'
#' @param m Number of grid points
#'
#' @returns Integer vector of positions (columns of a path matrix)
coarse_cols <- function(m) {
  seq(1, by = m_interval_ref %/% m, length.out = m)
}


# Poisson process --------------------------------------------------------------

#' Simulate Poisson process paths on [0, 1]
#'
#' @param n Number of paths
#' @param rate Rate (intensity) of the process
#'
#' @returns List of n increasing vectors of jump times
sim_poisson_paths <- function(n, rate) {
  stats::rpois(n, rate) |>
    purrr::map(\(n_jumps) sort(stats::runif(n_jumps)))
}


#' Exact Lp-norm of a Poisson process path on [0, 1]
#'
#' The path is N(t) = j on [tau_j, tau_{j+1}), where tau_0 = 0 and the last
#' interval ends at 1.
#'
#' @param jumps Increasing vector of jump times
#' @param p Exponent for the Lp-norm, 0 means max norm
#'
#' @returns Double, the norm
poisson_norm <- function(jumps, p) {
  n_jumps <- length(jumps)
  if (p == 0) {
    n_jumps
  } else {
    interval_lengths <- diff(c(0, jumps, 1))
    sum((0:n_jumps)^p * interval_lengths)^(1 / p)
  }
}


# Unified interface for both processes -----------------------------------------

#' Simulator for a process with regularity r
#'
#' @param process "fbm" or "poisson"
#' @param r Regularity: Hurst index (fbm) or rate (poisson)
#'
#' @returns Function of n that simulates n paths: a matrix of values on the
#'   reference grid (fbm) or a list of jump times (Poisson)
make_simulator <- function(process, r) {
  switch(
    process,
    fbm = {
      chol_factor <- fbm_chol(r) # computed once, reused for every sample
      \(n) sim_fbm_paths(n, chol_factor)
    },
    poisson = \(n) sim_poisson_paths(n, r),
    rlang::abort(stringr::str_glue("Unknown process {process}."))
  )
}


#' Time points where the paths are observed
#'
#' @param n Number of paths
#' @param m Number of points per path
#' @param method "riemann" (t_j = j / m, j = 0, ..., m - 1, same for every path)
#'   or "mc" (m independent uniform points per path)
#'
#' @returns Matrix with n rows and m columns; row i holds the times for path i
eval_times <- function(n, m, method) {
  switch(
    method,
    riemann = matrix((seq_len(m) - 1) / m, nrow = n, ncol = m, byrow = TRUE),
    mc = matrix(stats::runif(n * m), nrow = n, ncol = m),
    rlang::abort(stringr::str_glue("Unknown method {method}."))
  )
}


#' Values of the paths at given time points
#'
#' fBm paths are evaluated at the nearest point of the reference grid, which
#' is exact for the Riemann grid and has resolution 1 / m_interval_ref for
#' Monte Carlo points. Poisson paths are evaluated exactly.
#'
#' @param paths Output of the simulator from make_simulator()
#' @param times Output of eval_times()
#' @param process "fbm" or "poisson"
#'
#' @returns Matrix of the same size as times
eval_paths <- function(paths, times, process) {
  switch(
    process,
    fbm = {
      cols <- round(times * m_interval_ref) + 1
      matrix(
        paths[cbind(as.vector(row(times)), as.vector(cols))],
        nrow = nrow(times),
        byrow = FALSE
      )
    },
    poisson = purrr::map(
      seq_len(nrow(times)),
      \(i) findInterval(times[i, ], paths[[i]]) # number of jumps <= t
    ) |>
      do.call(what = rbind),
    rlang::abort(stringr::str_glue("Unknown process {process}."))
  )
}


#' Compute Lp-norms of discretized paths
#'
#' @param values Matrix, one discretization per row
#' @param p Exponent for the Lp-norm, 0 means max norm
#'
#' @returns Vector with one norm per path
approx_norms <- function(values, p) {
  if (p == 0) {
    apply(abs(values), 1, max)
  } else {
    rowMeans(abs(values)^p)^(1 / p)
  }
}


#' "True" Lp-norms of the paths
#'
#' fBm: Riemann sum on the first m_interval_ref points of the reference grid.
#' Poisson: exact norms.
#'
#' @param paths Output of the simulator from make_simulator()
#' @param p Exponent for the Lp-norm, 0 means max norm
#' @param process "fbm" or "poisson"
#'
#' @returns Vector with one norm per path
true_norms <- function(paths, p, process) {
  switch(
    process,
    fbm = approx_norms(paths[, coarse_cols(m_interval_ref), drop = FALSE], p),
    poisson = purrr::map_dbl(paths, \(jumps) poisson_norm(jumps, p)),
    rlang::abort(stringr::str_glue("Unknown process {process}."))
  )
}


# Plotting ---------------------------------------------------------------------

#' My ggplot2 theme
#'
#' @param base_size Base font size for a figure
#'
#' @returns Theme object
theme_figure <- function(base_size = 9) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major = element_line(colour = "grey80", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.text = element_text(colour = "black", size = rel(1)),
      axis.title = element_text(colour = "black", size = rel(1)),
      strip.text = element_text(colour = "black", size = rel(1))
    )
}
