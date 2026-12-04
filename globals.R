# Somewhat globally used variables, functions and packages

# For argument parsing
library(optparse)

# For plotting
library(ggplot2)

# Simulation setting
params <- dplyr::bind_rows(
  tidyr::expand_grid(
    n = 1000,
    m = c(4, 10, 100),
    k = c(50, 200),
    gamma = c(0.2, 1),
    p = 0:1,
    h = c(0.1, 0.9)
  ),
  tidyr::expand_grid(
    n = 4000,
    m = c(4, 10, 100),
    k = c(200, 800),
    gamma = c(0.2, 1),
    p = 0:1,
    h = c(0.1, 0.9)
  )
)

# Reference grid for the fBm path, m_interval_ref + 1 points on [0,1]
# True norms use the first m_interval_ref points
m_interval_ref <- 2000
if (!all(m_interval_ref %% unique(params$m) == 0)) {
  err <- "For all discretizations m one must have {m_interval_ref} %% m == 0"
  rlang::abort(stringr::str_glue(err))
}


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


#' Simulate one fractional Brownian motion path
#'
#' @param h Hurst index
#'
#' @returns Tibble with two columns, time points and values from the path
sim_one_fbm_path <- function(h) {
  path <- sim_fbm_paths(1, fbm_chol(h))
  tibble::tibble(
    time = seq(0, 1, length.out = m_interval_ref + 1),
    value = as.vector(path)
  )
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


#' Riemann-approximated Lp-norms of discretized paths
#'
#' @param paths Matrix, one path per row
#' @param p Exponent for the Lp-norm, 0 means max norm
#'
#' @returns Vector with one norm per path
approx_norms <- function(paths, p) {
  if (p == 0) {
    apply(abs(paths), 1, max)
  } else {
    rowMeans(abs(paths)^p)^(1 / p)
  }
}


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
