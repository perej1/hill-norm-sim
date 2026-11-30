# Globally used functions and packages

library(optparse)

#' Simulate discretization from fractional Brownian motion path
#'
#' @param h Hurst index
#'
#' @returns Tibble with two columns, time points and values from the path
sim_fbm_path <- function(h, m) {
  if (h <= 0 || h >= 1) rlang::abort("Invalid Hurst index.")
  if (m < 2) rlang::abort("Discretization must be 2 or larger.")

  t_grid <- seq(0, 1, length.out = m)[-1]

  cov_mat <- 0.5 * (outer(t_grid^(2 * h), t_grid^(2 * h), "+") -
                      abs(outer(t_grid, t_grid, "-"))^(2 * h))

  tibble::tibble(
    time = c(0, t_grid),
    value = c(0, mvtnorm::rmvnorm(1, sigma = cov_mat))
  )
}
