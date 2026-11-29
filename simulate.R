library(optparse)

# Parse arguments
args <- OptionParser() |>
  add_option(c("-s", "--seed"), type = "integer", default = 123) |>
  parse_args()
set.seed(args$seed)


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


#' Approximate Lp-norm with Riemann sum
#'
#' The realized path that is discretized is of the form RY(t), where R is
#' Pareto-distributed with extreme value index gamma and Y(t) is a fractional
#' Brownian motion.
#'
#' @param m Discretization level (number of points per path)
#' @param gamma Extreme value index of the random variable R
#' @param p Exponent for the Lp-norm, 0 means max norm
#' @param h Hurst index
#'
#' @returns Approximated Lp-norm
estimate_norm <- function(m, gamma, p, h) {
  obs <- sim_fbm_path(h, m) |>
    dplyr::mutate(value = exp(stats::rexp(1, rate = 1 / gamma)) * value)

  if (p == 0) {
    max(abs(obs$value))
  } else {
    (mean(abs(obs$value))^p)^(1 / p)
  }
}


#' Compute 100 estimates for with certain parameters
#'
#' Each round (100 rounds), the extreme value index of Lp-norm of fractional
#' Brownian motion is estimated with the Hill estimator computed with
#' approximated norms. Norms are approximated with Riemann sums.
#'
#' @param n Sample size (number of functions)
#' @param m Discretization level (number of points per path)
#' @param k Tail sample size
#' @param gamma Extreme value index of the underlying process
#' @param p Exponent for the Lp-norm
#' @param h Hurst index
#'
#' @returns Vector of estimates
simulate <- function(n, m, k, gamma, p, h, round_i) {
  tictoc::tic(stringr::str_glue("Round {round_i} / {n_param}"))
  mm <- 100 # Number of repetitions
  estimates <-  rep(NA, mm)
  for (i in seq_len(mm)) {
    data_inc <- purrr::map_dbl(1:n, \(i) estimate_norm(m, gamma, p, h)) |>
      sort(decreasing = FALSE)
    # Compute Hill estimate
    estimates[i] <- mean((log(data_inc[(n - k):n]) - log(data_inc[n - k]))[-1])
  }

  readr::write_csv(
    tibble::tibble(estimate = estimates),
    stringr::str_glue("data/n_{n}-m_{m}-k_{k}-gamma_{round(gamma, 2)}-p_{p}-h_{h}.csv")
  )
  tictoc::toc()
}


# Batch of simulations

params_small_n <- tidyr::expand_grid(
  n = 100,
  m = c(5, 10, 50, 100),
  k = round(n^(c(1:3) / 4)),
  gamma = c(1 / 3, 1),
  p = 0:2,
  h = c(0.1, 0.5, 0.9)
)

params_medium_n <- tidyr::expand_grid(
  n = 250,
  m = c(5, 10, 50, 100),
  k = round(n^(c(1:3) / 4)),
  gamma = c(1 / 3, 1),
  p = 0:2,
  h = c(0.1, 0.5, 0.9)
)

params_large_n <- tidyr::expand_grid(
  n = 500,
  m = c(5, 10, 50, 100),
  k = round(n^(c(1:3) / 4)),
  gamma = c(1 / 3, 1),
  p = 0:2,
  h = c(0.1, 0.5, 0.9)
)
params <- dplyr::bind_rows(params_small_n, params_medium_n, params_large_n) |>
  dplyr::mutate(round_i = dplyr::row_number())
n_param <- nrow(params)
params |>
  purrr::pwalk(simulate)
