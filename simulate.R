source("functions.R")

# Parse arguments
args <- OptionParser() |>
  add_option(c("-s", "--seed"), type = "integer", default = 123) |>
  parse_args()
set.seed(args$seed)


#' Estimate extreme value index with the Hill estimator
#'
#' @param data Vector of observations
#' @param k Tail sample size
#'
#' @returns Double, the estimate
estimate_gamma <- function(data, k) {
  n <- length(data)
  data_inc <- sort(data, decreasing = FALSE)
  mean((log(data_inc[(n - k):n]) - log(data_inc[n - k]))[-1])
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
#' @returns Vector of R and approximated Lp-norm
approx_norm <- function(m, gamma, p, h) {
  generating <- exp(stats::rexp(1, rate = 1 / gamma))
  obs <- sim_fbm_path(h, m) |>
    dplyr::mutate(value = generating * value)

  p_norm <- dplyr::if_else(
    p == 0,
    max(abs(obs$value)),
    mean(abs(obs$value)^p)^(1 / p)
  )
  c(generating, p_norm)
}


#' Compute num_rep estimates for with certain parameters
#'
#' Each round (num_rep rounds), the extreme value index of RY(t)
#' (R and Y as in approx_norm) is estimated with the Hill estimator computed with
#' approximated norms. Norms are approximated with Riemann sums.
#' Hill estimates are also computed for R.
#'
#' @param n Sample size (number of functions)
#' @param m Discretization level (number of points per path)
#' @param k Tail sample size
#' @param gamma Extreme value index of the underlying process
#' @param p Exponent for the Lp-norm
#' @param h Hurst index
#' @param round_i Hurst index
#' @param num_rep Number of rounds with fixed simulation parameters
#'
#' @returns Vector of estimates
simulate <- function(n, m, k, gamma, p, h, round_i, num_rep) {
  tictoc::tic(stringr::str_glue("Round {round_i} / {n_param}"))

  estimates <- tibble::tibble(generating = rep(NA, num_rep), pnorm = NA)
  for (i in seq_len(num_rep)) {
    # Compute Hill estimate for R and the Lp-norm
    estimates[i, ] <- purrr::map(1:n, \(j) approx_norm(m, gamma, p, h)) |>
      purrr::list_transpose() |>
      purrr::map(\(x) estimate_gamma(x, k))
  }

  readr::write_csv(
    estimates,
    stringr::str_glue("data/n_{n}-m_{m}-k_{k}-gamma_{gamma}-p_{p}-h_{h}.csv")
  )

  tictoc::toc()
}

# Perform a batch of simulations
params <- tidyr::expand_grid(
  n = 500,
  m = c(5, 10, 100),
  k = c(20, 100),
  gamma = c(0.3, 1),
  p = 0:1,
  h = c(0.1, 0.9)
) |>
  dplyr::mutate(round_i = dplyr::row_number(),  num_rep = 1000)

n_param <- nrow(params)
params |>
  purrr::pwalk(simulate)
