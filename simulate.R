source("globals.R")

# Parse arguments
args <- OptionParser() |>
  add_option(c("-s", "--seed"), type = "integer", default = 123) |>
  add_option(c("-r", "--num_rep"), type = "integer", default = 1000) |>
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


#' Compute gamma_hat and gamma_tilde once for all settings with a common n and h
#'
#' The realized paths are of the form RY(t), where R is Pareto-distributed with
#' extreme value index gamma and Y(t) is a fractional Brownian motion. The same
#' paths and the same R are used for every m, k, gamma and p, so gamma_hat and
#' gamma_tilde are computed from the same sample.
#'
#' @param n Sample size (number of functions)
#' @param chol_factor Output of fbm_chol for a Hurst index h
#' @param settings Tibble of settings with columns m, k, gamma and p
#'
#' @returns The settings tibble with two added columns: hat (Hill estimate with
#'   Riemann-approximated norms on the grid with m points) and tilde (Hill
#'   estimate with "true" norms)
simulate_n_and_h <- function(n, chol_factor, settings) {
  paths <- sim_fbm_paths(n, chol_factor)
  p_settings <- unique(settings$p)
  exp_standard <- stats::rexp(n, rate = 1)
  true_norms <- purrr::map(p_settings, \(p) {
    approx_norms(paths[, coarse_cols(m_interval_ref), drop = FALSE], p)
  }) |>
    rlang::set_names(stringr::str_glue("p{p_settings}"))

  settings |>
    dplyr::mutate(
      hat = purrr::pmap_dbl(list(m, k, gamma, p), \(m, k, gamma, p) {
        approx_obs <- approx_norms(paths[, coarse_cols(m), drop = FALSE], p)
        estimate_gamma(exp(gamma * exp_standard) * approx_obs, k)
      }),
      tilde = purrr::pmap_dbl(list(k, gamma, p), \(k, gamma, p) {
        true_obs <- true_norms[[stringr::str_glue("p{p}")]]
        estimate_gamma(exp(gamma * exp_standard) * true_obs, k)
      })
    )
}

#' Compute num_rep estimates for all the settings with common n and h
#'
#' Writes one file per setting. The file includes two columns: one for gamma_hat
#' and one for gamma_tilde.
#'
#' @param n Sample size (number of functions)
#' @param h Hurst index
#' @param settings Tibble of settings with columns m, k, gamma and p
#' @param round_i Round number out of pairs (n, h)
#' @param num_rep Number of rounds with fixed simulation parameters
#'
#' @returns Nothing
simulate <- function(n, h, settings, round_i, num_rep) {
  tictoc::tic(stringr::str_glue("Round {round_i} / {n_param}"))

  #  Compute estimates
  chol_factor <- fbm_chol(h)
  estimates <- purrr::map(
    seq_len(num_rep),
    \(i) simulate_n_and_h(n, chol_factor, settings)
  ) |>
    purrr::list_rbind() |>
    dplyr::mutate(n = n, h = h)

  # Save results to files named by simulation settings
  file_name <- "data/n_{n}-m_{m}-k_{k}-gamma_{gamma}-p_{p}-h_{h}.csv"
  estimates |>
    dplyr::group_by(n, m, k, gamma, p, h) |>
    dplyr::group_walk(\(x, setting) {
      readr::write_csv(
        x,
        stringr::str_glue_data(setting, file_name)
      )
    })

  tictoc::toc()
}


# Perform a batch of simulations,  one round per a pair (n, h)
rounds <- params |>
  tidyr::nest(settings = c(m, k, gamma, p)) |>
  dplyr::mutate(round_i = dplyr::row_number(), num_rep = args$num_rep)

n_param <- nrow(rounds)
rounds |>
  purrr::pwalk(simulate)
