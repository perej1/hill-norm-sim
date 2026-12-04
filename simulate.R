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
  if (data_inc[n - k] <= 0) {
    NA_real_
  } else {
    mean((log(data_inc[(n - k):n]) - log(data_inc[n - k]))[-1])
  }
}


#' Compute gamma_hat and gamma_tilde once for all settings of a process
#'
#' The realized paths are of the form RY(t), where R is Pareto-distributed with
#' extreme value index gamma and Y(t) is the process. The same paths and the
#' same R are used for every method, m, k, gamma and p, so gamma_hat and
#' gamma_tilde are computed from the same sample. The observation points of a
#' method and m are shared by every k, gamma and p.
#'
#' @param n Sample size (number of functions)
#' @param process "fbm" or "poisson"
#' @param simulator Output of make_simulator() for the process
#' @param settings Tibble of settings with columns method, m, k, gamma and p
#'
#' @returns The settings tibble with two added columns: hat (Hill estimate with
#'   norms approximated from m points) and tilde (Hill estimate with "true"
#'   norms)
simulate_once <- function(n, process, simulator, settings) {
  paths <- simulator(n)
  exp_standard <- stats::rexp(n, rate = 1)

  # Approximated norms, one set of observation points per (method, m)
  approx_obs <- settings |>
    dplyr::distinct(method, m) |>
    dplyr::mutate(values = purrr::map2(method, m, \(method, m) {
      eval_paths(paths, eval_times(n, m, method), process)
    })) |>
    tidyr::expand_grid(p = unique(settings$p)) |>
    dplyr::mutate(approx_norm = purrr::map2(values, p, approx_norms)) |>
    dplyr::select(method, m, p, approx_norm)

  # True norms, one per p
  true_obs <- tibble::tibble(p = unique(settings$p)) |>
    dplyr::mutate(true_norm = purrr::map(p, \(p) true_norms(paths, p, process)))

  settings |>
    dplyr::left_join(approx_obs, by = c("method", "m", "p")) |>
    dplyr::left_join(true_obs, by = "p") |>
    dplyr::mutate(
      hat = purrr::pmap_dbl(list(approx_norm, k, gamma), \(norm, k, gamma) {
        estimate_gamma(exp(gamma * exp_standard) * norm, k)
      }),
      tilde = purrr::pmap_dbl(list(true_norm, k, gamma), \(norm, k, gamma) {
        estimate_gamma(exp(gamma * exp_standard) * norm, k)
      })
    ) |>
    dplyr::select(-approx_norm, -true_norm)
}

#' Compute num_rep estimates for all the settings of a process, n and r
#'
#' Writes one file per setting. The file includes two columns: one for gamma_hat
#' and one for gamma_tilde.
#'
#' @param process "fbm" or "poisson"
#' @param n Sample size (number of functions)
#' @param r Regularity: Hurst index (fbm) or rate (poisson)
#' @param settings Tibble of settings with columns method, m, k, gamma and p
#' @param round_i Round number out of triples (process, n, r)
#' @param num_rep Number of rounds with fixed simulation parameters
#'
#' @returns Nothing
simulate <- function(process, n, r, settings, round_i, num_rep) {
  status <- "Round {round_i} / {n_param}: {process}, n = {n}, r = {r}"
  tictoc::tic(stringr::str_glue(status))

  #  Compute estimates
  simulator <- make_simulator(process, r)
  estimates <- purrr::map(
    seq_len(num_rep),
    \(i) simulate_once(n, process, simulator, settings)
  ) |>
    purrr::list_rbind() |>
    dplyr::mutate(process = process, n = n, r = r)

  # Save results to files named by simulation settings
  file_name <- stringr::str_c("data/{process}-{method}-n_{n}-m_{m}-k_{k}",
                              "-gamma_{gamma}-p_{p}-r_{r}.csv")
  estimates |>
    dplyr::group_by(process, method, n, m, k, gamma, p, r) |>
    dplyr::group_walk(\(x, setting) {
      readr::write_csv(
        x,
        stringr::str_glue_data(setting, file_name)
      )
    })

  tictoc::toc()
}


# Perform a batch of simulations, one round per a triple (process, n, r)
rounds <- params |>
  tidyr::nest(settings = c(method, m, k, gamma, p)) |>
  dplyr::mutate(round_i = dplyr::row_number(), num_rep = args$num_rep)

n_param <- nrow(rounds)
rounds |>
  purrr::pwalk(simulate)
