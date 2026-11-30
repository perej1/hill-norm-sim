library(ggplot2)
source("functions.R")

#' Compute summary statistic from simulation data
#'
#' @param data A vector of estimates
#' @param gamma Extreme value index of the Lp-norm
#' @param location Logical, if true then compute median of errors, otherwise
#'   compute median absolute deviation of the errors
#'
#' @returns Double, computed statistic
compute_stat <- function(data, gamma, location = TRUE) {
  errors <- data - gamma
  error_location <- median(errors)
  if (location) {
    error_location
  } else {
    median(abs(errors - error_location))
  }
}


args <- OptionParser() |>
  add_option(
    c("-n", "--n"),
    type = "integer",
    default = 500,
    help = "Sample size"
  ) |>
  add_option(
    c("-g", "--gamma"),
    type = "double",
    default = 0.33,
    help = "Extreme value index"
  ) |>
  add_option(
    c("-p", "--p"),
    type = "integer",
    default = 0,
    help = "Exponent for the Lp-norm"
  ) |>
  add_option(
    c("-i", "--hurst"),
    type = "double",
    default = 0.1,
    help = "Hurst index"
  ) |>
  add_option(
    c("-s", "--statistic"),
    type = "logical",
    default = TRUE,
    help = "Compute either location or scatter"
  ) |>
  parse_args()

params <- tidyr::expand_grid(
  n = args$n,
  m = c(5, 10, 50, 100),
  k = round(n^(c(1:3) / 4)),
  gamma = args$gamma,
  p = args$p,
  h = args$hurst
)

stats <- params |>
  stringr::str_glue_data("data/n_{n}-m_{m}-k_{k}-gamma_{round(gamma, 2)}-p_{p}-h_{h}.csv") |>
  purrr::map(\(x) dplyr::pull(readr::read_csv(x, col_names = TRUE, col_types = "d"), 1)) |>
  purrr::map_dbl(\(x) compute_stat(x, args$gamma, location = args$statistic))


result <- params |>
  dplyr::mutate(stat = stats)
