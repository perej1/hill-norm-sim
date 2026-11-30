library(ggplot2)
source("functions.R")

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
    type = "character",
    default = "location",
    help = "Compute either location or scatter"
  ) |>
  parse_args()

args

params <- tidyr::expand_grid(
  n = args$n,
  m = c(5, 10, 50, 100),
  k = round(n^(c(1:3) / 4)),
  gamma = args$gamma,
  p = args$p,
  h = args$hurst
)

data_sets <- params |>
  stringr::str_glue_data("data/n_{n}-m_{m}-k_{k}-gamma_{round(gamma, 2)}-p_{p}-h_{h}.csv") |>
  purrr::map(\(x) readr::read_csv(x, col_names = TRUE, col_types = "d"))

length(data_sets)
nrow(params)
