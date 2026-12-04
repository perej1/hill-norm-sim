source("globals.R")


#' Read simulation results and compute relative errors
#'
#' Reads the results for all m (and all given Hurst indices) of one setting.
#'
#' @param n Sample size (number of functions)
#' @param k Tail sample size
#' @param gamma Extreme value index
#' @param p Exponent for the Lp-norm, 0 means max norm
#' @param h Hurst index or a vector of Hurst indices
#'
#' @returns Tibble with the setting columns, hat, tilde,
#'   approx_error ((gamma_hat - gamma_tilde) / gamma)
#'   and true_error (gamma_tilde / gamma - 1)
read_results <- function(n, k, gamma, p, h) {
  m <- sort(unique(params$m), decreasing = FALSE)
  settings <- tidyr::expand_grid(
    n = n,
    m = m,
    k = k,
    gamma = gamma,
    p = p,
    h = h
  )
  file_name <- "data/n_{n}-m_{m}-k_{k}-gamma_{gamma}-p_{p}-h_{h}.csv"
  data_sets <- settings |>
    stringr::str_glue_data(file_name) |>
    purrr::map(\(x) readr::read_csv(x, col_names = TRUE, col_types = "dd"))

  settings |>
    dplyr::mutate(results = data_sets) |>
    tidyr::unnest(results) |>
    dplyr::mutate(
      approx_error = (hat - tilde) / gamma,
      true_error = tilde / gamma - 1
    )
}


#' Boxplots of the discretization error for one simulation setting
#'
#' Boxes show the relative discretization error
#' (gamma_hat - gamma_tilde) / gamma for each m. The red band shows the
#' quartiles of the relative true-norm error gamma_tilde / gamma - 1.
#'
#' @param n Sample size (number of functions)
#' @param k Tail sample size
#' @param gamma Extreme value index
#' @param p Exponent for the Lp-norm, 0 means max norm
#' @param h Hurst index
#' @param ylim Optional y-axis limits, to use the same axis in every panel
#'
#' @returns Nothing
plot_boxplot <- function(n, k, gamma, p, h, ylim  = NULL) {

  if (h == sort(unique(params$h), decreasing = FALSE)[1]) {
    colour <- "red"
    fill <- "tomato"
  } else {
    colour <- "blue"
    fill <- "deepskyblue"
  }

  # Read data and compute relative error
  sim_res <- read_results(n, k, gamma, p, h)

  # Plotting
  band <- sim_res |>
    dplyr::filter(m == max(m)) |> # m does not matter for true norm
    dplyr::summarise(
      q1 = quantile(true_error, 0.25),
      q3 = quantile(true_error, 0.75)
    )

  sim_res |>
    ggplot(aes(x = factor(m), y = approx_error)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = band$q1, ymax = band$q3,
             fill = "tomato", alpha = 0.25) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(colour = colour, fill = fill, alpha = 0.5) +
    scale_y_continuous(breaks = seq(-0.5, 0.75, by = 0.25)) +
    coord_cartesian(ylim = ylim) +
    xlab("Discretization level m") +
    ylab("Relative error") +
    theme_figure(9)

  fig_name <- "figures/real_vs_approx_n_{n}-k_{k}-gamma_{gamma}-p_{p}-h_{h}.pdf"
  ggsave(stringr::str_glue(fig_name), width = 3, height = 2.3)
}


#' Boxplots of the discretization error for both Hurst indices
#'
#' Boxes show the relative discretization error
#' (gamma_hat - gamma_tilde) / gamma for each m, side by side for the Hurst
#' indices in params.
#'
#' @param n Sample size (number of functions)
#' @param k Tail sample size
#' @param gamma Extreme value index
#' @param p Exponent for the Lp-norm, 0 means max norm
#' @param ylim Optional y-axis limits, to use the same axis in every panel
#'
#' @returns Nothing
plot_discretization <- function(n, k, gamma, p, ylim = NULL) {
  h_ord <- sort(unique(params$h), decreasing = FALSE)
  sim_res <- read_results(n, k, gamma, p, h_ord) |>
    dplyr::mutate(hurst = factor(
      h,
      levels = h_ord,
      labels = c("small", "large")
    ))

  sim_res |>
    ggplot(aes(x = factor(m), y = approx_error, colour = hurst, fill = hurst)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(alpha = 0.5) +
    scale_colour_manual(
      values = c("small" = "red", "large" = "blue"),
      guide = "none"
    ) +
    scale_fill_manual(
      values = c("small" = "tomato", "large" = "deepskyblue"),
      guide = "none"
    ) +
    scale_y_continuous(breaks = seq(-0.5, 0.75, by = 0.25)) +
    coord_cartesian(ylim = ylim) +
    xlab("Discretization level m") +
    ylab("Relative error") +
    theme_figure(9)
  fig_name <- "figures/discretization_n_{n}-k_{k}-gamma_{gamma}-p_{p}.pdf"
  ggsave(stringr::str_glue(fig_name), width = 3, height = 2.3)
}


# Plot a batch
params |>
  dplyr::select(-m) |>
  dplyr::distinct() |>
  dplyr::mutate(ylim = list(c(-0.5, 0.75))) |>
  purrr::pwalk(plot_boxplot)

params |>
  dplyr::select(-m, -h) |>
  dplyr::distinct() |>
  dplyr::mutate(ylim = list(c(-0.5, 0.75))) |>
  purrr::pwalk(plot_discretization)
