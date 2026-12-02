source("globals.R")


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

  # Read data and compute relative error
  m <- sort(unique(params$m), decreasing = FALSE)
  settings <- tidyr::expand_grid(
    n = n,
    m = m,
    k = k,
    gamma = gamma,
    p = p,
    h = h
  )
  data_sets <- settings |>
    stringr::str_glue_data("data/n_{n}-m_{m}-k_{k}-gamma_{gamma}-p_{p}-h_{h}.csv") |>
    purrr::map(\(x) readr::read_csv(x, col_names = TRUE, col_types = "dd"))

  sim_res <- settings |>
    dplyr::mutate(results = data_sets) |>
    tidyr::unnest(results) |>
    dplyr::mutate(
      approx_error = (hat - tilde) / gamma,
      true_error = tilde / gamma - 1
    )

  # Plotting
  band <- sim_res |>
    dplyr::filter(m == max(m)) |> # m does not matter for true norm
    dplyr::summarise(
      q1 = quantile(true_error, 0.25),
      q3 = quantile(true_error, 0.75)
    )

  sim_res |>
    ggplot(aes(x = factor(m), y = approx_error)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = band$q1, ymax = band$q3, fill = "tomato", alpha = 0.25) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(colour = "blue", fill = "deepskyblue", alpha = 0.5) +
    scale_y_continuous(breaks = seq(-0.5, 0.75, by = 0.25)) +
    coord_cartesian(ylim = ylim) +
    xlab("Discretization level m") +
    ylab("Relative error") +
    theme_figure(9)
  ggsave(stringr::str_glue("figures/n_{n}-k_{k}-gamma_{gamma}-p_{p}-h_{h}.pdf"), width = 3, height = 2.3)
}

# Plot a batch
params |>
  dplyr::select(-m) |>
  dplyr::distinct() |>
  dplyr::mutate(ylim = list(c(-0.5, 0.75))) |>
  purrr::pwalk(plot_boxplot)
