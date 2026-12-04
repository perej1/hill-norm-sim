source("globals.R")


#' Read simulation results and compute relative errors
#'
#' Reads the results for all m (and all given regularities) of one setting.
#'
#' @param process "fbm" or "poisson"
#' @param method "riemann" or "mc"
#' @param n Sample size (number of functions)
#' @param k Tail sample size
#' @param gamma Extreme value index
#' @param p Exponent for the Lp-norm, 0 means max norm
#' @param r Regularity or a vector of regularities
#'
#' @returns Tibble with the setting columns, hat, tilde,
#'   approx_error ((gamma_hat - gamma_tilde) / gamma)
#'   and true_error (gamma_tilde / gamma - 1)
read_results <- function(process, method, n, k, gamma, p, r) {
  m <- sort(unique(params$m), decreasing = FALSE)
  settings <- tidyr::expand_grid(
    process = process,
    method = method,
    n = n,
    m = m,
    k = k,
    gamma = gamma,
    p = p,
    r = r
  )
  file_name <- stringr::str_c("data/{process}-{method}-n_{n}-m_{m}",
                              "-k_{k}-gamma_{gamma}-p_{p}-r_{r}.csv")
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


#' Regularities of a process in increasing order
#'
#' @param process_type "fbm" or "poisson"
#'
#' @returns Vector of regularities
process_r <- function(process_type) {
  params |>
    dplyr::filter(process == process_type) |>
    dplyr::pull(r) |>
    unique() |>
    sort(decreasing = FALSE)
}


#' Boxplots of the approximation error against the true-norm error
#'
#' Boxes show the relative approximation error
#' (gamma_hat - gamma_tilde) / gamma for each m. The grey band shows the
#' quartiles of the relative true-norm error gamma_tilde / gamma - 1.
#'
#' @param process "fbm" or "poisson"
#' @param method "riemann" or "mc"
#' @param n Sample size (number of functions)
#' @param k Tail sample size
#' @param gamma Extreme value index
#' @param p Exponent for the Lp-norm, 0 means max norm
#' @param r Regularity: Hurst index (fbm) or rate (poisson)
#' @param ylim Optional y-axis limits, to use the same axis in every panel
#'
#' @returns Nothing
plot_boxplot <- function(process, method, n, k, gamma, p, r, ylim = NULL) {

  if (r == process_r(process)[1]) {
    colour <- "red"
    fill <- "tomato"
  } else {
    colour <- "blue"
    fill <- "deepskyblue"
  }

  # Read data and compute relative error
  sim_res <- read_results(process, method, n, k, gamma, p, r)

  # Plotting
  band <- sim_res |>
    dplyr::filter(m == max(m)) |> # m does not matter for true norm
    dplyr::summarise(
      q1 = quantile(true_error, 0.25, na.rm = TRUE),
      q3 = quantile(true_error, 0.75, na.rm = TRUE)
    )

  sim_res |>
    ggplot(aes(x = factor(m), y = approx_error)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = band$q1, ymax = band$q3,
             fill = "gray50", alpha = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(colour = colour, fill = fill, alpha = 0.5, na.rm = TRUE) +
    scale_y_continuous(breaks = seq(-0.5, 0.75, by = 0.25)) +
    coord_cartesian(ylim = ylim) +
    xlab("Number of points m") +
    ylab("Relative error") +
    theme_figure(9)

  fig_name <- stringr::str_c("figures/real_vs_approx_{process}-{method}-n_{n}",
                             "-k_{k}-gamma_{gamma}-p_{p}-r_{r}.pdf")
  ggsave(stringr::str_glue(fig_name), width = 3, height = 2.3)
}


#' Boxplots of the approximation error for both regularities
#'
#' Boxes show the relative approximation error
#' (gamma_hat - gamma_tilde) / gamma for each m, side by side for the two
#' regularities of the process in params.
#'
#' @param process "fbm" or "poisson"
#' @param method "riemann" or "mc"
#' @param n Sample size (number of functions)
#' @param k Tail sample size
#' @param gamma Extreme value index
#' @param p Exponent for the Lp-norm, 0 means max norm
#' @param ylim Optional y-axis limits, to use the same axis in every panel
#'
#' @returns Nothing
plot_discretization <- function(process, method, n, k, gamma, p, ylim = NULL) {
  r_ord <- process_r(process)
  sim_res <- read_results(process, method, n, k, gamma, p, r_ord) |>
    dplyr::mutate(regularity = factor(
      r,
      levels = r_ord,
      labels = c("small", "large")
    ))

  sim_res |>
    ggplot(aes(
      x = factor(m),
      y = approx_error,
      colour = regularity,
      fill = regularity
    )) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_boxplot(alpha = 0.5, na.rm = TRUE) +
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
    xlab("Number of points m") +
    ylab("Relative error") +
    theme_figure(9)
  fig_name <- stringr::str_c("figures/discretization_{process}-{method}-n_{n}",
                             "-k_{k}-gamma_{gamma}-p_{p}.pdf")
  ggsave(stringr::str_glue(fig_name), width = 3, height = 2.3)
}


# Plot a batch
params |>
  dplyr::select(-m) |>
  dplyr::distinct() |>
  dplyr::mutate(ylim = list(c(-0.5, 0.75))) |>
  purrr::pwalk(plot_boxplot)

params |>
  dplyr::select(-m, -r) |>
  dplyr::distinct() |>
  dplyr::mutate(ylim = list(c(-0.5, 0.75))) |>
  purrr::pwalk(plot_discretization)
