library(ggplot2)
source("globals.R")

n <- 10
k <- 3
gamma <- 0.3
p <- 1
h <- 0.1
plot_boxplot <- function(n, k, gamma, p) {

  # Read data and compute relative error
  m <- sort(unique(params$m), decreasing = FALSE)
  h <- sort(unique(params$h), decreasing = FALSE)
  params <- tidyr::expand_grid(
    n = n,
    m = m,
    k = k,
    gamma = gamma,
    p = p,
    h = h
  )
  data_sets <- params |>
    stringr::str_glue_data("dummy-data/n_{n}-m_{m}-k_{k}-gamma_{gamma}-p_{p}-h_{h}.csv") |>
    purrr::map(\(x) readr::read_csv(x, col_names = TRUE, col_types = "dd"))

  sim_res <- params |>
    dplyr::mutate(results = data_sets) |>
    tidyr::unnest(results) |>
    tidyr::pivot_longer(c(generating, pnorm), names_to = "quantity", values_to = "hill") |>
    dplyr::mutate(relative_err = hill / gamma - 1)

  # Plotting
  band <- sim_res |>
    dplyr::filter(quantity == "generating") |>
    dplyr::summarise(
      q1 = quantile(relative_err, 0.25),
      q3 = quantile(relative_err, 0.75)
    )
  
  sim_res |>
    dplyr::filter(quantity == "pnorm") |>
    ggplot(aes(x = factor(m), y = relative_err, fill = factor(h), color = factor(h))) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = band$q1, ymax = band$q3, fill = "grey90") +
    geom_hline(yintercept = 0) +
    geom_boxplot(alpha = 0.5) +
    scale_color_manual(values = c("0.9" = "blue", "0.1" = "red")) +
    scale_fill_manual(values = c("0.9" = "deepskyblue", "0.1" = "hotpink")) +
    xlab("Discretization level m") +
    ylab("Relative error") +
    theme_figure(12)
}
