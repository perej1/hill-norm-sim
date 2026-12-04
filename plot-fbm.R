# Plot fBm with Hurst indices used in simulations.
# We assume that two Hurst indices (small and large) are given.
source("globals.R")


# Parse arguments
args <- OptionParser() |>
  add_option(c("-s", "--seed"), type = "integer", default = 654) |>
  parse_args()
set.seed(args$seed)

m_shown <- 10
if (!(m_shown %in% params$m)) {
  rlang::abort(stringr::str_c(
    "Number of showed points must be one of the m",
    "values in the simulation settings",
    sep = " "
  ))
}

# Simulate paths and mark m_shown equally spaced points
h <- sort(unique(params$h), decreasing = FALSE)
paths <- purrr::map(
  h,
  \(hi) sim_one_fbm_path(hi) |> dplyr::mutate(hurst = hi)
) |>
  purrr::list_rbind() |>
  dplyr::mutate(
    point = dplyr::if_else(
      dplyr::row_number() %in% coarse_cols(m_shown),
      "yes",
      "no"
    ),
    .by = hurst
  ) |>
  dplyr::mutate(hurst = factor(hurst, levels = h, labels = c("small", "large")))


# Plotting
ggplot(paths, aes(x = time, y = value)) +
  geom_line(aes(linetype = hurst, colour = hurst), alpha = 0.4) +
  scale_colour_manual(
    values = c("small" = "gray50", "large" = "black"),
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c("small" = 1, "large" = 2),
    guide = "none"
  ) +
  ggnewscale::new_scale_colour() +
  geom_point(aes(alpha = point, shape = hurst, colour = hurst)) +
  scale_colour_manual(
    values = c("small" = "red", "large" = "blue"),
    guide = "none"
  ) +
  scale_alpha_manual(
    values = c("yes" = 1, "no" = 0),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c("small" = 19, "large" = 17),
    guide = "none"
  ) +
  xlab("Time") +
  ylab("Value") +
  theme_figure(9)
ggsave("figures/hurst.pdf", width = 3, height = 2.3)
