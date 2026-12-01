# Plot fBm with Hurst indices used in simulations.
# We assume that two Hurst indices  (small and large) are given.
library(ggplot2)
source("globals.R")


theme_figure <- function(base_size = 9) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major = element_line(colour = "grey80", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.text = element_text(colour = "black", size = rel(1)),
      axis.title = element_text(colour = "black", size = rel(1)),
      strip.text = element_text(colour = "black", size = rel(1)),
      plot.margin = margin(3, 5, 3, 3)
    )
}


# Parse arguments
args <- OptionParser() |>
  add_option(c("-s", "--seed"), type = "integer", default = 666) |>
  parse_args()
set.seed(args$seed)


# Simulate paths and make discretization with m = 10
h <- sort(unique(params$h), decreasing = FALSE)
paths <- purrr::map(
  h,
  \(hi) sim_fbm_path(hi, 1000) |> dplyr::mutate(hurst = hi)
) |>
  purrr::list_rbind() |>
  dplyr::mutate(point = dplyr::if_else((dplyr::row_number() - 1) %% 100 == 0, "yes", "no")) |>
  dplyr::mutate(hurst = factor(hurst, levels = h, labels = c("small", "large")))


# Plotting
ggplot(paths, aes(x = time, y = value)) +
  geom_line(aes(linetype = hurst, linewidth = hurst), alpha = 0.4) +
  geom_point(size = 3, aes(alpha = point, shape = hurst)) +
  scale_linetype_manual(values = c("small" = 1, "large" = 2), guide = "none") +
  scale_linewidth_manual(values = c("small" = 0.5, "large" = 1.2), guide = "none") +
  scale_alpha_manual(values = c("yes" = 1, "no" = 0), guide = "none") +
  scale_shape_manual(values = c("small" = 19, "large" = 17), guide = "none") +
  xlab("Time") +
  ylab("Value") +
  theme_figure(12)
ggsave("figures/hurst.pdf", dpi = 1000)
