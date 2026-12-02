# Globally used variables, functions and packages

# For plotting
library(ggplot2)

# For argument parsing
library(optparse)


# Simulation setting
params <- tidyr::expand_grid(
  n = 500,
  m = c(5, 10, 100),
  k = c(20, 100),
  gamma = c(0.3, 1),
  p = 0:1,
  h = c(0.1, 0.9)
)


#' Simulate discretization from fractional Brownian motion path
#'
#' @param h Hurst index
#'
#' @returns Tibble with two columns, time points and values from the path
sim_fbm_path <- function(h, m) {
  if (h <= 0 || h >= 1) rlang::abort("Invalid Hurst index.")
  if (m < 2) rlang::abort("Discretization must be 2 or larger.")

  t_grid <- seq(0, 1, length.out = m)[-1]

  cov_mat <- 0.5 * (outer(t_grid^(2 * h), t_grid^(2 * h), "+") -
                      abs(outer(t_grid, t_grid, "-"))^(2 * h))

  tibble::tibble(
    time = c(0, t_grid),
    value = c(0, mvtnorm::rmvnorm(1, sigma = cov_mat))
  )
}


#' My theme for ggplotting
#'
#' @param base_size Base font size
#'
#' @returns Theme object
theme_figure <- function(base_size = 9) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major = element_line(colour = "grey80", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.text = element_text(colour = "black", size = rel(1)),
      axis.title = element_text(colour = "black", size = rel(1)),
      strip.text = element_text(colour = "black", size = rel(1))
    )
}
