# Somewhat globally used variables, functions and packages

# For argument parsing
library(optparse)

# For plotting
library(ggplot2)

# Simulation setting
params <- tidyr::expand_grid(
  n = 1000,
  m = c(3, 5, 11, 101),
  k = c(50, 200),
  gamma = c(0.2, 0.3, 1),
  p = 0:1,
  h = c(0.1, 0.9)
)

# Reference grid for the "true" norms, m_interval_ref + 1 points on [0,1]
m_interval_ref <- 2000
if (!all(m_interval_ref %% (unique(params$m) - 1) == 0)) {
  rlang::abort(stringr::str_glue("For all discretizations m one must have {m_interval_ref} %% (m - 1) == 0"))
}


fbm_chol <- function(h, m_interval) {
  if (h <= 0 || h >= 1) rlang::abort("Invalid Hurst index.")
  if (m_interval < 1) rlang::abort("Must have at least one interval.")
  
  t_grid <-seq(0, 1, length.out = m_interval + 1)[-1]
  cov_mat <- 0.5 * (outer(t_grid^(2 * h), t_grid^(2 * h), "+") -
                      abs(outer(t_grid, t_grid, "-"))^(2 * h))
  chol(cov_mat)
}


sim_fbm_paths <- function(n, chol_factor) {
  z <- matrix(stats::rnorm(n *  ncol(chol_factor)), nrow = n, byrow = FALSE)
  cbind(0, z %*% chol_factor)
}


sim_one_fbm_path <- function(h) {
  path <- sim_fbm_paths(1, fbm_chol(h, m_interval_ref))
  tibble::tibble(
    time = seq(0, 1, length.out = m_interval_ref + 1),
    value = as.vector(path)
  )
}


coarse_cols <- function(m) {
  seq(1, m_interval_ref + 1, by = m_interval_ref %/% (m - 1))
}


approx_norms <- function(paths, p) {
  if (p == 0) {
    apply(abs(paths), 1, max)
  } else {
    rowMeans(abs(paths)^p)^(1 / p)
  }
}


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
