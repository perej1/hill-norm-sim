# Plot realized paths of a process with the regularities used in simulations.
# We assume that two regularities (small and large) are given for the process.
source("globals.R")


# Parse arguments
args <- OptionParser() |>
  add_option(c("-s", "--seed"), type = "integer", default = 654) |>
  add_option(
    c("-p", "--process"), type = "character", default = "fbm",
    help = "Process to plot: fbm or poisson"
  ) |>
  add_option(
    c("-m", "--method"), type = "character", default = "riemann",
    help = "Method for the marked points: riemann or mc"
  ) |>
  parse_args()
set.seed(args$seed)

# Settings of the chosen process
process_settings <- params |>
  dplyr::filter(process == args$process)
if (nrow(process_settings) == 0) {
  err <- "Process {args$process} is not in the simulation settings."
  rlang::abort(stringr::str_glue(err))
}

if (!(args$method %in% unique(process_settings$method))) {
  err <- stringr::str_c("Method {args$method} is not in the simulation",
                        "settings for {args$process}", sep = " ")
  rlang::abort(stringr::str_glue(err))
}

m_shown <- 10
if (!(m_shown %in% params$m)) {
  rlang::abort(stringr::str_c(
    "Number of showed points must be one of the m",
    "values in the simulation settings",
    sep = " "
  ))
}


#' Realized path as a tibble for plotting
#'
#' @param paths Output of the simulator from make_simulator() with one path
#' @param process "fbm" or "poisson"
#'
#' @returns Tibble with columns time and value; for the Poisson process the
#'   values at the start of each constant piece (to be drawn as steps)
path_tibble <- function(paths, process) {
  switch(
    process,
    fbm = tibble::tibble(
      time = seq(0, 1, length.out = m_interval_ref + 1),
      value = as.vector(paths)
    ),
    poisson = {
      jumps <- paths[[1]]
      tibble::tibble(
        time = c(0, jumps, 1),
        value = c(0:length(jumps), length(jumps))
      )
    },
    rlang::abort(stringr::str_glue("Unknown process {process}."))
  )
}


# Simulate one path per regularity and evaluate it at m_shown points
r <- sort(unique(process_settings$r), decreasing = FALSE)
realized <- purrr::map(r, \(ri) {
  paths <- make_simulator(args$process, ri)(1)
  times <- eval_times(1, m_shown, args$method)
  list(
    line = path_tibble(paths, args$process) |>
      dplyr::mutate(regularity = ri),
    points = tibble::tibble(
      time = as.vector(times),
      value = as.vector(eval_paths(paths, times, args$process)),
      regularity = ri
    )
  )
})

as_regularity <- \(x) factor(x, levels = r, labels = c("small", "large"))
lines <- purrr::map(realized, "line") |>
  purrr::list_rbind() |>
  dplyr::mutate(regularity = as_regularity(regularity))
points <- purrr::map(realized, "points") |>
  purrr::list_rbind() |>
  dplyr::mutate(regularity = as_regularity(regularity))


# Plotting: continuous paths as lines, Poisson paths as steps
line_geom <- if (args$process == "fbm") geom_line else geom_step

ggplot(lines, aes(x = time, y = value)) +
  line_geom(aes(linetype = regularity, colour = regularity), alpha = 0.4) +
  scale_colour_manual(
    values = c("small" = "gray50", "large" = "black"),
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c("small" = 1, "large" = 2),
    guide = "none"
  ) +
  ggnewscale::new_scale_colour() +
  geom_point(data = points, aes(shape = regularity, colour = regularity)) +
  scale_colour_manual(
    values = c("small" = "red", "large" = "blue"),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c("small" = 19, "large" = 17),
    guide = "none"
  ) +
  xlab("Time") +
  ylab("Value") +
  theme_figure(9)
ggsave(stringr::str_glue("figures/paths-{args$process}-{args$method}.pdf"),
       width = 3, height = 2.3)
