#' Hill estimator for readily ordered data
#'
#' @param data_inc Double data vector in increasing order.
#' @param n Integer, sample size.
#' @param k Integer, threshold for tail observations.
#'
#' @returns Double, estimate of the extreme value index
estimate_gamma <- function(data_inc, n, k) {
  mean((log(data_inc[(n - k):n]) - log(data_inc[n - k]))[-1])
}


#' Simulate dense discretization from fractional Brownian motion path
#'
#' @param h Hurst index
#'
#' @returns Tibble with two columns, time points and values from the path
sim_fbm_path <- function(h) {
  if (h <= 0 | h >= 1) rlang::abort("Invalid Hurst index.")
  m <- 2^20 # Discretization level, number of increments
  
  # Autocovariance of unit-step fractional Gaussian noise, lags 0..n
  k <- 0:m
  gam <- 0.5 * (abs(k + 1)^(2 * h) - 2 * abs(k)^(2 * h) + abs(k - 1)^(2 * h))
  
  # Circulant embedding: eigenvalues via FFT (non-negative for fGn)
  lam <- Re(fft(c(gam, gam[m:2])))
  lam[lam < 0 & lam > -1e-10] <- 0
  if (any(lam < 0)) rlang::abort("Circulant embedding failed (negative eigenvalue).")
  
  z <- complex(real = rnorm(2 * m), imaginary = rnorm(2 * m))
  fgn <- Re(fft(sqrt(lam / (2 * m)) * z))[1:m] # unit-step fGn
  
  tibble::tibble(
    time = (0:m) / m,
    value = c(0L, cumsum(fgn * (1 / m)^h)) # rescale to step 1/m
  )
}


#' Simulate dense discretization from Poisson process
#'
#' @param lambda Rate
#'
#' @returns Tibble with two columns, time points and values from the path
sim_poisson_path <- function(lambda) {
  if (lambda <= 0) rlang::abort("Invalid rate.")
  m <- 2^20 # Discretization level, number of increments
  n <- m - 1
  incr <- rpois(m, lambda / m)
  tibble::tibble(
    time = (0:m) / m,
    value = c(0L, cumsum(incr))
  )
}


#' Sample points from a realization of a process
#'
#' @param path Tibble representing the realized path
#' @param n Number of sampled points
#'
#' @returns Tibble with two columns, first two columns represent the
#'   deterministic sampling and two last columns represent the random sampling
sample_path <- function(path, n) {
  m <- nrow(path) # Discretization level of the path
  rand <- sort(sample.int(m + 1, n + 1, replace = TRUE))
  
  tibble::tibble(
    t_rand = path$time[rand],
    value_rand = path$value[rand]
  )
}


n <- 2^2 + 1

# Test fbm
fbm_path <- sim_fbm_path(0.5)
fbm_sample <- sample_path(fbm_path, n)
plot(fbm_path$time, fbm_path$value, type = "l")
points(fbm_sample$t_rand, fbm_sample$value_rand, cex = 2,  pch = 16, col  = "blue")

# Test Poisson
poisson_path <- sim_poisson_path(5)
poisson_sample <- sample_path(poisson_path, n)
plot(poisson_path$time, poisson_path$value, type = "l")
points(poisson_sample$t_rand, poisson_sample$value_rand, cex = 2,  pch = 16, col  = "blue")
