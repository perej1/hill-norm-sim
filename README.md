# hill-norm-sim

Simulations for the Hill estimator computed from approximated $L^p$-norms.

In practice, functional observations are only seen on a finite grid, so their
norms have to be approximated before the extreme value index of the norms can be
estimated. This repository studies how much that approximation affects the Hill
estimator.


## Model

The observations are random functions of the form

$$X_i(t) = R_i \, Y_i(t), \qquad t \in [0, 1], \quad i = 1, \dots, n,$$

where

- $R_i$ is Pareto-distributed with extreme value index $\gamma > 0$,
- $Y_i$ is a fractional Brownian motion (fBm) with Hurst index $H$, independent
  of $R_i$.

The extreme value index of $\lVert X_i \rVert_p = R_i \lVert Y_i \rVert_p$ is
$\gamma$ (inherited from $R_i$). It is estimated with the Hill estimator from
the $k$ largest approximated norms or "true" norms:

- Hill estimator $\hat\gamma$ with approximations: norms are approximated by
  Riemann sums on an equally spaced grid with $m$ points, $t_j = j / m$, $j = 0,
  \dots, m - 1$:

  $$\lVert x \rVert_p \approx \Bigl(\frac{1}{m} \sum_{j=0}^{m-1} \lvert x(t_j)
  \rvert^p\Bigr)^{1/p}, \qquad \lVert x \rVert_\infty \approx \max_j \lvert
  x(t_j) \rvert.$$

- Hill estimator $\tilde\gamma$ with true observations: "true" norms, computed
  in the same way on a fine reference grid with `m_interval_ref` points
  (2000 by default).

Every coarse grid is a subset of the reference grid, and $\hat\gamma$ and
$\tilde\gamma$ are computed from the same paths and the same $R_i$. The total
error therefore splits into two parts,

$$\hat\gamma - \gamma = \underbrace{(\hat\gamma -
\tilde\gamma)}_{\text{discretization error}}
+ \underbrace{(\tilde\gamma - \gamma)}_{\text{true-norm error}},$$

and the simulations show settings where either part dominates.


## Repository structure

| File | Purpose |
|---|---|
| `globals.R` | Simulation settings (`params`), reference grid size, fBm simulation, grid and norm helpers, ggplot2 theme |
| `simulate.R` | Runs the simulations and writes the estimates to `data/` |
| `visualize.R` | Draws boxplots of the discretization error for each setting into `figures/` |
| `plot-fbm.R` | Plots one fBm path for each Hurst index, with the points of one coarse grid marked |
| `renv.lock` | Package versions used (R 4.6.2) |

## Setup

The project uses [renv](https://rstudio.github.io/renv/). In R, from the
repository root:

```r
renv::restore()
```

The output folders are not tracked by git, so create them before running the
scripts:

```sh
mkdir data
mkdir figures
```


## Usage

Run the scripts from the repository root.

```sh
# Simulations: one CSV file per setting into data/
Rscript simulate.R --seed 123 --num_rep 1000

# Boxplots: one PDF per setting into figures/
Rscript visualize.R

# Example fBm paths: figures/hurst.pdf
Rscript plot-fbm.R --seed 666
```

`simulate.R` options:

| Option | Default | Description |
|---|---|---|
| `-s`, `--seed` | 123 | Random seed |
| `-r`, `--num_rep` | 1000 | Number of replications per setting |


## Simulation settings

The settings are defined by `params` in `globals.R`:

| Parameter | Values | Meaning |
|---|---|---|
| `n` | 1000 | Sample size (number of functions) |
| `m` | 4, 10, 100 | Number of grid points used for $\hat\gamma$ |
| `k` | 50, 200 | Tail sample size of the Hill estimator |
| `gamma` | 0.2, 0.3, 1 | Extreme value index $\gamma$ |
| `p` | 0, 1 | Norm: 0 is the sup-norm, 1 is the $L^1$-norm |
| `h` | 0.1, 0.9 | Hurst index $H$ |

`m` must divide `m_interval_ref`, so that each coarse grid is a subset of the reference
grid; `globals.R` checks this.

## Output

`simulate.R` writes one file per setting,

```
data/n_{n}-m_{m}-k_{k}-gamma_{gamma}-p_{p}-h_{h}.csv
```

with `num_rep` rows and two columns:

| Column | Description |
|---|---|
| `hat` | $\hat\gamma$, Hill estimate with norms on the grid with $m$ points |
| `tilde` | $\tilde\gamma$, Hill estimate with norms on the reference grid |

Within a replication, `tilde` is the same for every `m`, because all grids use
the same paths. The same random numbers are also shared across `k`, `gamma` and
`p`, so estimates from different settings are dependent.

`visualize.R` writes one figure per setting except `m`,

```
figures/n_{n}-k_{k}-gamma_{gamma}-p_{p}-h_{h}.pdf
```

The boxes show the relative discretization error $(\hat\gamma - \tilde\gamma) /
\gamma$ for each `m`, and the shaded band shows the quartiles of the relative
true-norm error $\tilde\gamma / \gamma - 1$. All figures share the y-axis limits
$[-0.5, 0.75]$.

## AI Acknowledgement

Claude Opus 5.5 has been used for ideation of the simulation settings, for
initialization of the documentation, and for a bug sanity check.