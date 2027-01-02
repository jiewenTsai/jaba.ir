# jaba.graph

**Unified model DSL, graph intermediate representation (IR), GLLVAM exporter, and post-processing interface for the `jaba` ecosystem.**

Version: 0.8.1. Status: under active development (not yet on CRAN).

`jaba.graph` defines one declarative probabilistic model syntax (`jaba_model()`, `jaba_graph()`) and compiles it into a backend-agnostic graph IR shared by every inference engine in the **jaba Big 5** family: [`jaba.torch`](https://github.com/jiewenTsai/jaba.torch) / [`pyjaba`](https://github.com/jiewenTsai/pyjaba), [`jaba.nuts`](https://github.com/jiewenTsai/jaba.nuts), and [`jaba`](https://github.com/jiewenTsai/jaba).

## Key Features

- **Declarative Model DSL & Explicit Graph Actions (`jaba_model()`, `jaba_graph()`)**
  - Clean vectorized R syntax tailored for psychometric latent-variable modeling with composable pipe modifiers (`|> latent()`, `|> manifest()`, `|> fix()`, `|> tie()`, `|> ordered()`, `|> censor()`).
  - Explicit inference actions on graphs without cluttering model equations: `integrate_out()`, `profile_out()`, `condition_out()`, and `cut_from()`.
  - Unified `fit(g, method)` dispatcher with capability validation (`variational()`, `nuts()`, `gibbs()`, `ecm()`) and automatic multi-chain symmetry alignment (`graph_symmetries()`, `align_draws()`).
  - Strict mode (`strict = TRUE` by default): requires explicit `|> manifest()` on observed variables, closed lexical scope (`data` + `coords`), canonical R link functions, and `|> ordered()` on free cutpoints of `ordered_logistic()` / `ordered_probit()`.
- **5-Slot GLLVAM View & Binary Spec Exporter (`graph_gllvam_view()`, `graph_gllvam_spec()`)**
  - Certifies graphs into the canonical 3-layer GLLVAM structure (Layer 1 unit-level continuous/discrete latents, Layer 2 high-dimensional parameters, Layer 3 hyperparameters, plus observed outcomes and sparse Hessian edges).
  - Exports lossless Schema v1.0 JSON + Fortran-order binary `data.bin` directly consumed by `jaba.torch` and standalone Python `pyjaba`.
- **Psychometric Primitives & Dimensional Safety**
  - `|> ordered(axis = )` stick-breaking ascending transform with exact log-Jacobian for 1D/2D/3D cutpoints.
  - `|> fix(values)` and `|> fix(values, as_data = TRUE)` for anchor items, reference categories, and identification constraints.
  - `multi_normal(mu, sd = s, corr = R)` with `lkj_corr()`, `inv_wishart()`, `dirichlet()`, general $K$-component `mixture()`, `partial_credit()`, `ordered_logistic()`, `ordered_probit()`, 3PL and 4PL written out, `bernoulli(c + (d - c) * plogis(eta))`, and custom `loglik()`.
  - Smooth covariate curves via `smooth_basis()` and `smooth_curve()` across backends.
- **Unified Post-Processing Generics**
  - Consistent `coef()`, `vcov()`, `logLik()`, `predict()`, `simulate()`, `smooth_curve()`, `fit_worlds()`, `fit_values()`, and `fit_scores()` across fitted graphs.
- **Lightweight Pure-R Dependencies**
  - Requires R >= 4.4.0 and imports only `generics`, `graphics`, `splines`, `stats`, and `utils` (zero C++, `torch`, or `RTMB` compile dependency).

## Installation

```r
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.graph")
```

## Quick Start

```r
library(jaba.graph)

m <- jaba_model({
  a     ~ lognormal(0, 0.5, dim = J)
  b     ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> latent()
  eta   <- a[item] * (theta[person] - b[item])
  y     ~ bernoulli(logit = eta) |> manifest()
})

g <- jaba_graph(m, data)

# Fit the exact same graph across any Big 5 backend:
fit_vi   <- fit(g, jaba.torch::variational())          # PyTorch: the posterior as an optimisation problem
fit_nuts <- fit(g, jaba.nuts::nuts())                  # Stan (CmdStan)
fit_ecm  <- fit(g, jaba.rcpp::ecm())                       # Rcpp Gauss-Hermite ECM
fit_mcmc <- fit(g, jaba.rcpp::gibbs())                     # Rcpp blocked Gibbs fallback
```

## The `jaba` Big 5 Ecosystem

| Package | Language | Role |
|---|---|---|
| **[jaba.graph](https://github.com/jiewenTsai/jaba.graph)** | R | **This package.** Shared model DSL, `jaba_graph()`, 5-slot GLLVAM view/spec exporter, and post-processing generics. |
| **[pyjaba](https://github.com/jiewenTsai/pyjaba)** | Python | Standalone float64 PyTorch + SciPy 3-layer GLLVAM & MADL inference engine (`variational`), `jaba.graph`-compatible DSL, native `torch.nn.Module` API, and 5 extension registries. |
| **[jaba.torch](https://github.com/jiewenTsai/jaba.torch)** | R | Thin R bridge (`cmdstanr`-style) running a fork-safe persistent Python worker synced from `pyjaba` (`variational()`). |
| **[jaba.nuts](https://github.com/jiewenTsai/jaba.nuts)** | R | Writes a `jaba_graph()` as a Stan program (`stan_code()`) and samples it with CmdStan: `nuts()`. |
| **[jaba.rcpp](https://github.com/jiewenTsai/jaba.rcpp)** | R / Rcpp | `ecm()` (posterior mode, marginal or conditional maximum likelihood) and `gibbs()` in C++. |

## Theory

[THEORY.md](THEORY.md): the one optimisation problem behind the engines, where each engine looks for the answer, and what was checked.

## License

`jaba.graph` is free software under the GNU General Public License, version 3 or later (`GPL (>= 3)`); see [LICENSE.md](LICENSE.md). Copyright (C) 2026 Jie-Wen Tsai.
