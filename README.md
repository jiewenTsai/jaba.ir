# jaba.ir

**Layer 1 DSL frontend and intermediate representation (IR) for the jaba packages (`jaba.rtmb`, `jaba.torch`, `jaba` and `jaba.code`).**

Status: under development. The interface may still change, the package is not on CRAN, and there is no paper describing it yet.

`jaba.ir` cleanly separates two compiler layers:
- **`jaba` DSL (Frontend)**: A PyMC/Stan-style vectorized R model language (`jaba_model()`, `dsl_set_inference()`, `dsl_translate()`) built around *"one obvious way, fail fast"*.
- **`jaba` IR (Middle-end)**: A backend-agnostic graph intermediate representation (`ir_compile()`, `ir_layer()`, `transform_plan()`, `ir_validate()`) shared across `jaba.rtmb` (`RTMB` + `anvl`), [`jaba.torch`](https://github.com/jiewenTsai/jaba.torch) (R `torch`) and `jaba` (Gibbs and ECM in C++).

## Features

- **One-Obvious-Way Embedded DSL (`jaba_model()`, `dsl_translate()`)**
  - Arbitrary-order composable pipes (`|> fix()`, `|> tie()`, `|> ordered()`, `|> cut()`, `|> censor()`, `|> quadrature()`, `|> grid()`, `|> laplace()`, `|> enumerate()`, `|> vi()`, `|> latent()`) with fail-fast duplicate and conflict detection.
  - Strict mode (`strict = TRUE`, default; legacy escape hatch `options(jaba.ir.strict = FALSE)`):
    - Explicit `observed = TRUE` on observed stochastic statements.
    - Closed lexical scope (`data` + `coords` only; no silent `.GlobalEnv` leakage).
    - Canonical R link functions (`plogis`, `pnorm`, `qlogis`, `qnorm`).
    - Required `|> ordered()` on free cutpoints of `ordered_logistic()` and `ordered_probit()`.
  - General $K$-component finite mixtures (`y ~ mixture(w, d1, ..., dK, observed = TRUE)` and joint `c(y, rt) ~ mixture(w, { ... }, ..., observed = TRUE)`) and custom `loglik()`. Your own functions are registered with `options(jaba.ir.custom_funs = list(name = f))`.
- **Psychometric Primitives & Dimensional Safety**
  - `|> ordered(axis = )`: stick-breaking ascending transform with exact log-Jacobian for 1D/2D/3D cutpoints.
  - `|> tie(map)`: equality constraints composable with `|> fix()` and `|> ordered()`, lowering to one canonical free parameter per constraint group (zero prior double-counting).
  - `|> fix(values)`: elements held at given values are constants, not data for the parameters of their prior. `|> fix(values, as_data = TRUE)` counts them as data, for known values from the same population, such as the abilities of anchor persons. `dsl_translate()` returns in `held` which elements are fixed, whether they count and for which parameters.
  - `multi_normal(mu, sd = s, corr = R)`: direct covariance construction from `lkj_corr()` and SD vectors.
  - Bounds (`lower =`, `upper =`) as one number, one per element, or one per row or column. `fix()` outside the range of the prior, and rounding of a continuous unknown (`round()`, `as.integer()`, `%%`), stop with the names.
  - PyMC-style named dimensions and `coords` (`dim = c("person", "item")` or `dim = c(person = N, item = J)`) with named-axis 2D/3D broadcasting.
  - 3D parameter arrays (`cut[item, , group]`), multi-variable `enumerate()` (Multilevel LCA), and first-order discrete Markov chains `markov(init, trans, dim = c(N, T)) |> enumerate()` (LTA / HMM).
- **Smooth curves of a covariate (`smooth_basis()`, `smooth_curve()`)**
  - `smooth_basis(age)` gives two pieces of data, a straight line and bends. In the model the curve is `slope * line + wiggle %*% w` with `w ~ normal(0, curve_sd, dim = K) |> laplace()`, and the data decide how much it bends.
  - `smooth_curve(fit, basis)` gives the curve with its band, for fits of `jaba`, `jaba.torch` and `jaba.rtmb`. See `?smooth_basis`.
- **Model–Inference Decoupling**
  - Declare algorithm-agnostic latent variables with `|> latent()` and assign or switch strategies via `dsl_set_inference(model, ...)` or `dsl_translate(..., inference = list(...))`.
- **Graph IR, Layer Planning & Static AST Lowering**
  - Topological sorting, SCC checks, unconstrained transforms (`identity`, `log`, `logit`, `simplex`, `ordered`, `pd`). The unused static sparse AST lowering (`ir_lower_*()`) was archived to `jaba.torch-legacy` in 0.2.1.
  - Does not import `torch` or `RTMB` (imports only `graphics`, `splines`, `stats` and `utils`; requires R >= 4.4.0). The few functions that evaluate log densities in R read the density and function tables of jaba.rtmb when that package is loaded.

## Installation

```r
# From R-universe (recommended)
install.packages("jaba.ir", repos = c("https://jiewentsai.r-universe.dev", "https://cloud.r-project.org"))

# Or from GitHub
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.ir")
```

## Related packages

| Package | What it does |
|---|---|
| jaba.ir | This package. The model language `jaba_model()`, the graph intermediate representation, the transforms and the declaration-level graph plan. Every other package reads it |
| jaba.rtmb | The RTMB engine: each unknown gets its own integration method (quadrature, grid, sum, Laplace); the outer layer is fitted by ML, ELGM or MCMC |
| jaba.torch | The R torch engine. Writes a model as a lumos functional model: MML, MAP, Laplace, variational inference and sampling |
| lumos | Float64 torch primitives, bijectors, quadrature and batched engines under jaba.torch |
| jaba | Conditional updates planned from the graph: Gibbs sampling and ECM, with a C++ core |
| jaba.code | Writes a jaba model's sampler or ECM as plain R code; the message graph and the rules can be edited |
| libjaba | Header-only C++ core (Polya-Gamma, truncated normal, ordinal responses, elementary symmetric functions) that jaba links to |

## License

jaba.ir is free software under the GNU General Public License, version 3 or later (GPL (>= 3)); see [LICENSE.md](LICENSE.md). Copyright (C) 2026 Jie-Wen Tsai.
