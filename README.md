# jaba.ir

**Layer 1 frontend and intermediate representation (IR) for the `jaba` ecosystem (`jaba` / `jaba.torch`).**

`jaba.ir` provides a single, backend-agnostic embedded DSL, graph-level IR, parameter transform planner, and pure-R static sparse AST lowering layer shared across compute backends (R `torch` via [`jaba.torch`](https://github.com/jiewenTsai/jaba.torch) and `RTMB` via `jaba`).

## Features

- **Embedded Model DSL (`jaba_model()`, `dsl_translate()`)**
  - BUGS-like declarative syntax directly in R with `~` (stochastic) and `<-` (deterministic) statements.
  - Built-in support for `mixture()` (single-outcome and joint multi-outcome finite mixtures), standalone `loglik(expr)`, `cut()` modular boundaries, `flat()` / `half_flat()` improper priors, censoring, truncation, and link functions.
  - One-obvious-way normalization of distribution parameterizations and index ranges.
- **Graph IR & Layer Planning (`ir_compile()`, `ir_layer()`, `transform_plan()`)**
  - Topological sorting and strongly connected component checks (`scc_topo()`, `ir_topo_order()`).
  - Automatic separation of outer hyperparameters, latent random effects, discrete latent classes, and observed likelihood nodes (`ir_layer()`, `check_layers()`).
  - Unconstrained parameter transform planning (`transform_plan()`, `transform_values()`) for positive, bounded, simplex, and LKJ/correlation parameters.
- **Pure-R Static Sparse AST Lowering**
  - `ir_lower_linear()`, `ir_lower_scale()`, and `ir_lower_x()` lower affine/mixed-effects expressions to sparse index maps without runtime tape overhead.
- **Dual-Backend Contract**
  - `ir_validate()` and `ir_to_rtmb()` validate and emit backend-neutral structures with zero coupling to `torch` or `RTMB`.

## Installation

```r
# From R-universe (recommended)
install.packages("jaba.ir", repos = c("https://jiewentsai.r-universe.dev", "https://cloud.r-project.org"))

# Or from GitHub
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.ir")
```

Requires R (>= 4.4.0) with no compiled dependencies (imports only `stats` and `utils`).

## Ecosystem Architecture

```text
Layer 1: jaba.ir     — Embedded DSL, Graph IR, Transforms, Static AST Lowering
Layer 2: lumos    — Strict float64 R torch Primitives, Densities & Differentiable Posteriors
Layer 3: jaba.torch  — Pure R torch Inference Engine (ELGM, Quadrature, Laplace/Schur, GVA, Cut/SMI)
```

## License

GPL (>= 3)
