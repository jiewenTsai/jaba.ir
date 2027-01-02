# Which method

`fit(g, method)` takes one of four methods. All read the same graph `g <- jaba_graph(model, data)`. The times are from
runs on 2027-01-02, one CPU thread (`nuts()`: two): a 2PL model with 1000 persons and 5 items (LSAT7), unless another
model is named.

| Method | What it returns | Read this before you trust it | Time seen | Confirm with another method when |
|---|---|---|---|---|
| `ecm()` (jaba.rcpp) | `ecm("ml")`: the maximum likelihood estimate. `ecm()`: the posterior mode. Latent variables are integrated out by quadrature. Standard errors from the observed information. | `f$converged` (also in the first line of `print(f)`). `f$grid_gap`: the change of the objective on a finer grid; above 0.1 gives a warning. With latent classes: "the highest value was reached by k of 10 starts". | 0.3 to 0.5 s. CFA, 3 factors, 301 persons: 16 s. DINA, 1000 persons: 40 s. | only one start reached the highest value (use `starts = 50`); a warning about a coarse grid or a bound. |
| `variational(parameters = "point")` (jaba.torch) | The same posterior mode as `ecm()`, with sds from the curvature. With `prior = FALSE`: the maximum likelihood estimate, as `ecm("ml")`; `logLik()`, `AIC()`, `BIC()`, `anova()` then work. | The last line of `print(f)`: "converged, 0.00 sd from the optimum". `f$converged`. `f$diagnostics$nodes_fit`: `TRUE` when the quadrature nodes cover the latent variable of every unit (absent when no nodes are used). | 0.2 s. The same CFA: 2 s. | the message "At a bound of its range, without a standard error" appears; you need intervals of a small sample (use a full posterior). |
| `variational()`, that is `parameters = "normal"` | An approximation of the posterior, layer by layer: the latent variables of the units exactly (integrated out), the shared parameters by a normal distribution, the sds of priors exactly (a grid or weighted points). `print(f)` says which layer got what. | "converged, 0.00 sd from the mode". **The warning "The posterior of `a` is far from normal: ... compare them with nuts()".** `f$diagnostics$not_normal_by`: the distance from a normal posterior; the warning comes above 0.33 (the limit in the source of pyjaba). `f$diagnostics$nodes_fit`. | 1.9 s. Logistic regression with 30 group effects: 2.6 s. With an `lkj_corr()` prior, 25 groups: 25 s. | the warning appears; always for a final report of a small sample, with `nuts()`. |
| `gibbs()` (jaba.rcpp) | Draws from the posterior, exact in the limit of long chains. 4 chains. | R-hat and effective draws: `posterior::summarise_draws(posterior::as_draws(f))`; aim at R-hat below 1.01 and 400 effective draws of the worst parameter. Warnings name variables that move slowly. | 19 s for 4 x 1500 sweeps; one slope still had R-hat 1.06 and 68 effective draws. | a parameter stays below 400 effective draws after a longer run: use `nuts()`. |
| `nuts()` (jaba.nuts) | Draws from the posterior by the No-U-Turn sampler on a Stan program; exact in the same sense. The reference of the family. | `nuts_diagnostics(f)`: `divergent` and `max_treedepth_hits` (both should be 0), `max_rhat`, `min_ess_bulk`, `min_ess_tail`. A message says how many `draws` give 400 effective draws. | 22 s with the defaults. A new model is compiled once; small models took about 10 s with the compilation. | divergent transitions stay after a higher `adapt_delta`: then look at the model again. |

What agreed in these runs. `ecm()` and `variational(parameters = "point")` gave the same estimates (largest difference
0.00001) and, with maximum likelihood, the same `logLik()` in every model of `COMING_FROM.md`. The posterior means of
`variational()`, `gibbs()` and `nuts()` for the 2PL differed by at most 0.07 (`a[3]`: 1.71, 1.70, 1.76), with
`not_normal_by` 0.27 and no warning. In a 2PL with 150 persons the warning came: the mean of `b[2]` was 1.19 (sd 0.39)
where `nuts()` gave 1.26 (sd 0.51). Take the warning at its word.

A short rule: `ecm("ml")` or `variational(parameters = "point", prior = FALSE)` for what lavaan and mirt report;
`variational()` for a posterior in seconds; `nuts()` to confirm it, and for anything the others refuse.
When the answers read both a latent class and a continuous latent variable (mixture Rasch, growth mixture), take `variational()`:
one start of `ecm()` took 38 s for a mixture Rasch model.

## What the engines refuse, and where to go instead

Each line was seen as a message of a small fit.

- A random effect that the model does not mark: write `u ~ normal(0, sigma, dim = G) |> latent()`. No method then needs
  `integrate_out(u)`. Without the mark `ecm()` and `variational()` stop and print that line; `gibbs()` and `nuts()` need nothing. In
  `variational()` random effects need no mark when another variable with one value per unit, such as `theta`, is `latent()`. When the
  random effect is the only such variable, mark it with `|> latent()`.
- `ar1()` or `random_walk()` as a latent variable or as data: refused by `ecm()`, `gibbs()` and `variational()`; use `nuts()`. A `markov()`
  chain ran in `nuts()` only, with `dim = c(N, T)`.
- `lkj_corr()`: refused by `ecm()` and `gibbs()`. Give the covariance matrix an `inv_wishart()` prior, or use
  `variational()` (correlations of latent variables) or `nuts()`.
- A density that is not smooth (`double_exponential()`, `asymmetric_laplace()`, a `uniform()` with an unknown end):
  refused by `variational()`; use `gibbs()` or `nuts()`. `ecm()` runs the first two with a warning about kinks.
- `loglik()` and `mixture()`: refused by `ecm()` and `gibbs()`; use `variational()` or `nuts()`, or write the class as
  `z ~ categorical(w) |> enumerate()`.
- `|> tie()`: refused by `ecm()`, `gibbs()` and `variational()`; use `nuts()`, or give the shared elements one index in
  the data.
- Bounds: `variational()` takes `normal(m, s, lower = 0)` and `normal(m, s, lower = a, upper = b)` with two finite numbers, and
  refuses every other bound. Use `uniform(a, b)`, or another method.
- A covariance matrix per group, `inv_wishart(dim = G)`: no method takes it. `jaba_graph()` stops and prints a form that runs in
  all four; three factors are in `COMING_FROM.md`, 'Two groups'.
- `logLik()` needs a maximum and stops after `gibbs()` and `nuts()`; `AIC()` and `anova()` stop after `variational()` with
  its default. `loo::loo()` works after `gibbs()`, and after `nuts()` for the models that `gibbs()` takes. `?distributions` has the whole table.
