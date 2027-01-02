# jaba.graph (development version)

- **`jaba_graph()` checks the whole model.** A wrong size, an unknown name or a form that the language does not take stops there, and no
  longer at `fit()`. A variable that no data read (a prediction) stops there too.
- `inv_wishart()`, `wishart()` and `lkj_corr()` with a group dimension stop with a form that runs in all four engines: the variables one
  after the other, as regressions, with numbers for each group. `COMING_FROM.md`, 'Two groups', has it for three factors.
- A random effect without a mark: `ecm()` and `variational()` print the line of the model with `|> latent()`. With the mark no engine
  needs `integrate_out(u)`.
- **`grid(nodes = )` is gone**, because no engine read positions: `grid(n_points = 61)` in `ecm(integral = )`. `|> grid()` in a model takes no
  argument.
- `ar1()` and `random_walk()` can be data: `y ~ ar1(rho, s, dim = T) |> manifest()`, for `nuts()`. Missing values in such a series stop.
- For `variational()`: `normal(m, s, lower = a, upper = b)` as the prior of a parameter; `exponential()` and `inv_gamma()` as data, which stopped
  with `no such index at level 1`; `ordered()`, `fix()` and `lower = 0` also after `profile_out()`.
- The messages of `variational()` say which bound, modifier or distribution it does not take and what to write; a response that belongs to
  no person, a covariance matrix that changes from unit to unit, and a lower bound that is not below the upper one no longer reach Python.
- The note on `fix()` is printed only when the prior of the fixed elements has unknown parameters, and once.
- **The names of items and persons stand beside the numbers.** `summary()` and `predict(f, type = "theta")` have a last column `label` when
  the data have names: `a[1]  Item.2`. It prints next to `par`. `jaba_data()` puts the ids on its index columns, so they stay after
  `c(jaba_data(Y), list(grp = grp))`; `coords = list(item = )` gives them too. Names, `coef()`, `vcov()` and `confint()` do not change. Printing long
  data shows how the items were numbered. `coords` that nothing in the model uses, or of the wrong length, stop with a message; they were ignored.
  An index column that you number again loses its labels.
- **A quantity of a `<-` line is a row of `summary()`:** `summary(f, pars = c("a", "ab"))` gives its estimate, sd and limits after every
  engine, from all draws or by the delta method. `confint(f, c("a", "ab"))` takes both in one call, and `confint(f, "ab")` works after
  `ecm()` when an index is a factor. `posterior::as_draws(f, pars = "ab")` computes it at every draw.
- **Curves with an interval:** `predict(f, newdata = list(person = 1, item = 3), at = list(theta = seq(-4, 4, 0.1)))` gives `theta`, `mean`,
  `lower`, `upper` after every engine.
- The rows of `predict(f, type = )` have the names of `coef()`: `L[1,2]`, where they were `L[1, 2]`, and the levels of a factor.
- `fit_worlds(f, n = Inf)` gives all draws of a fit, in their order. An engine package needs the argument `n` for the lines above.
- `gibbs()` and `nuts()` say at `fit()` when chains ended in different places: which chains are where, and the line that starts all of
  them from a maximum. Before, the advice was to run longer, which does not help there.
  A continuous variable that kept one value in a chain is named as one that did not move.
- `loo::loo()` and `loo::waic()` also work after `nuts()` (with jaba.rcpp installed, for the models that `gibbs()` takes). After `ecm()` and `variational()` they stop and print the line to run.
- `summary()` of a fit lists the same elements as `coef()`: variables marked `|> latent()` or in `integrate_out()` are left out, and a
  line below the table names them. `summary(f, pars = "theta")` shows them.
- `simulate()` says how to get new units when none are drawn again. `integrate_out(theta)` after `|> latent()` in the model names the line to delete.
- `fit_scores(f, theta)` without quotes, or a name that is not in the model, stops and says what to write.
- `?nn_mlp` and `?nn_monotone` open the page of the distributions, which has their formulas. The note on `ordered_logistic(scale = )` says what
  `variational()` takes in its place.
- New `wald_interval()` for the engines: the interval of an estimate with its standard error that stays in the range of the parameter.
- **`summary()` of a fit is one table in all four engines.** It is a data frame whose first five columns are `par`, `estimate`, `sd`,
  `lower`, `upper`; the columns of the engine follow. `rbind(summary(f1)[1:5], summary(f2)[1:5])` puts two fits next to each other.
  `fit_table()` makes such a table for the author of an engine, and its `print()` shows the header lines above it.
- **`observed = TRUE` is no longer part of the language.** Data are marked with `|> manifest()` only: `y ~ bernoulli(logit = eta) |> manifest()`.
  The old argument stops with the statement rewritten. `observed = FALSE` stops too: a statement without `|> manifest()` is not data.
- `variational()` takes any smooth model. The predictor may be any smooth expression of the latent variables (`theta^2`, `theta1 * theta2`,
  `asinh(theta)`, splines, products of probabilities). The outcome may be any distribution of the language, one of
  `register_distribution()`, `loglik()`, `mixture()`, or an answer with `censor()`. The latent variable may have any prior over the whole line, such as `student_t()`,
  `logistic()` or your own. The log density of each distribution is written once, as an R expression; `register_distribution()` takes it
  from the function that you give, when that is one expression. `abs()`, `max()`, `ifelse()` and the like stop the fit when they read an
  unknown. A condition on data alone, such as `ifelse(dim_of[item] == 1, theta1[person], theta2[person])`, is fine.
- A covariance or correlation matrix may be written out: `corr = matrix(c(1, rho, rho, 1), 2, 2)`. For `variational()` and `nuts()`.
- `graph_gllvam_view(g, allow_3pl = FALSE)` refuses lower and upper asymptotes again.
- `profile_out(g, x)` also works before `variational()` and means that `x` is an ordinary parameter. A model without latent variables but with
  intercepts and sds by occasion, such as a cross-lagged panel model, asked which variable to integrate out and refused every answer.
  The message now ends with the line that fits it. A slope is no longer taken for an unknown sd, and a computed result such as a
  reliability does not make an sd look like a random effect.
- `confint()` of a computed variable no longer gives `NA` when `fix()` holds an element of a variable that it reads.
- The check of the origin and scale before maximum likelihood looks at each kind of row once: for 50,000 persons and 40 items it takes
  half a second, where it expanded all 2,000,000 rows.
- `summary(g)` gives the table of `as.data.frame(g)`. `print(g)` and `plot(g)` say by which index a variable is read: `[500 values, by person]`.
- An unknown distribution names the one that was meant: for `dnorm()` it is `normal`, for `half_cauchy()` `half_t(1, scale)`.
- For packages with methods of their own: `graph_ir(g)` and `graph_translated(g)` give what the graph already worked out.
- Two fits in a row, `cut_from()` and `given()` with `variational()`:
  - The held variables are data of the second model, and the uncertainty of the first fit enters by one rule. For held parameters
    there is one fit and a straight line that says how the other parameters move with them; two more fits test the line, and when it is
    off by more than 0.2 sd, a message says so and the second model is fitted at 50 sets of values. Held latent variables always get the
    50 fits. Before, there were 20 full fits from the start, each in a call of its own.
  - `cut_from(g, a, b, time)` takes several variables. The last name is the outcome.
  - When the prior of a held variable has unknowns, such as the mean of the item difficulties, they are answered too. They stayed at
    their own priors.
  - Values with a fixed part, `loadings |> fix(c(1, NA, NA))`, can be held.
- `fit_worlds()`, `simulate()` and everything else that takes sets of values from a fit of `variational()`: the abilities and classes of a set
  are drawn from their distribution given the parameters of that set, so they are plausible values. They were drawn apart from the
  parameters, which made the mean ability and the mean difficulty nearly independent. They are drawn when asked and not stored.
- `second ~ bernoulli(logit = c0 + c1 * x, dim = N)`, a latent class of two with a covariate of the person, gave wrong estimates with
  `variational()` without any message: the N probabilities were multiplied for every person. `categorical()` was right.
- `variational()` takes `diag(3)`, `rep(0, K)` and other functions of R in the arguments of a prior when they read data only.
- `ecm()` takes `nn_monotone()` and `softplus()`. It refused them as functions with a jump.
- The warning about a quantile other than 0.5 named an item parameter as the person effect when nothing was integrated out yet.
- `register_torch_solver()` with a distribution `q` of your own for the units (`variational_objective(q = )` in pyjaba): the units go first and then
  everything together. From the start values the search could end with all slopes at 0.
- `jaba_graph()` stops when a data vector and an unknown are read by the same index and have different lengths: `x[person]` with 1000
  values next to `theta[person]` with 999. After `jaba_data()` left out a person without answers, every `x` behind that person was
  silently given to the wrong one.
- Help on latent classes in `?integrate_out`: several starting points, and how to say in the model what the labels of the classes mean.
- A class variable with one class (`K = 1`) stops with how to write that model without it; the message was "non-numeric argument to
  binary operator".
- For jaba.torch: an index column such as `s1` in `log(start[s1])` has the width of the
  column, not 1, so a latent transition model over whole paths fits.
- For engine packages: `start_from_data()` places the parameters that are the mean or sd of a continuous outcome at the mean and sd of
  the data; `starts_text()` and `starts_report()` describe a fit with several starts.
- `graph_symmetries()` and `align_draws()` read index columns with names (`item = "i1"`) as numbers, as the engines do. They found no
  symmetry in such data, so `gibbs()` and `nuts()` averaged chains with opposite signs: the slopes of a 2PL could come out near 0.
  A model that cannot be read is an error there, not "none detected".
- `fit()` checks names, sizes, index columns and outcomes before every method. `variational()` skipped this, and a wrong index or a
  missing size ended in a message of Python. A size that is missing in `data` is no longer taken from the workspace.
- `posterior::as_draws()` works on the draws of `variational()` and `nuts()` as it did for `gibbs()`.
- Names in index columns become numbers without expanding the model to one entry per row: less memory for large data.
- `predict(f, type = )` of a variable that the model computes skips the rows of the outcomes.
- There is one picture of a model: that of `plot(g)`. `ir_graph_data()`, `ir_mermaid()`, `ir_dot()` and `ir_plot()` take a graph of
  `jaba_graph()` and give this picture as tables, as text, or drawn. The older picture of a compiled model left: `ir_outline()`, the argument
  `view` ("plan", "moral"), `ir_plot(engine = "igraph")` and `plot()` of the result of `ir_compile()`. In `ir_mermaid()` of a graph the text of the
  observed variables was dark on dark; it is white.
- `ir_compile()` reads the statements that the model language writes, and no longer the other matrix forms of BUGS and nimble
  (`dmnorm(mean, prec)`, `dwish(R, df)`, `cholesky =`) or a link function on the left side (`logit(p) <- `). `dmnorm()`, `dwish()` and `dinvwish()`
  take their arguments by name and stop otherwise, so a precision is not read as a covariance. Models in `jaba_model()` do not change.
  What left is in jaba.legacy.
- The shape of a variable is worked out in one place: its `dim` as written plus the shape of one draw of its distribution, as batch
  shape and event shape in `torch.distributions`. One draw is a vector of length K for `multi_normal()` and `dirichlet()` and a K x K
  matrix for `lkj_corr()`, `wishart()` and `inv_wishart()`. `print()` and `as.data.frame()` of a graph showed too few values for these
  five: `th ~ multi_normal(mu, cov = S, dim = N)` was `[N values]` and is `[N x K values]`, `R ~ lkj_corr(2, dim = 2)` was `[2 values]`
  and is `[2 x 2 values]`, `S ~ inv_wishart(4, I2)` was `[1 value]`, `q ~ dirichlet(alpha, dim = J)` was `[J values]`. What follows
  from the right shape:
  - `variational()` with a `multi_normal()` prior without `dim`, such as `beta ~ multi_normal(m0, S0)`: it was sent to jaba.torch as
    K x K numbers and the fit stopped with "The size of tensor a (8) must match the size of tensor b (4)". It fits now.
    `dirichlet(al[row, ], dim = J)`, with one `alpha` per row, was sent with J x K columns in place of K.
  - When nothing is integrated out yet, the mean `mu` of `x ~ multi_normal(mu, S, dim = N)` that is read as `x[i, k]` belongs to the
    index `k`, and the message of `fit()` that asks how to treat `x` names `mu` too. A `multi_normal()` with one row and unknown
    parameters in its prior is asked about as well; it was taken for one number.
  - `graph_gllvam_view()` counts a `dirichlet()` hyperparameter as K - 1 free numbers per row, as the export does. It counted K.
- A prior from `register_distribution()` goes to jaba.torch: under its own name, with its arguments in the order of `args`, and with
  the transform that follows from its `support` (all numbers, positive numbers, or between 0 and 1). pyjaba needs a density of the
  same name (`@register_prior`) and says so when it has none. Before, `variational()` stopped at every registered prior, and at
  `half_t_var()` too. A registered prior with another support, or with whole numbers, stops and says which methods take it.
- What jaba knows about a distribution is in one record, the same for built-in and registered ones (`R/distributions.R`).
  `ir_dist("dnorm")` gives it to engine packages: arguments, support, whole numbers or not, the number of classes, location and
  scale, draws and the mean. The name lists in other files are gone; some had fallen behind:
  - `s ~ half_t(3, 1)` or `half_t_var(3, 1)` times the cutpoints of `ordered_logistic()` stopped with "it can be negative". It is
    positive. The same holds for an element of a `dirichlet()` vector and for a registered prior on positive values.
  - `graph_symmetries()` missed label switching when the parameters of the classes had a `half_t_var()` prior or a registered one.
  - An ordinal variable (`ordered_logistic()`, `ordered_probit()`, `partial_credit()`) has the values 1, 2, ..., as `categorical()`
    has: its support is `c(1, Inf)`, not `c(-Inf, Inf)`. An enumerated one is read by the check of origin and scale of `fit()` as
    a categorical one is; before, the check said that the line is not read.
  - `fix()` outside the support of a registered distribution stops and names both ends. Before it only knew "from 0".
  - `ir_dist_support()` stops at a name that is no distribution. It returned `c(-Inf, Inf)`.
- `register_distribution()` takes `discrete`, `location`, `scale`, `symmetric` and `mean`. With them a registered distribution gets
  the answers of a built-in one from `graph_symmetries()`, `predict()` and the check of origin and scale of `fit()`. Without
  `symmetric` no sign symmetry is claimed; a registered distribution called `cauchy` got one by its name.
- `|> cut()` inside a model stops and says what to write: the model without it, then `jaba_graph(model, data) |> cut_from(theta, y)`.
  No method could fit a model with `|> cut()`; each one sent you to another.
- `dsl_translate()` no longer returns `sr_adaptive`, `sr_grid`, `vi`, `fix`, `map` and `cut`. The method of each latent variable is in
  `rules`, the fixed values in `held`.
- A distribution that lacks an argument stops in `jaba_graph()` and says what to write, for every method and for registered
  distributions too: `` `s`: pc_sd() needs u; write pc_sd(u, alpha) ``. Before, `variational()` fitted `pc_sd()` with `u = 1` and `dirichlet(dim = 2)` with
  `alpha = 1` without a word, and the other methods stopped with messages such as "subscript out of bounds". **Fit again a model
  that left out an argument.** These may be left out:
  `alpha` of `pc_sd()` and `pc_prec()` (0.01), `eta` of `lkj_corr()` (1), `skew` (0) and `tail` (1) of `shash()`, `scale` of
  `ordered_logistic()` and `ordered_probit()`, `disc` of `partial_credit()`. `multi_normal(mu, corr = R)` without `sd` stops too:
  `variational()` took every `sd` as 1, `logLik()` and the other methods stopped. Write `cov = R`, which gives the same estimates.
- `variational()` has no `curvature`, `louis_gamma`, `fisher_draws` and `sparse_curvature` any more: the curvature is the exact one. With
  a network (`nn_monotone()`, `nn_mlp()`) a fit could end on a saddle and say that it converged; it now goes on to a mode. **Fit these
  models again.**
- `given(g, fit, a, b)` holds variables at what another fit says about them, with its uncertainty: the measurement model before the
  structural model (SAM), or a calibrated item bank. `variational()` follows it.
- `variational()` finds the centre and the width of the parameters together. Rare categories: 1.2 posterior sds from `nuts()` before,
  0.05 now. The result no longer depends on `seed`, except for the draws.
- `variational()` follows `cut_from()`: it fits the model without the outcome, then the rest given that answer.
- `variational()` with a loading that can be negative (`l ~ normal(0, 2)`) could stop at the wrong sign, and say that it converged. **Fit
  these models again.** It now compares the other sign.
- `variational()` warns, with the names of the variables, when their posterior is too far from normal for its estimates.
- `variational()` takes hierarchical priors as they are written in Stan or PyMC: slopes, `student_t()` with an unknown df, `gamma()`,
  `beta()`, `weibull()`, `logistic()`, `multi_normal()` with `lkj_corr()`, `random_walk()`, `ar1()`, `normal(m, s, lower = 0)`, means such
  as `W %*% g`, and priors of priors. `integrate_out()` of such a parameter is no longer needed, and changes nothing. Only a variable
  with one value per person goes to the layer of the latent variables. `double_exponential()` still stops.
- `plot()` of a graph in a small window shows the names only, and says so. Lines no longer run through nodes, and no words are cut.
- The note on maximised variables comes only for variables that may have one value per person.
- `jaba_data()` stops when an `id` is given twice. It gave the persons new numbers.
- All methods give the parameters the same names, `k[2,3]` or `k[item02,3]`, in the order of the model (`graph_name_elements()`).
- `variational()` gave wrong numbers without a message in five cases, and now is right or stops. **Fit these models again.** (1) People or
  items with text labels and `coords`: the labels were numbered in alphabetical order. (2) `tie()`, `censor()`, `lower =` or `upper =`, and
  an argument such as `scale =` or `phi =`, that jaba.torch does not have: they were left out. (3) Answers outside the range of their
  distribution, such as 1 to 6 with `bernoulli()`. (4) `normal(sigma = 2)` without `mu`: 2 became the mean too.
- A misspelt name in a model is named, with the likely right one.
- `plot(fit, "trace")` and `plot(fit, "coef")` work again.
- `plot()` of a `jaba_graph()` draws the statements that `print()` shows: small nodes with the formula beside them, a filled circle for a
  latent variable, an open circle for a parameter, a square for data, a dashed box for what is computed. `plot()` of a fit adds what the
  method did with each variable (integrated on nodes, drawn, one point, units merged). Engines give this with `fit_layers()`.
- `graph_gllvam_spec()` sent every `exponential(rate)` prior to jaba.torch with rate 1. Refit models in jaba.torch that have an
  exponential prior with another rate. An argument that the export does not know now stops.
- `ir_graph_plan()`, `ir_cse()`, `ir_sparsity_pattern()`, `ir_detect_bifactor()` and `ir_prior_constant()` moved to jaba.legacy. Only
  drawings used them. `ir_outline()` gives a drawing what it needs, and `ir_graph_data()` no longer returns `elim_tree` and `cse_count`.
- The layer and transform planning that only the archived `jaba.rtmb` used (`ir_layer()`, `ir_auto_layers()`, `ir_validate()`,
  `transform_values()` and their helpers) moved to jaba.legacy, with `graph_default_grid()` and `graph_feature_bitset()`.
- `jaba_to_stan()`, `jaba_to_pymc()` and `write_pymc_data()` moved to the jaba.legacy archive. `jaba.nuts` samples the same graph.
- `graph_symmetries()` reported symmetries that the model does not have, and `align_draws()` then changed the posterior: a class
  covariate, a known SD per class, a structural path with an intercept, loadings with a prior that is not rotation invariant, the
  centring of a latent space. A symmetry is now a rewrite of the model that simplifies to the same model. No random numbers are used,
  and a symmetry that cannot be shown in this way is not reported.
- `jaba_graph(model, data)`: the model and its data as one graph. `print()` shows it as a tree, one tree for every
  observed variable and one line for every statement as you wrote it; `print(operations = TRUE)` has one branch per
  operation. `as.data.frame()` gives one row per node: its values, how many are observed, the index columns it uses and
  the nodes it reads.
- `integrate_out()`, `profile_out()`, `condition_out()` and `cut_from()` say how each variable of a graph is treated. A model
  no longer has to carry marks such as `|> quadrature()`.
- `fit(graph, method)` runs a graph. The methods come from the engines: `ecm()` and `gibbs()` in jaba, `direct_max()`,
  `elgm()` and `nuts()` in jaba.rtmb. How to integrate is a setting of the method: `quadrature()`, `grid()` or `laplace()`.
- `fit()` stops when a variable that has one value per person was forgotten, and prints the line that runs. `logLik()`,
  `AIC()`, `BIC()`, `anova()`, `vcov()` and `confint()` first check that the result means what its name says for this graph.
- A quantile outcome (`asymmetric_laplace()` at a quantile other than 0.5) with a latent variable that is measured by other
  outcomes stops, because the slope would be biased.
- `simulate(fit)` draws new data sets, in the same way for every engine.
- `predict(fit)` gives the expected value of every answer, and `predict(fit, type = "theta")` the posterior mean and SD of a
  variable. It works after `ecm()` and `gibbs()`. `reliability(fit)` is computed from them.
- `person_fit(fit)` compares the answers of each person with answers simulated from the model, for each observed variable
  (binary, ordered or unordered categories, normal, lognormal). The derivatives come from the formula of the model.
- `nobs()`, `BIC()` and `anova()` of a fit use one rule for every engine: the number of independent units with data. For persons
  crossed with items, both integrated out, it is the largest number of units of one variable. `BIC()` prints it.
- Crossed variables (persons and items both integrated out) use `laplace()` by default, and `fit()` says so.
- `vcov()`, `confint()`, `logLik()` and what is computed from them stop when the fit did not converge.
- Cutpoints of `ordered_logistic()` and `ordered_probit()` that are only data must increase in every row that is used. This was
  not checked, and the likelihood was wrong.

# jaba.graph 0.7.1

Building the graph of a large model is faster and takes less memory; the results are the same. With 1,000,000 responses
`ir_compile()` takes about a third of the time.

- The neighbours of the rows are two integer vectors, not a list with one vector per row. `ir_neighbours()` reads them;
  `ir_adjacency()` still gives the list.
- `ir_validate()` checks the graph again only when it has changed since the last check.
- Which unknowns inform the data is found in one pass over the graph, not one pass per variable.

# jaba.graph 0.7.0

New:

- `smooth_basis()` and `smooth_curve()`: a smooth curve (P-spline) of an observed covariate, in the ordinary model
  language. `smooth_basis(x)` makes the data `line` and `wiggle`, the model writes
  `slope * line + wiggle %*% w` with `w ~ normal(0, curve_sd, dim = K) |> laplace()`, and `smooth_curve(fit, basis)`
  gives the curve with its band. `by =` makes one curve per group. splines is a new import.
- `lower =` and `upper =` of a parameter with two or three dimensions take one number, an array with one value for every
  element, or a vector as long as one axis. Other sizes stop, and the message says what is allowed.
- `jaba_to_stan()` takes prior arguments with one value per row or column of a matrix (`L ~ normal(0, s, dim = c(I, K))`, `s` of
  length `K`), and stops with a message for a discrete parameter, which Stan does not have.
- `?jaba_model` says how to register a function of your own, `options(jaba.graph.custom_funs = list(name = f))`, and which
  values `fix()` and the bounds take. The message for missing data says when any number can stand in place of `NA`.

Elements held by `|> fix()` are no longer data for the parameters of their prior. This changes estimates.

- In `u ~ normal(0, tau, dim = 12) |> fix(v)` with 8 fixed elements, `tau` is now estimated from the 4 free elements. The
  log density of a fixed element is not in the joint density. `|> fix(v, as_data = TRUE)` counts the fixed values as data
  for `tau`; use it for known values from the same population, such as the abilities of anchor persons.
- The rule holds for every prior. A prior without unknown parameters gives the same estimates as before, and the log
  posterior and the log marginal likelihood move by a constant.
- `multi_normal()`: a completely fixed row has no prior, and the free elements of a partly fixed row have their marginal
  distribution. `dirichlet()`, `wishart()`, `inv_wishart()` and `lkj_corr()` can be fixed by whole rows or as a whole.
  `fix()` stops on `ar1()`, `random_walk()` and `markov()`, and on combinations that have no clear meaning.
- `fix() |> tie()` had this rule already and keeps it. `as_data = TRUE` counts a fixed label once. A variable may now be
  fixed completely with `tie()`.
- `dsl_translate()` returns `held`: for every variable with fixed elements the values, whether they count, the unknown
  parameters of the prior, and a line for the engines to print. In `code` a fixed element is a constant without a `~` row;
  the fields `fix` and `map` are empty. `ir_compile()` returns the positions in `ir$held`, `ir_validate()` checks that no
  layer estimates them, and `print()` of a model and the graphs show them.
- `jaba_to_stan()` and `jaba_to_pymc()` follow the same rule. They also take a prior argument or a bound with one value per
  element, row or column together with `fix()` (the sizes did not match before), a variable that is fixed completely, and in
  PyMC the bounds of a variable with `fix()` or `tie()`, which were left out. `fix()` or `tie()` with `ordered()` was ignored
  and now stops, as do `multi_normal()`, `dirichlet()` and the matrix distributions with `fix()`.

Models that were computed wrong without a message now stop, warn, or are computed right. Other models keep their results.

- `multi_normal(sd =, corr =)` with `mean()` or `sum()` of a vector in `sd`, such as `sd = exp(m - mean(m))`, took one element
  of the vector for the mean or the sum. It is now over the whole vector. The estimates of such models change.
- `jaba_to_stan()` left out the normalizing constant of a prior with `lower` or `upper` when it depends on a parameter:
  `u ~ normal(0, s, lower = 0)` with unknown `s` gave a wrong posterior of `s`. It is now written, as `T[lower, upper]`.
  `jaba_to_pymc()` had it.
- `jaba_to_stan()` and `jaba_to_pymc()` left out `lower` and `upper` of an observed variable, and those of a latent variable that
  they wrote in non-centered form (`u ~ normal(0, s, lower = 0) |> laplace()`). Both are now written.
- In the same two functions, `ordered()` with `lower` or `upper` lost the bounds or the order, and `ordered(axis = 1)` on a matrix
  ordered the other axis; both stop now. `half_normal() |> ordered()` allowed negative values in Stan. A bound such as `2^3` was
  copied into Python, where `^` is another operation. A bound given as a data value with decimals was cut to a whole number
  in the Stan data.
- `jaba_to_pymc()` with data that have the name of a quantity the program makes itself (`u_fixed`, `u_fix_val`, ...) replaced your
  data. Such quantities now get a free name, or the function stops.
- `jaba_to_pymc()` with an argument that has one value per row of a square matrix with named axes used it per column.
- A warning when a vector with one value per row is read by an index of fewer units: `curve[person]` where `curve` was
  made from one age per row, not one per person. The index is not out of range, so the model used to fit a wrong curve
  without a message.
- `stukel(eta, a1, a2)` had the wrong sign in the tail whose parameter is negative: `stukel(1, -0.5, 0)` was 0.308 and is
  0.692 now.
- `fix()` at a value outside the range of the prior (`lower`, `upper`, `uniform()`, or the distribution itself) stops
  and names the element, the value and the range. Before, the density there was 0, or
  the engine used a value inside the range without the fixed one.
- `round()`, `signif()`, `floor()`, `ceiling()`, `trunc()`, `as.integer()`, `%%` and `%/%` of a continuous unknown stop.
  The result jumps, and its derivative is 0 between the jumps. On data and on discrete variables they work as before.
- `ifelse(n > 0, t1 / n, 0)` in a vector argument gave `NaN` in the rows with `n = 0`. The branch that is not taken no
  longer enters the value or the gradient.
- Cutpoints may be written as an expression that increases: `k[item, ] - theta[person]`, `k[item, ] * s` with `s > 0`,
  `exp(k[item, ])`, or `ifelse()` between two of them. An expression that may not increase stops, and the message says
  which part is the cause. Messages of the strict mode name the functions that take `strict = FALSE`.
- Default starting values lie inside the bounds of their own row when `lower` or `upper` is a data vector.
- `ifelse(g == 1, t1, t2)` between two vectors in a vector argument (steps, cutpoints, logits, a mean vector) took the
  first element of the chosen vector for all categories, or stopped with an unclear message. It is now computed
  element by element. `max(t1, t2)` there is one number: it stops and names `pmax()`.
- In a vector argument, data with one value per row and data with one value per category (`x * v`) were combined over
  the whole data set, not within each row.
- Functions that need the whole vector (`cumsum()`, `rev()`, `rank()`, `sort()`, `scale()`, `length()`, ...) were
  applied row by row and gave other numbers. On data only they are now computed once from the complete data. On a
  parameter they stop. `softmax()` stops: use `categorical(logit = )`. Your own functions keep working when they
  work on one value at a time.
- `pnorm()`, `qnorm()`, `plogis()`, `qlogis()` and `log()` lost their extra arguments. `pnorm(x, m, s)`,
  `lower.tail = FALSE` and `log(x, base)` are now computed as in R. `log.p = TRUE` stops: write `log(pnorm(...))`.
- A range where a row needs one value (`y ~ normal(b[1:3], 1)`) stops. Ranges in `sum()` and in vector arguments work.
- `sum(a[p])`, `mean(a[p])` and `sum(X %*% a)` gave the value of one row, not the sum or mean over all rows. They now
  stop: give the vector a name first (`v <- a[p]`), then write `sum(v)`. `sum(X[row, ] * a)` works as before.
- In a statement with two axes (`dim = c(3, 2)`), `sum(a)` took one element of `a`. It is now the sum of all of `a`.
- `X %*% b`, `inprod()` and `sum(x * w)` stop when the lengths differ. The shorter part was repeated before.
- `dim =` of an observed variable is compared with the data, and its axis name is used in the check of axis names.
- An index in the data that is `NA`, 0, negative, not a whole number or too large stops in `ir_compile()`, with the
  name of the variable.
- Reading an element that no statement defines (`b[4]` when the model has `b[1:3]`) stops in `ir_compile()`.
- An element that depends on itself stops in `ir_compile()`. Before, only `ir_layer()` looked.
- With as many rows as categories, a vector of that length in a vector argument stops when it can mean one value per
  row or one value per category. Index it to say which. Axis names are now also checked in statements with one axis.

For packages that use jaba.graph:

- New `ir_logjoint(ir, values, by = c("total", "row"))`: the joint log density, evaluated row by row with its own
  density table. It is slow and strict, and meant as the reference when you test an engine.
- `ir_compile()` checks the finished graph. `ir_validate(ir, layer = FALSE)` does this for an IR without layers.
- The elimination tree of the graph plan has the new kind `"connected"`: some rows join the units (pairwise
  comparisons, time series, crossed effects). Such models were labelled `"independent_1d"`, `"nested_tree"` or
  `"product"`. `"nested_tree"` now also looks at the likelihood, not only at the priors.
- A graph plan has a `print()` method. It lists what the engines use apart from what is only detected.
- `ir_cse()` no longer counts equal text on different loops as one expression, and long expressions no longer stop
  the fit.

# jaba.graph 0.6.0

- `jaba_model()` objects have a `print()` method: the number of statements and the code, in place of the raw list.
- `%||%` is no longer exported (it is in base R since 4.4.0, which the package requires).
- `dsl_translate()` returns `labels`: for each variable, the labels of each axis, taken from the levels of the
  factor that indexes it or from `coords`. Backends use them to name parameter elements (`a[q01]` instead of
  `a[1]`). An axis indexed by two factors with different levels has no labels.
- jaba.graph looks for the density and function tables of the RTMB engine in the namespace `jaba.rtmb`.
- Drawing: `ir_graph_data()`, `ir_mermaid()`, `ir_dot()` and `ir_plot()` turn a compiled model into a node and an
  edge table and write them as Mermaid text, Graphviz DOT text or a base R plot. Views: `"dag"`, `"moral"` (the DAG
  plus the edges between unknown variables that meet in one declaration) and `"plan"` (the DAG labelled and coloured
  by how each variable is handled). The base plot orders the nodes of a layer to reduce crossings. Another package
  can pass graph data of its own, with its own roles, colours, shapes and edge labels; jaba and jaba.code do.
- The graph plan no longer carries the IR. It keeps the declaration order and the dimensions of the variables
  (`decl_order`, `var_dims`), which is all the drawing reads. Carrying the IR kept the whole of it alive in every
  compiled model: a jaba model with 600 000 response rows went from 19 MB to 115 MB.
- `|> variational()` is another name for `|> vi()`; both are stored as the rule `"vi"`.
- `ir_graph_plan()` also returns `cse`, a table of shared subexpressions (`ir_cse()`), and its elimination tree
  recognises `bifactor_multi` and `nested_tree` (`ir_detect_bifactor_multi()`, `ir_detect_nested_tree()`). These are
  detections: the backends use `bifactor_multi`; nothing evaluates the shared subexpressions once yet.
- The error for a latent variable that is in no layer has the class `jaba_no_layer` and lists the variables in
  `vars`, so that a backend can say it in the words of the model language.

# jaba.graph 0.5.1

Brings the 0.4.1 and 0.4.2 work (developed beside 0.5.0) onto 0.5.0.

* Distributions of your own in the model language: `options(jaba.graph.custom_dists = list(name = c("arg1", "arg2")))`
  makes `x ~ name(arg1, arg2)` legal and lowers it to the IR distribution `d_name`. `dsl_dists` stays the
  built-in table (jaba and jaba.torch read `names(dsl_dists)`); the new `dsl_dist_table()` returns it plus the
  registered ones. The engine has to supply the density.
* Faster IR assembly for large data: index ranges are expanded for all rows at once and identical ranges share one
  vector; loop index tables no longer carry per-row names.
* New `double_exponential(mu, sigma)` in the model language (Stan's name): the Laplace density
  `exp(-|x - mu| / sigma) / (2 sigma)`, the prior of the Bayesian lasso. It lowers to the IR's
  `dald(mu, sigma / 2, tau = 0.5)`, so every engine that has the asymmetric Laplace has it too.
  `jaba_to_stan()` writes `double_exponential(mu, sigma)` and `jaba_to_pymc()` writes `pm.Laplace(mu, b = sigma)`.

* New `inv_gamma(alpha, beta)` in the model language, with Stan's name and parameters: the density is proportional to
  `x^(-alpha - 1) exp(-beta / x)`, so `beta` is a scale. It lowers to the IR's `dinvgamma(shape = alpha, rate = 1 / beta)`
  (the IR's inverse gamma puts `1 / rate` in the density, as jaba's `vec_dist$dinvgamma` does). Variances can now be
  written as variances, `s2 ~ inv_gamma(3, 2)` with `y ~ normal(mu, sqrt(s2))`, instead of as precisions with a gamma
  prior. `jaba_to_stan()` writes `inv_gamma(alpha, beta)` and `jaba_to_pymc()` writes `pm.InverseGamma(alpha, beta)`,
  both with a lower bound of 0.

# jaba.graph 0.5.0

* `jaba_to_stan()` and `jaba_to_pymc()` follow the updated jaba2ppl prototype. Newly translated: `|> tie()` (also
  with `|> fix()`), `mixture()` (2 or K components, several outcomes), `wishart()`, `random_walk()`, `flat()`,
  `markov() |> enumerate()` (latent transition and hidden Markov models, static or time-varying transitions), and
  several independent `|> enumerate()` variables. `|> cut()` still stops: Stan and PyMC have no cut posterior.

# jaba.graph 0.4.0

* New `jaba_to_stan()` and `jaba_to_pymc()` translate a `jaba_model()` into a Stan program (for cmdstanr) or a PyMC
  script, with the data list each one reads; `write_pymc_data()` writes that list as the JSON file the script opens.
  They translate the vectorized statements, not the expanded graph, so the code stays short. Latent variables marked
  `|> quadrature()`, `laplace()` or `latent()` become ordinary parameters (full Bayes), non-centered by default when
  their scale is a parameter. `|> enumerate()` of one categorical or Bernoulli variable is summed out (at most 64
  joint states). Syntax with no full-Bayes counterpart or not yet translated stops with a message instead of
  translating wrongly: `|> cut()`, `|> tie()`, `mixture()`, `markov()`, `random_walk()`, `wishart()`, `flat()`,
  more than one enumerated variable. Merged from the jaba2ppl prototype; on the jaba-golden cases written in the
  model language, 139 of 145 pass `stanc` and Python's parser and the other 6 use `cut()`.

# jaba.graph 0.3.1

* Fixed a bug left by the 2026-12-10 split from jaba: `dist_spec_of()`, `ir_row_logdens()` and `ir_fun_env()` looked up
  jaba's distribution registry (`.jaba_reg`) and density and function tables (`vec_dist`, `vec_fun`) as if they were
  still in the same package, so registered distributions and the log density of a row failed inside jaba. They now read
  these tables from jaba's namespace when jaba is loaded (`jaba_side()`, `jaba_table()`), and `ir_row_logdens()` says
  that it needs jaba when jaba is not loaded.
* Fixed a silent error from 0.2.0: with no category axis to go by, `categorical(logit = g0 + z, dim = n)` read the data
  covariate `z` (length n) as the K class logits, so every unit got the whole vector `z`. A data column of length N now
  always stays per observation; such a model stops with "needs a slice" as before 0.2.0. Write the class axis with a
  length-K vector, e.g. `k01 * (g0 + z)` with `k01 = c(0, 1)`.

# jaba.graph 0.3.0

* The namespace exports only what jaba (RTMB) and jaba.torch call: 43 functions, down from 121. The other DSL and IR
  helpers stay in the package as internal functions (`jaba.graph:::name`). jaba's `import(jaba.graph, except = c(jaba))`
  keeps working: every name its `R/` and `tests/` use without a prefix is still exported.
* Removed from the exports, among others: the `dsl_*` building blocks except `dsl_dists()`, `dsl_translate()` and
  `dsl_set_inference()`; `ir_to_rtmb()`, `transform_plan()`, `marg_setup()`, `standardize_dist()`.

# jaba.graph 0.2.1

* `R/torch_ir_lower.R` (no callers) moved to the jaba.torch-legacy archive; `RTMB` declared in `Suggests`.
