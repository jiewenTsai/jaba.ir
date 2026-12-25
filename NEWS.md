# jaba.ir 0.6.0 (development)

New:

- `smooth_basis()` and `smooth_curve()`: a smooth curve (P-spline) of an observed covariate, in the ordinary model
  language. `smooth_basis(x)` makes the data `line` and `wiggle`, the model writes
  `slope * line + wiggle %*% w` with `w ~ normal(0, curve_sd, dim = K) |> laplace()`, and `smooth_curve(fit, basis)`
  gives the curve with its band. `by =` makes one curve per group. splines is a new import.
- `lower =` and `upper =` of a parameter with two or three dimensions take one number, an array with one value for every
  element, or a vector as long as one axis. Other sizes stop, and the message says what is allowed.
- `|> variational()` is another name for `|> vi()`; both are stored as the rule `"vi"`.
- `jaba_model()` objects have a `print()` method: the number of statements and the code, in place of the raw list.
- `jaba_to_stan()` takes prior arguments with one value per row or column of a matrix (`L ~ normal(0, s, dim = c(I, K))`, `s` of
  length `K`), and stops with a message for a discrete parameter, which Stan does not have.
- Drawing: `ir_graph_data()`, `ir_mermaid()`, `ir_dot()` and `ir_plot()` turn a compiled model into a node and an
  edge table and write them as Mermaid text, Graphviz DOT text or a base R plot. Views: `"dag"`, `"moral"` (the DAG
  plus the edges between unknown variables that meet in one declaration) and `"plan"` (the DAG labelled and coloured
  by how each variable is handled). The base plot orders the nodes of a layer to reduce crossings. Another package
  can pass graph data of its own, with its own roles, colours, shapes and edge labels; jaba and jaba.code do.
- `?jaba_model` says how to register a function of your own, `options(jaba.ir.custom_funs = list(name = f))`, and which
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

For packages that use jaba.ir:

- New `ir_logjoint(ir, values, by = c("total", "row"))`: the joint log density, evaluated row by row with its own
  density table. It is slow and strict, and meant as the reference when you test an engine.
- `ir_compile()` checks the finished graph. `ir_validate(ir, layer = FALSE)` does this for an IR without layers.
- `dsl_translate()` returns `labels`: for each variable, the labels of each axis, taken from the levels of the
  factor that indexes it or from `coords`. Backends use them to name parameter elements (`a[q01]` instead of
  `a[1]`). An axis indexed by two factors with different levels has no labels.
- The elimination tree of the graph plan has the new kind `"connected"`: some rows join the units (pairwise
  comparisons, time series, crossed effects). Such models were labelled `"independent_1d"`, `"nested_tree"` or
  `"product"`. `"nested_tree"` now also looks at the likelihood, not only at the priors.
- `ir_graph_plan()` also returns `cse`, a table of shared subexpressions (`ir_cse()`), and its elimination tree
  recognises `bifactor_multi` and `nested_tree` (`ir_detect_bifactor_multi()`, `ir_detect_nested_tree()`). These are
  detections: the backends use `bifactor_multi`; nothing evaluates the shared subexpressions once yet.
- A graph plan has a `print()` method. It lists what the engines use apart from what is only detected.
- The graph plan no longer carries the IR. It keeps the declaration order and the dimensions of the variables
  (`decl_order`, `var_dims`), which is all the drawing reads. Carrying the IR kept the whole of it alive in every
  compiled model: a jaba model with 600 000 response rows went from 19 MB to 115 MB.
- `ir_cse()` no longer counts equal text on different loops as one expression, and long expressions no longer stop
  the fit.
- The error for a latent variable that is in no layer has the class `jaba_no_layer` and lists the variables in
  `vars`, so that a backend can say it in the words of the model language.
- `%||%` is no longer exported (it is in base R since 4.4.0, which the package requires).
- Two packages that use jaba.ir are renamed: the RTMB engine jaba is now jaba.rtmb, and jaba.cond is now jaba.
  jaba.ir looks for the density and function tables of the RTMB engine in the namespace `jaba.rtmb`.

# jaba.ir 0.5.1

Brings the 0.4.1 and 0.4.2 work (developed beside 0.5.0) onto 0.5.0.

* Distributions of your own in the model language: `options(jaba.ir.custom_dists = list(name = c("arg1", "arg2")))`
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

# jaba.ir 0.5.0

* `jaba_to_stan()` and `jaba_to_pymc()` follow the updated jaba2ppl prototype. Newly translated: `|> tie()` (also
  with `|> fix()`), `mixture()` (2 or K components, several outcomes), `wishart()`, `random_walk()`, `flat()`,
  `markov() |> enumerate()` (latent transition and hidden Markov models, static or time-varying transitions), and
  several independent `|> enumerate()` variables. `|> cut()` still stops: Stan and PyMC have no cut posterior.

# jaba.ir 0.4.0

* New `jaba_to_stan()` and `jaba_to_pymc()` translate a `jaba_model()` into a Stan program (for cmdstanr) or a PyMC
  script, with the data list each one reads; `write_pymc_data()` writes that list as the JSON file the script opens.
  They translate the vectorized statements, not the expanded graph, so the code stays short. Latent variables marked
  `|> quadrature()`, `laplace()` or `latent()` become ordinary parameters (full Bayes), non-centered by default when
  their scale is a parameter. `|> enumerate()` of one categorical or Bernoulli variable is summed out (at most 64
  joint states). Syntax with no full-Bayes counterpart or not yet translated stops with a message instead of
  translating wrongly: `|> cut()`, `|> tie()`, `mixture()`, `markov()`, `random_walk()`, `wishart()`, `flat()`,
  more than one enumerated variable. Merged from the jaba2ppl prototype; on the jaba-golden cases written in the
  model language, 139 of 145 pass `stanc` and Python's parser and the other 6 use `cut()`.

# jaba.ir 0.3.1

* Fixed a bug left by the 2026-12-10 split from jaba: `dist_spec_of()`, `ir_row_logdens()` and `ir_fun_env()` looked up
  jaba's distribution registry (`.jaba_reg`) and density and function tables (`vec_dist`, `vec_fun`) as if they were
  still in the same package, so registered distributions and the log density of a row failed inside jaba. They now read
  these tables from jaba's namespace when jaba is loaded (`jaba_side()`, `jaba_table()`), and `ir_row_logdens()` says
  that it needs jaba when jaba is not loaded.
* Fixed a silent error from 0.2.0: with no category axis to go by, `categorical(logit = g0 + z, dim = n)` read the data
  covariate `z` (length n) as the K class logits, so every unit got the whole vector `z`. A data column of length N now
  always stays per observation; such a model stops with "needs a slice" as before 0.2.0. Write the class axis with a
  length-K vector, e.g. `k01 * (g0 + z)` with `k01 = c(0, 1)`.

# jaba.ir 0.3.0

* The namespace exports only what jaba (RTMB) and jaba.torch call: 43 functions, down from 121. The other DSL and IR
  helpers stay in the package as internal functions (`jaba.ir:::name`). jaba's `import(jaba.ir, except = c(jaba))`
  keeps working: every name its `R/` and `tests/` use without a prefix is still exported.
* Removed from the exports, among others: the `dsl_*` building blocks except `dsl_dists()`, `dsl_translate()` and
  `dsl_set_inference()`; `ir_to_rtmb()`, `transform_plan()`, `marg_setup()`, `standardize_dist()`.

# jaba.ir 0.2.1

* `R/torch_ir_lower.R` (no callers) moved to the jaba.torch-legacy archive; `RTMB` declared in `Suggests`.
