# One record for each distribution (R/distributions.R). Every list that used to be written by hand is compared here
# with what is read from the records, and the differences are stated
words <- c(names(dsl_dists), "half_t", "half_t_var")
densities <- c(names(dist_spec), "d_half_t", "d_half_t_var")
pick <- function(x, is) x[vapply(x, \(d) isTRUE(is(d)), NA)]
# Where the new list differs from the old one
differs <- function(new, old, more = character(), less = character()) {
  expect_setequal(setdiff(new, old), more)
  expect_setequal(setdiff(old, new), less)
}
types <- function(g) vapply(unclass(graph_symmetries(g)), \(x) x$type, "")

test_that("a misspelt field of a record stops, and no field name is the beginning of another", {
  expect_error(density_of("x", suport = c(0, 1)), "unused argument")
  fields <- names(formals(density_of))
  for (d in names(dist_spec)) expect_identical(names(dist_spec[[d]]), fields, label = d)
  begins <- outer(fields, fields, \(a, b) a != b & startsWith(b, a))
  expect_false(any(begins))
  # Registered ones have three more fields. log is the start of logd, but every record has log, so $log reads log
  own <- names(ir_dist("d_half_t"))
  expect_setequal(setdiff(own, fields), c("logd", "center", "symmetric"))
  expect_true(all(fields %in% own))
})

test_that("ir_dist() reads built-in and registered densities alike and stops at an unknown name", {
  expect_identical(ir_dist("dnorm")$args, c("mean", "sd"))
  expect_identical(ir_dist("d_half_t")$args, c("df", "scale"))
  expect_identical(ir_dist("d_half_t"), registered_distributions()$d_half_t)
  expect_identical(ir_dist_support("dgamma"), ir_dist("dgamma")$support)
  expect_error(ir_dist("dfoo"), "unknown distribution dfoo()", fixed = TRUE)
  expect_error(ir_dist_support("dfoo"), "unknown distribution dfoo()", fixed = TRUE)
  expect_null(dist_of_word("unread"))
})

test_that("densities that one word can turn into have the same facts", {
  same <- \(a, b) expect_identical(ir_dist(a)[c("support", "discrete", "out")], ir_dist(b)[c("support", "discrete", "out")])
  same("dcat", "dcatlogit")
  same("dpcm", "dtppcm")
})

test_that("location and scale say x = location + scale * z, checked against the reference density", {
  # Two sets of arguments: different location and scale, same shape. After standardizing the densities must be equal
  at <- list(
    dnorm = list(list(mean = 1, sd = 2), list(mean = -.5, sd = .7)), dlnorm = list(list(meanlog = 1, sdlog = 2), list(meanlog = -.5, sdlog = .7)),
    dlogis = list(list(location = 1, scale = 2), list(location = -.5, scale = .7)),
    dt = list(list(df = 5, mu = 1, sigma = 2), list(df = 5, mu = -.5, sigma = .7)), dexp = list(list(rate = 2), list(rate = .3)),
    dgamma = list(list(shape = 3, scale = 2), list(shape = 3, scale = .3)), dinvgamma = list(list(shape = 3, rate = 2), list(shape = 3, rate = .3)),
    dweib = list(list(shape = 1.5, scale = 2), list(shape = 1.5, scale = .3)), dbeta = list(list(shape1 = 2, shape2 = 3), list(shape1 = 2, shape2 = 3)),
    dunif = list(list(min = 1, max = 4), list(min = -1, max = -.5)),
    dshash = list(list(mu = 1, sigma = 2, nu = .3, tau = 1.2), list(mu = -.5, sigma = .7, nu = .3, tau = 1.2)),
    dald = list(list(mu = 1, sigma = 2, tau = .3), list(mu = -.5, sigma = .7, tau = .3)))
  expect_setequal(names(at), setdiff(pick(names(dist_spec), \(d) !is.null(dist_spec[[d]]$scale)), "dmnorm"))
  z <- c(.2, .7)
  for (d in names(at)) {
    r <- ir_dist(d)
    standard <- lapply(at[[d]], \(a) {
      x <- eval(r$location, a) + eval(r$scale, a) * z
      if (r$log) x <- exp(x)
      vapply(x, \(v) ref_dists[[d]]$logd(v, a), 1) + log(eval(r$scale, a)) + if (r$log) log(x) else 0
    })
    expect_equal(standard[[1L]], standard[[2L]], tolerance = 1e-12, label = d)
    expect_true(all(is.finite(standard[[1L]])), label = d)
  }
})

test_that("draws stay inside the support, and whole numbers are whole", {
  a <- list(dnorm = list(mean = 1, sd = 2), dlnorm = list(meanlog = .2, sdlog = .5), dlogis = list(location = 1, scale = .5),
    dt = list(df = 8, mu = 1, sigma = 2), dbern = list(prob = .3), dbin = list(prob = .3, size = 5), dnegbin = list(prob = .4, size = 3),
    dpois = list(lambda = 3), dexp = list(rate = 2), dgamma = list(shape = 3, scale = .5), dinvgamma = list(shape = 6, rate = .1),
    dweib = list(shape = 1.5, scale = 2), dbeta = list(shape1 = 2, shape2 = 3), dunif = list(min = 1, max = 4),
    dshash = list(mu = 1, sigma = 2, nu = .3, tau = 1.2), dald = list(mu = 1, sigma = .5, tau = .8), dzipois = list(lambda = 3, zi = .2),
    dpc_sd = list(u = 1, alpha = .01), dpc_prec = list(u = 1, alpha = .01), d_half_t = list(df = 3, scale = 2), d_half_t_var = list(df = 3, scale = 2))
  expect_setequal(names(a), pick(densities, \(d) !is.null(ir_dist(d)$rand) && is.null(ir_dist(d)$vec)))
  row <- list(dcat = list(prob = c(.2, .3, .5)), dcatlogit = list(z = c(0, 1, -1)), dordlogit = list(eta = .3, cut = c(-1, 1)),
    dordprobit = list(eta = .3, cut = c(-1, 1)), dpcm = list(eta = .3, cut = c(-1, 1), disc = 1), dtppcm = list(eta = .3, cut = c(-1, 1), disc = c(1, 2)))
  expect_setequal(names(row), pick(densities, \(d) !is.null(ir_dist(d)$classes)))
  set.seed(1)
  for (d in names(a)) {
    r <- ir_dist(d)
    x <- r$rand(200, a[[d]])
    expect_true(all(x >= r$support[1L] & x <= r$support[2L]), label = d)
    if (r$discrete) expect_equal(x, round(x), label = d)
  }
  for (d in names(row)) {
    r <- ir_dist(d)
    x <- vapply(1:200, \(i) r$rand(1, row[[d]]), 1)
    expect_setequal(x, seq_len(r$classes(row[[d]])))
    expect_equal(sum(r$prob(row[[d]])), 1, label = d)
    expect_length(r$prob(row[[d]]), r$classes(row[[d]]))
  }
})

test_that("words with whole numbers: the list dsl_discrete", {
  old <- c("bernoulli", "binomial", "categorical", "poisson", "negative_binomial", "zero_inflated_poisson", "ordered_logistic",
    "ordered_probit", "partial_credit", "markov")
  differs(words[dist_is_discrete(words)], old)
  expect_identical(dist_is_discrete(c("normal", "", NA, "unread", "poisson")), c(FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_identical(dist_is_discrete(NULL), logical())
})

test_that("positive words: the list of dist_is_positive(), and the one in dsl_cut_sign()", {
  old <- c("lognormal", "exponential", "gamma", "inv_gamma", "weibull", "half_normal", "half_flat", "pc_sd", "pc_prec")
  # half_t and half_t_var used to be read from the registered range; the answers are the same
  differs(words[dist_is_positive(words)], c(old, "half_t", "half_t_var"))
  cut_sign <- c("half_normal", "half_flat", "lognormal", "exponential", "gamma", "inv_gamma", "beta", "beta_proportion", "weibull", "pc_sd", "pc_prec")
  # Missed before: half_t(), half_t_var() and the elements of dirichlet() are positive too
  differs(pick(words, \(w) dist_range(w)[1L] >= 0), cut_sign, more = c("half_t", "half_t_var", "dirichlet"))
  # Whole numbers do not count: 0 has a probability under bernoulli()
  expect_identical(dist_range("bernoulli"), c(-Inf, Inf))
  expect_identical(dist_range("beta_proportion"), c(0, 1))
  expect_identical(dist_range("half_normal"), c(0, Inf))
})

test_that("cutpoints times a half_t() variable are increasing", {
  d <- list(N = 6, J = 2, person = rep(1:6, 2), item = rep(1:2, each = 6), y = rep(1:3, 4))
  for (prior in c("half_t(3, 1)", "half_t_var(3, 1)", "half_normal(1)")) {
    m <- eval(bquote(jaba_model({
      s ~ .(str2lang(prior))
      k ~ normal(0, 3, dim = c(J, 2)) |> ordered()
      th ~ normal(0, 1, dim = N) |> latent()
      y ~ ordered_logistic(s * th[person], k[item, ] * s) |> manifest()
    })))
    expect_no_error(dsl_translate(m, d))
  }
})

test_that("the transform of a parameter for jaba.torch: the list in gllvam_bijector_of()", {
  old <- function(dist) {
    if (dist %in% c("lognormal", "half_normal", "half_t", "exponential", "gamma", "inv_gamma", "pc_sd", "pc_prec", "weibull", "half_flat", "normal_above_0")) "log"
    else if (dist %in% c("beta")) "logit" else if (dist %in% c("uniform")) "interval" else if (dist %in% c("dirichlet")) "simplex"
    else if (dist %in% c("lkj_corr")) "corr" else if (dist %in% c("inv_wishart")) "cov" else "identity"
  }
  all <- c(words, "normal_above_0")
  changed <- pick(all, \(w) old(w) != gllvam_bijector_of(w))
  # These three used to be identity. jaba.torch did not take them as the prior of a parameter then, so the export did
  # not change.
  # It takes half_t_var() now, with log
  expect_setequal(changed, c("beta_proportion", "half_t_var", "wishart"))
  expect_identical(vapply(changed[order(changed)], gllvam_bijector_of, ""), c(beta_proportion = "logit", half_t_var = "log", wishart = "cov"))
})

test_that("arguments that only set the place: the list in gllvam_shape_args()", {
  old <- c("normal", "lognormal", "student_t", "logistic", "multi_normal")
  # mu of these three also sets only the location. jaba.torch does not take them as the prior of a parameter
  differs(pick(words, \(w) length(dist_place_args(w)) > 0L), old, more = c("double_exponential", "asymmetric_laplace", "shash"))
  for (w in c(old, "shash")) expect_identical(dist_place_args(w), "mu", label = w)
  # lower of uniform() also sets the scale
  expect_identical(dist_place_args("uniform"), character())
  expect_identical(names(gllvam_shape_args(list(dist = "student_t", args = list(nu = 4, mu = quote(m), sigma = 1)))), c("nu", "sigma"))
  expect_identical(names(gllvam_shape_args(list(args = list(a = 1)))), "a")
})

test_that("symmetric words and words with one prior per element: inv_centred and inv_elementwise", {
  centred <- c("normal", "student_t", "logistic", "double_exponential", "cauchy")
  # cauchy and half_cauchy are not distributions of the language
  differs(pick(words, \(w) dist_of_word(w)$symmetric), centred, less = "cauchy")
  for (w in setdiff(centred, "cauchy")) expect_identical(all.vars(dist_of_word(w)$location), "mu", label = w)
  expect_false(dist_of_word("asymmetric_laplace")$symmetric)
  elementwise <- c(centred, "lognormal", "half_normal", "half_t", "half_cauchy", "exponential", "gamma", "inv_gamma", "beta", "beta_proportion",
    "uniform", "weibull", "pc_sd", "pc_prec", "flat", "half_flat", "asymmetric_laplace", "shash")
  # half_t_var was missed before. loglik is written for observed rows only, so it is never the prior of an unknown
  differs(pick(words, dist_by_element), elementwise, more = c("half_t_var", "loglik"), less = c("cauchy", "half_cauchy"))
})

test_that("a registered distribution has a sign symmetry only when it says that it is symmetric", {
  # The name cauchy used to count as symmetric, even with its centre at 3
  register_distribution("cauchy", c("location", "scale"), log_prob = \(x, location, scale) dcauchy(x, location, scale, log = TRUE))
  register_distribution("t_record_cauchy", c("location", "scale"), log_prob = \(x, location, scale) dcauchy(x, location, scale, log = TRUE),
    location = "location", scale = "scale", symmetric = TRUE)
  d <- list(y = sin(1:12), item = rep(1:3, 4), person = rep(1:4, each = 3))
  sign <- function(prior) {
    types(jaba_graph(eval(bquote(jaba_model({
      l ~ .(str2lang(prior))
      th ~ normal(0, 1, dim = 4)
      y ~ normal(l[item] * th[person], 1) |> manifest()
    }))), d))
  }
  expect_identical(sign("normal(0, 1, dim = 3)"), "sign")
  expect_identical(sign("normal(3, 1, dim = 3)"), character())
  expect_identical(sign("cauchy(3, 1, dim = 3)"), character())
  expect_identical(sign("cauchy(0, 1, dim = 3)"), character())
  expect_identical(sign("t_record_cauchy(0, 1, dim = 3)"), "sign")
  expect_identical(sign("t_record_cauchy(3, 1, dim = 3)"), character())
})

test_that("label switching is seen with a half_t_var() prior, and with a registered one", {
  register_distribution("t_record_half", "scale", log_prob = \(x, scale) log(2) + dnorm(x, 0, scale, log = TRUE),
    random = \(n, scale) abs(rnorm(n, 0, scale)), support = c(0, Inf))
  permutes <- function(prior) {
    m <- eval(bquote(jaba_model({
      w ~ dirichlet(c(1, 1))
      m ~ normal(0, 2, dim = 2)
      s ~ .(str2lang(prior))
      z ~ categorical(w, dim = N) |> latent()
      y ~ normal(m[z], s[z]) |> manifest()
    })))
    "permute" %in% types(jaba_graph(m, list(y = sin(1:20), N = 20)))
  }
  expect_true(permutes("half_t(3, 1, dim = 2)"))
  expect_true(permutes("half_t_var(3, 1, dim = 2)"))
  expect_true(permutes("t_record_half(1, dim = 2)"))
})

test_that("supports of the densities: ir_positive_dists and the lists in ir_dist_support()", {
  old <- function(dist) {
    if (dist %in% c("dgamma", "dexp", "dlnorm", "dinvgamma", "dweib", "dhalfflat", "dpc_sd", "dpc_prec")) return(c(0, Inf))
    if (dist %in% c("dbeta", "dbern", "ddirch")) return(c(0, 1))
    if (dist %in% c("dpois", "dzipois", "dbin", "dnegbin")) return(c(0, Inf))
    if (dist %in% c("dcat", "dcatlogit")) return(c(1, Inf))
    registered[[dist]]$support %||% c(-Inf, Inf)
  }
  # The four ordinal ones have the categories 1..K, as dcat; it used to be (-Inf, Inf)
  ordinal <- c("dordlogit", "dordprobit", "dpcm", "dtppcm")
  expect_setequal(pick(densities, \(d) !identical(old(d), ir_dist_support(d))), ordinal)
  for (d in ordinal) expect_identical(ir_dist_support(d), c(1, Inf), label = d)
  expect_identical(ir_dist_support(NA_character_), c(-Inf, Inf))
  m <- jaba_model({
    z ~ ordered_logistic(0, c(-1, 1), dim = 3) |> enumerate()
    y ~ normal(z, 1) |> manifest()
  })
  d <- list(y = c(1, 2, 3))
  expect_identical(ir_var_support(ir_compile(dsl_translate(m, d)$code, d), "z")$support, c(1, Inf))
})

test_that("densities whose values can be listed: ir_discrete_dists", {
  differs(pick(densities, ir_dist_listed), c("dcat", "dcatlogit", "dbern"), more = c("dordlogit", "dordprobit", "dpcm", "dtppcm"))
  # Only those with the values 1..K have classes; the values of dbern are 0 and 1 from its range
  expect_setequal(pick(densities, \(d) !is.null(ir_dist(d)$classes)), c("dcat", "dcatlogit", "dordlogit", "dordprobit", "dpcm", "dtppcm"))
  expect_false(ir_dist_listed("dpois"))
})

test_that("an ordinal class variable with three classes gets the answer of a categorical one", {
  d <- list(N = 8, J = 3, person = rep(1:8, 3), item = rep(1:3, each = 8), y = sin(1:24))
  origin <- function(z) {
    m <- eval(bquote(jaba_model({
      a ~ normal(0, 2, dim = J)
      b ~ normal(0, 2, dim = J)
      z ~ .(z)
      y ~ normal(a[item] + b[item] * z[person], 1) |> manifest()
    })))
    graph_origin(integrate_out(jaba_graph(m, d), z))
  }
  categorical <- origin(quote(categorical(c(.3, .4, .3), dim = N)))
  expect_identical(categorical$status, "fixed")
  for (z in c(quote(ordered_logistic(0, c(-1, 1), dim = N)), quote(ordered_probit(0, c(-1, 1), dim = N)), quote(partial_credit(0, c(-1, 1), dim = N)))) {
    expect_identical(origin(z), categorical, label = deparse1(z))
  }
  # Whole numbers without an end are still not read
  expect_identical(origin(quote(poisson(2, dim = N)))$status, "not read")
})

test_that("vector arguments and densities of a whole row: ir_vector_args and the list in ir_check_scalar_rows()", {
  old <- list(dcat = "prob", dcatlogit = "z", dordlogit = "cut", dordprobit = "cut", dpcm = "cut", dtppcm = c("cut", "disc"), dinterval = "c")
  whole <- c("dmnorm", "ddirch", "dwish", "dinvwish")
  expect_setequal(pick(names(dist_spec), \(d) dist_spec[[d]]$out != "scalar"), whole)
  # The four whose row is a vector or a matrix were not in the old list, and the check does not look at them
  expect_setequal(pick(names(dist_spec), \(d) !identical(old[[d]], dist_spec[[d]]$vec)), whole)
})

test_that("draws and means: sim_dists and mean_dists", {
  drawn <- c("dnorm", "dlnorm", "dbern", "dbin", "dpois", "dexp", "dgamma", "dbeta", "dunif", "dlogis", "dt", "dweib", "dnegbin", "dshash", "dald",
    "dinvgamma", "dzipois", "dpc_sd", "dpc_prec", "dmnorm", "ddirch", "dwish", "dinvwish", "dinterval", "dcat", "dordlogit", "dordprobit", "dpcm",
    "dtppcm", "dcatlogit")
  differs(pick(names(dist_spec), \(d) !is.null(dist_spec[[d]]$rand)), drawn)
  by_row <- c("dmnorm", "ddirch", "dwish", "dinvwish", "dinterval", "dcat", "dordlogit", "dordprobit", "dpcm", "dtppcm", "dcatlogit")
  differs(pick(names(dist_spec), \(d) !is.null(dist_spec[[d]]$vec)), by_row)
  mean <- c("dnorm", "dlnorm", "dbern", "dbin", "dpois", "dexp", "dgamma", "dbeta", "dunif", "dlogis", "dt", "dweib", "dnegbin", "dald", "dinvgamma",
    "dzipois", "dmnorm")
  differs(pick(names(dist_spec), \(d) !is.null(dist_spec[[d]]$mean)), mean)
  differs(pick(names(dist_spec), \(d) !is.null(dist_spec[[d]]$prob)), c("dcat", "dordlogit", "dordprobit", "dpcm", "dtppcm", "dcatlogit"))
})

test_that("register_distribution() checks what it is told about place, scale and symmetry", {
  lp <- \(x, mu, s) stats::dlogis(x, mu, s, log = TRUE)
  expect_error(register_distribution("t_record_x", c("mu", "s"), lp, location = "m"), "`location` must be text written with the arguments mu, s, like \"mu\"", fixed = TRUE)
  expect_error(register_distribution("t_record_x", c("mu", "s"), lp, scale = quote(s)), "`scale` must be text written with the arguments mu, s, like \"1 / s\"", fixed = TRUE)
  expect_error(register_distribution("t_record_x", c("mu", "s"), lp, scale = "s", symmetric = TRUE), "`symmetric = TRUE` needs `location`", fixed = TRUE)
  expect_false("d_t_record_x" %in% names(registered_distributions()))
  register_distribution("t_record_x", c("mu", "rate"), \(x, mu, rate) stats::dlogis(x, mu, 1 / rate, log = TRUE), location = "mu", scale = "1 / rate")
  expect_identical(ir_dist("d_t_record_x")$scale, quote(1 / rate))
  expect_false(dist_of_word("t_record_x")$symmetric)
})

# Open to plugins: one registered like logistic() must give the answers of the built-in one
test_that("a registered copy of logistic() gets the answers of the built-in one", {
  register_distribution("t_record_logis", c("mu", "s"), log_prob = \(x, mu, s) stats::dlogis(x, mu, s, log = TRUE),
    random = \(n, mu, s) stats::rlogis(n, mu, s), location = "mu", scale = "s", symmetric = TRUE, mean = \(mu, s) mu)
  # One registered with only the density and the draws states nothing
  register_distribution("t_record_bare", c("mu", "s"), log_prob = \(x, mu, s) stats::dlogis(x, mu, s, log = TRUE),
    random = \(n, mu, s) stats::rlogis(n, mu, s))
  d <- c(list(N = 12, J = 4), as.list(expand.grid(person = 1:12, item = 1:4)))
  d$y <- sin(1:48)
  graph <- function(word) {
    jaba_graph(eval(bquote(jaba_model({
      b ~ normal(0, 2, dim = J)
      l ~ .(as.name(word))(0, 1, dim = J)
      s ~ half_normal(1)
      theta ~ .(as.name(word))(0, s, dim = N)
      y ~ .(as.name(word))(b[item] + l[item] * theta[person], 1) |> manifest()
    }))), d)
  }
  g <- lapply(c(built_in = "logistic", copy = "t_record_logis", bare = "t_record_bare"), graph)
  # Location and scale: theta, which is integrated out, and the observed line
  origin <- lapply(g, \(x) graph_origin(integrate_out(x, theta)))
  expect_identical(origin$built_in$status, "not fixed")
  expect_identical(origin$copy, origin$built_in)
  expect_identical(origin$bare$status, "not read")
  # Symmetry: l and theta change sign together
  expect_identical(types(g$built_in), "sign")
  expect_identical(graph_symmetries(g$copy), graph_symmetries(g$built_in))
  expect_identical(types(g$bare), character())
  # The same seed draws the same data
  expect_identical(simulate(g$copy, seed = 5), simulate(g$built_in, seed = 5))
  # Prediction needs the mean
  at <- lapply(1:3, \(i) attr(simulate(g$built_in, seed = i)[[1L]], "truth"))
  fit <- \(x) structure(list(values = at), jaba_graph = x, jaba_method = graph_method("gibbs"), class = c("jaba_graph_fit", "record_fit"))
  registerS3method("fit_worlds", "record_fit", \(f) list(n = length(f$values), values = \(s) f$values[[s]], weight = NULL), envir = asNamespace("jaba.graph"))
  expect_identical(predict(fit(g$copy)), predict(fit(g$built_in)))
  expect_error(predict(fit(g$bare)), "the mean of its distribution is not known. Give it with register_distribution(mean = )", fixed = TRUE)
})

test_that("the matrix distributions take their arguments by name, so a precision is never read as a covariance", {
  d <- list(x = c(0, 0), m = c(0, 0), P = diag(2), W = diag(2))
  expect_error(ir_compile(quote({x[1:2] ~ dmnorm(m[1:2], P[1:2, 1:2])}), d), "takes its arguments by name, mean =, cov =", fixed = TRUE)
  expect_error(ir_compile(quote({x[1:2] ~ dmnorm(mean = m[1:2], P[1:2, 1:2])}), d), "takes its arguments by name", fixed = TRUE)
  expect_error(ir_compile(quote({x[1:2] ~ dmnorm(mean = m[1:2], prec = P[1:2, 1:2])}), d), "no parameter `prec`", fixed = TRUE)
  expect_error(ir_compile(quote({W[1:2, 1:2] ~ dwish(P[1:2, 1:2], 4)}), d), "takes its arguments by name, df =, scale =", fixed = TRUE)
  expect_identical(ir_compile(quote({x[1:2] ~ dmnorm(mean = m[1:2], cov = P[1:2, 1:2])}), d)$decls[[1L]]$dist, "dmnorm")
  expect_error(ir_compile(quote({logit(p) <- m[1]}), d), "the left side must be a variable, without a function", fixed = TRUE)
})

test_that("the formula of every density, and its tails, agree with the reference densities", {
  env <- list2env(list(softplus = \(x) log1p(exp(x)), log_cosh = \(x) log(cosh(x)), log_pnorm = \(x) stats::pnorm(x, log.p = TRUE)), parent = baseenv())
  at <- list(mean = 0.3, sd = 1.4, meanlog = 0.2, sdlog = 0.7, location = -0.2, scale = 1.3, df = 4, mu = 0.1, sigma = 0.8, rate = 1.7, shape = 2.2,
    shape1 = 1.5, shape2 = 2.5, tau = 0.9, nu = 0.3, prob = 0.35, size = 6, lambda = 2.1, zi = 0.2)
  checked <- character()
  for (d in names(Filter(\(r) !is.null(r$formula), dist_spec))) {
    r <- dist_spec[[d]]
    a <- at[setdiff(all.vars(r$formula), "x")]
    x <- if (d == "dbern") 0:1 else if (r$discrete) 0:5 else if (identical(r$support, c(0, 1))) c(0.2, 0.7) else if (r$support[1L] == 0) c(0.3, 2) else c(-1.5, 0.4, 2)
    value <- \(e) eval(do.call(substitute, list(e, a)), list(x = x), env)
    expect_equal(value(r$formula), vapply(x, ref_dists[[d]]$logd, 1, a = a), tolerance = 1e-10, label = d)
    if (!is.null(r$tails)) {
      expect_equal(value(r$tails$lower), vapply(x, ref_dists[[d]]$lcdf, 1, a = a, lower = TRUE), tolerance = 1e-10, label = paste(d, "below"))
      expect_equal(value(r$tails$upper), vapply(x, ref_dists[[d]]$lcdf, 1, a = a, lower = FALSE), tolerance = 1e-10, label = paste(d, "above"))
    }
    checked <- c(checked, d)
  }
  expect_gt(length(checked), 14L)
})
