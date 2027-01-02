# The facts of the distributions, one record for each. There are two tables, because some words share a density
# (half_normal is a truncated dnorm, beta_proportion is dbeta): dist_spec has the densities (names of the IR), dsl_dists
# the words (names that a user writes). A registered distribution (R/register.R) has the same kind of record.
# Other files keep no list of distribution names; they read this one with ir_dist() and dist_of_word().
# The log densities are here as expressions (formula), for an engine that differentiates them. R/ir_logjoint.R has its own:
# that is the independent reference and shares nothing with this file. Names of Stan, classes of torch and conjugate steps are not here either

# ---- Densities ----

# The facts of one density; a misspelt field stops. No field name is the start of another one ($ matches the start of
# a name)
# - args: names of the arguments, the same as those of the density in R/ir_logjoint.R
# - support: the range of x. discrete: x is a whole number. classes(a): K, when x is 1..K
# - location, scale: expressions in the arguments, x = location + scale * z; with log = TRUE, log(x) = location +
#   scale * z
# - vec: arguments that take a vector or a matrix. out: the shape of one draw (scalar, vector, matrix)
# - rand(n, a): n draws; mean(n, a): the mean. a has the evaluated arguments. A density with vec is computed one row at a
#   time, and n is 1
# - prob(a): the probabilities of the categories 1..K; the mean is sum(k * prob)
# - formula: the log density, one expression in x and the arguments; tails = list(lower, upper): log P(x <= q) and log P(x > q), for
#   censored data. Only for densities that are smooth in their arguments; softplus(), log_cosh(), log_pnorm() and expm1() keep the tails
# - bugs: when BUGS writes the arguments in another way than args, list(pos = order of the positional arguments,
#   alt = other names). A value of alt is dist_alt(standard name, conversion); the conversion may use other arguments of
#   the same statement (from lambda to scale in dweib needs shape)
density_of <- function(args, support = c(-Inf, Inf), discrete = FALSE, classes = NULL, location = NULL, scale = NULL, log = FALSE,
    vec = NULL, out = "scalar", rand = NULL, mean = NULL, prob = NULL, bugs = NULL,
    formula = NULL, tails = NULL) {
  mget(names(formals()))
}

dist_alt <- function(to, expr) list(to = to, expr = expr)

sim_category <- function(z) sample.int(length(z), 1L, prob = exp(z - max(z)))
mean_softmax <- function(z) exp(z - max(z)) / sum(exp(z - max(z)))

dist_spec <- list(
  dnorm = density_of(c("mean", "sd"), location = quote(mean), scale = quote(sd),
    rand = \(n, a) stats::rnorm(n, a$mean, a$sd), mean = \(n, a) a$mean,
    bugs = list(pos = c("mean", "tau"), alt = list(tau = dist_alt("sd", quote(1 / sqrt(tau))), var = dist_alt("sd", quote(sqrt(var)))))),
  dlnorm = density_of(c("meanlog", "sdlog"), c(0, Inf), location = quote(meanlog), scale = quote(sdlog), log = TRUE,
    rand = \(n, a) stats::rlnorm(n, a$meanlog, a$sdlog), mean = \(n, a) exp(a$meanlog + a$sdlog^2 / 2),
    bugs = list(pos = c("meanlog", "taulog"), alt = list(taulog = dist_alt("sdlog", quote(1 / sqrt(taulog))),
      varlog = dist_alt("sdlog", quote(sqrt(varlog)))))),
  dlogis = density_of(c("location", "scale"), location = quote(location), scale = quote(scale),
    rand = \(n, a) stats::rlogis(n, a$location, a$scale), mean = \(n, a) a$location,
    bugs = list(pos = c("location", "rate"), alt = list(rate = dist_alt("scale", quote(1 / rate))))),
  dt = density_of(c("df", "mu", "sigma"), location = quote(mu), scale = quote(sigma),
    rand = \(n, a) a$mu + a$sigma * stats::rt(n, a$df), mean = \(n, a) ifelse(a$df > 1, a$mu, NaN),
    bugs = list(pos = c("mu", "tau", "df"), alt = list(tau = dist_alt("sigma", quote(1 / sqrt(tau))),
      sigma2 = dist_alt("sigma", quote(sqrt(sigma2)))))),
  dbern = density_of("prob", c(0, 1), discrete = TRUE, rand = \(n, a) stats::rbinom(n, 1, a$prob), mean = \(n, a) a$prob),
  dbin = density_of(c("prob", "size"), c(0, Inf), discrete = TRUE,
    rand = \(n, a) stats::rbinom(n, a$size, a$prob), mean = \(n, a) a$size * a$prob),
  dnegbin = density_of(c("prob", "size"), c(0, Inf), discrete = TRUE,
    rand = \(n, a) stats::rnbinom(n, size = a$size, prob = a$prob), mean = \(n, a) a$size * (1 - a$prob) / a$prob),
  dpois = density_of("lambda", c(0, Inf), discrete = TRUE, rand = \(n, a) stats::rpois(n, a$lambda), mean = \(n, a) a$lambda),
  # Categories 1 to K
  dcat = density_of("prob", c(1, Inf), discrete = TRUE, classes = \(a) length(a$prob), vec = "prob",
    rand = \(n, a) sample.int(length(a$prob), 1L, prob = as.numeric(a$prob)), prob = \(a) as.numeric(a$prob) / sum(a$prob)),
  dexp = density_of("rate", c(0, Inf), location = 0, scale = quote(1 / rate),
    rand = \(n, a) stats::rexp(n, a$rate), mean = \(n, a) 1 / a$rate,
    bugs = list(pos = "rate", alt = list(scale = dist_alt("rate", quote(1 / scale))))),
  dgamma = density_of(c("shape", "scale"), c(0, Inf), location = 0, scale = quote(scale),
    rand = \(n, a) stats::rgamma(n, a$shape, scale = a$scale), mean = \(n, a) a$shape * a$scale,
    bugs = list(pos = c("shape", "rate"), alt = list(rate = dist_alt("scale", quote(1 / rate))))),
  # 1 / x ~ Gamma(shape, rate = 1 / rate)
  dinvgamma = density_of(c("shape", "rate"), c(0, Inf), location = 0, scale = quote(1 / rate),
    rand = \(n, a) 1 / stats::rgamma(n, a$shape, rate = 1 / a$rate),
    mean = \(n, a) ifelse(a$shape > 1, 1 / (a$rate * (a$shape - 1)), Inf),
    bugs = list(pos = c("shape", "scale"), alt = list(scale = dist_alt("rate", quote(1 / scale))))),
  dweib = density_of(c("shape", "scale"), c(0, Inf), location = 0, scale = quote(scale),
    rand = \(n, a) stats::rweibull(n, a$shape, a$scale), mean = \(n, a) a$scale * gamma(1 + 1 / a$shape),
    bugs = list(pos = c("shape", "lambda"), alt = list(lambda = dist_alt("scale", quote(lambda^(-1 / shape))),
      rate = dist_alt("scale", quote(1 / rate))))),
  dbeta = density_of(c("shape1", "shape2"), c(0, 1), location = 0, scale = 1,
    rand = \(n, a) stats::rbeta(n, a$shape1, a$shape2), mean = \(n, a) a$shape1 / (a$shape1 + a$shape2)),
  # The range is (min, max). Both ends are arguments, so they are not in support; whoever reads it (ir_var_support(),
  # stan_limits()) puts them in
  dunif = density_of(c("min", "max"), location = quote(min), scale = quote(max - min),
    rand = \(n, a) stats::runif(n, a$min, a$max), mean = \(n, a) (a$min + a$max) / 2),
  dflat = density_of(character()),
  dhalfflat = density_of(character(), c(0, Inf)),
  ddirch = density_of("alpha", c(0, 1), vec = "alpha", out = "vector", rand = \(n, a) {
    x <- stats::rgamma(length(a$alpha), a$alpha)
    x / sum(x)
  }),
  # Multivariate. One row holds all elements of the left side (column-major)
  dmnorm = density_of(c("mean", "cov"), location = quote(mean), vec = c("mean", "cov"), out = "vector",
    rand = \(n, a) as.vector(a$mean + t(chol(as.matrix(a$cov))) %*% stats::rnorm(length(a$mean))), mean = \(n, a) as.vector(a$mean)),
  dwish = density_of(c("df", "scale"), vec = "scale", out = "matrix",
    rand = \(n, a) as.vector(stats::rWishart(1, a$df, as.matrix(a$scale))[, , 1])),
  dinvwish = density_of(c("df", "scale"), vec = "scale", out = "matrix",
    rand = \(n, a) as.vector(solve(stats::rWishart(1, a$df, solve(as.matrix(a$scale)))[, , 1]))),
  # Custom log-likelihood (loglik() of the embedded syntax): the log density of each row is ll itself
  dloglik = density_of("ll"),
  # Censored data: c ~ dinterval(t, cut). Not a density; the engines use the probability of the interval. Code 0 is
  # t <= c[1], and k is c[k] < t <= c[k + 1]
  dinterval = density_of(c("t", "c"), vec = "c", rand = \(n, a) findInterval(a$t, a$c, left.open = TRUE)),
  # Ordinal (GRM): categories 1..K, P(x <= k) = F(cut[k] - eta)
  dordlogit = density_of(c("eta", "cut"), c(1, Inf), discrete = TRUE, classes = \(a) length(a$cut) + 1L, vec = "cut",
    rand = \(n, a) 1L + sum(a$eta + stats::rlogis(1) > a$cut), prob = \(a) diff(c(0, stats::plogis(a$cut - a$eta), 1))),
  dordprobit = density_of(c("eta", "cut"), c(1, Inf), discrete = TRUE, classes = \(a) length(a$cut) + 1L, vec = "cut",
    rand = \(n, a) 1L + sum(a$eta + stats::rnorm(1) > a$cut), prob = \(a) diff(c(0, stats::pnorm(a$cut - a$eta), 1))),
  # Partial credit (PCM / GPCM): categories 1..K, log P(k) ∝ disc * sum_{h < k} (eta - cut[h])
  dpcm = density_of(c("eta", "cut", "disc"), c(1, Inf), discrete = TRUE, classes = \(a) length(a$cut) + 1L, vec = "cut",
    rand = \(n, a) sim_category(c(0, cumsum(a$disc * (a$eta - a$cut)))),
    prob = \(a) mean_softmax(c(0, cumsum(a$disc * (a$eta - a$cut))))),
  dtppcm = density_of(c("eta", "cut", "disc"), c(1, Inf), discrete = TRUE, classes = \(a) length(a$cut) + 1L, vec = c("cut", "disc"),
    rand = \(n, a) sim_category(c(0, cumsum(a$disc * (a$eta - a$cut)))),
    prob = \(a) mean_softmax(c(0, cumsum(a$disc * (a$eta - a$cut))))),
  dcatlogit = density_of("z", c(1, Inf), discrete = TRUE, classes = \(a) length(a$z), vec = "z",
    rand = \(n, a) sim_category(as.numeric(a$z)), prob = \(a) mean_softmax(as.numeric(a$z))),
  # SHASHo: sinh(tau * asinh((x - mu) / sigma) - nu) ~ N(0, 1)
  dshash = density_of(c("mu", "sigma", "nu", "tau"), location = quote(mu), scale = quote(sigma),
    rand = \(n, a) a$mu + a$sigma * sinh((asinh(stats::rnorm(n)) + a$nu) / a$tau)),
  # Asymmetric Laplace: (x - mu) / sigma is Exp(tau) with probability 1 - tau, otherwise -Exp(1 - tau)
  dald = density_of(c("mu", "sigma", "tau"), location = quote(mu), scale = quote(sigma),
    rand = \(n, a) {
      tau <- rep_len(a$tau, n)
      a$mu + a$sigma * ifelse(stats::runif(n) > tau, stats::rexp(n, tau), -stats::rexp(n, 1 - tau))
    }, mean = \(n, a) a$mu + a$sigma * ((1 - a$tau) / a$tau - a$tau / (1 - a$tau))),
  dzipois = density_of(c("lambda", "zi"), c(0, Inf), discrete = TRUE,
    rand = \(n, a) ifelse(stats::runif(n) < a$zi, 0L, stats::rpois(n, a$lambda)), mean = \(n, a) (1 - a$zi) * a$lambda),
  # sd ~ Exp(rate), the precision is 1 / sd^2
  dpc_sd = density_of(c("u", "alpha"), c(0, Inf), rand = \(n, a) stats::rexp(n, -log(a$alpha) / a$u)),
  dpc_prec = density_of(c("u", "alpha"), c(0, Inf), rand = \(n, a) 1 / stats::rexp(n, -log(a$alpha) / a$u)^2)
)

density_expressions <- list(
  dnorm = quote(-((x - mean) / sd)^2 / 2 - log(sd) - 0.91893853320467267),
  dlnorm = quote(-((log(x) - meanlog) / sdlog)^2 / 2 - log(sdlog) - log(x) - 0.91893853320467267),
  dlogis = quote(-(x - location) / scale - 2 * softplus(-(x - location) / scale) - log(scale)),
  dt = quote(lgamma((df + 1) / 2) - lgamma(df / 2) - log(df * 3.1415926535897931) / 2 - log(sigma) - (df + 1) / 2 * log1p(((x - mu) / sigma)^2 / df)),
  dexp = quote(log(rate) - rate * x),
  dgamma = quote((shape - 1) * log(x) - x / scale - lgamma(shape) - shape * log(scale)),
  dinvgamma = quote(-(shape + 1) * log(x) - 1 / (rate * x) - lgamma(shape) - shape * log(rate)),
  dweib = quote(log(shape / scale) + (shape - 1) * log(x / scale) - (x / scale)^shape),
  dbeta = quote(lgamma(shape1 + shape2) - lgamma(shape1) - lgamma(shape2) + (shape1 - 1) * log(x) + (shape2 - 1) * log1p(-x)),
  dshash = quote(-sinh(tau * asinh((x - mu) / sigma) - nu)^2 / 2 - 0.91893853320467267 + log_cosh(tau * asinh((x - mu) / sigma) - nu) +
    log(tau / sigma) - log1p(((x - mu) / sigma)^2) / 2),
  dbern = quote(log(x * prob + (1 - x) * (1 - prob))),
  dbin = quote(lgamma(size + 1) - lgamma(x + 1) - lgamma(size - x + 1) + x * log(prob) + (size - x) * log1p(-prob)),
  dnegbin = quote(lgamma(x + size) - lgamma(size) - lgamma(x + 1) + size * log(prob) + x * log1p(-prob)),
  dpois = quote(x * log(lambda) - lambda - lgamma(x + 1)),
  dzipois = quote((x == 0) * log(zi + (1 - zi) * exp(-lambda)) + (x > 0) * (log1p(-zi) + x * log(lambda) - lambda - lgamma(x + 1))))
density_tails <- list(
  dnorm = list(lower = quote(log_pnorm((x - mean) / sd)), upper = quote(log_pnorm((mean - x) / sd))),
  dlnorm = list(lower = quote(log_pnorm((log(x) - meanlog) / sdlog)), upper = quote(log_pnorm((meanlog - log(x)) / sdlog))),
  dlogis = list(lower = quote(-softplus((location - x) / scale)), upper = quote(-softplus((x - location) / scale))),
  dexp = list(lower = quote(log(-expm1(-rate * x))), upper = quote(-rate * x)),
  dweib = list(lower = quote(log(-expm1(-(x / scale)^shape))), upper = quote(-(x / scale)^shape)))
for (d in names(density_expressions)) dist_spec[[d]]$formula <- density_expressions[[d]]
for (d in names(density_tails)) dist_spec[[d]]$tails <- density_tails[[d]]
rm(density_expressions, density_tails, d)

# ---- Words ----

# Distributions: names of the arguments (those of PyMC and Stan, in the order of position), which of them are vectors
# (vec) or matrices (mat), the shape of one draw (out: scalar one number, vector of length K, matrix K x K, series a
# continuous series, markov a first-order discrete Markov chain), and the function that gives the standard form of
# the IR (ir; its arguments are translated expressions).
# Every argument must be written, except those in default (the value is filled in; NULL may be left out and is not filled
# in) and those in one_of (exactly one of the sets is written).
# dsl_match() checks this and fills in, so the later steps get complete arguments.
# symmetric: the density is symmetric about its location. This is stated for the word and not for the density, because
# dald is symmetric only when the word is double_exponential() (tau = 0.5)
dsl_dists <- list(
  normal = list(args = c("mu", "sigma"), symmetric = TRUE, ir = \(a) call("dnorm", mean = a$mu, sd = a$sigma)),
  lognormal = list(args = c("mu", "sigma"), ir = \(a) call("dlnorm", meanlog = a$mu, sdlog = a$sigma)),
  half_normal = list(args = "sigma", ir = \(a) call("T", call("dnorm", mean = 0, sd = a$sigma), 0, Inf)),
  student_t = list(args = c("nu", "mu", "sigma"), symmetric = TRUE, ir = \(a) call("dt", df = a$nu, mu = a$mu, sigma = a$sigma)),
  exponential = list(args = "lam", ir = \(a) call("dexp", rate = a$lam)),
  pc_sd = list(args = c("u", "alpha"), default = list(alpha = 0.01), ir = \(a) call("dpc_sd", u = a$u, alpha = a$alpha)),
  pc_prec = list(args = c("u", "alpha"), default = list(alpha = 0.01), ir = \(a) call("dpc_prec", u = a$u, alpha = a$alpha)),
  flat = list(args = character(0), ir = \(a) call("dflat")),
  half_flat = list(args = character(0), ir = \(a) call("dhalfflat")),
  gamma = list(args = c("alpha", "beta"), ir = \(a) call("dgamma", shape = a$alpha, scale = call("/", 1, a$beta))),
  # Inverse gamma (inv_gamma(alpha, beta) of Stan): density proportional to x^(-alpha-1) exp(-beta / x), beta is the scale.
  # dinvgamma of the IR is (shape, rate), and the scale in its density is 1 / rate, so rate = 1 / beta
  inv_gamma = list(args = c("alpha", "beta"), ir = \(a) call("dinvgamma", shape = a$alpha, rate = call("/", 1, a$beta))),
  beta = list(args = c("alpha", "beta"), ir = \(a) call("dbeta", shape1 = a$alpha, shape2 = a$beta)),
  uniform = list(args = c("lower", "upper"), ir = \(a) call("dunif", min = a$lower, max = a$upper)),
  bernoulli = list(args = c("p", "logit", "probit"), one_of = list("p", "logit", "probit"),
    ir = \(a) call("dbern", prob = dsl_prob(a))),
  binomial = list(args = c("n", "p", "logit", "probit"), one_of = list("p", "logit", "probit"),
    ir = \(a) call("dbin", prob = dsl_prob(a), size = a$n)),
  # Ordinal responses (GRM, cumulative logit / probit): categories 1..K, P(y <= k) = F(cutpoints[k] - eta)
  # scale = (HETOP, heteroskedastic ordinal): P(y <= k) = F((cutpoints[k] - eta) / scale)
  ordered_logistic = list(args = c("eta", "cutpoints", "scale"), default = list(scale = NULL), vec = "cutpoints",
    ir = \(a) dsl_ord("dordlogit", a)),
  ordered_probit = list(args = c("eta", "cutpoints", "scale"), default = list(scale = NULL), vec = "cutpoints",
    ir = \(a) dsl_ord("dordprobit", a)),
  # Partial credit (PCM; GPCM when disc is given): categories 1..K, log P(y = k) ∝ sum_{h < k} disc * (eta - steps[h]);
  # when disc is a whole row (a[item, ]), each step has its own slope (TPPCM)
  partial_credit = list(args = c("eta", "steps", "disc"), default = list(disc = NULL), vec = "steps", vec_maybe = "disc",
    ir = \(a) call(if (dsl_has_range(a$disc)) "dtppcm" else "dpcm", eta = a$eta, cut = a$steps, disc = a$disc %||% 1)),
  # sinh-arcsinh (Jones & Pewsey 2009): skew is the skewness (0 symmetric), tail the tails (1 normal, < 1 heavy tails)
  shash = list(args = c("mu", "sigma", "skew", "tail"), default = list(skew = 0, tail = 1),
    ir = \(a) call("dshash", mu = a$mu, sigma = a$sigma, nu = a$skew, tau = a$tail)),
  # Asymmetric Laplace (working likelihood of quantile regression): mu is the p quantile
  # Laplace (double_exponential(mu, sigma) of Stan): density exp(-|x - mu| / sigma) / (2 sigma).
  # Equal to dald(mu, sigma / 2, tau = 0.5): tau (1 - tau) / s * exp(-0.5 |x - mu| / s), s = sigma / 2
  double_exponential = list(args = c("mu", "sigma"), symmetric = TRUE,
    ir = \(a) call("dald", mu = a$mu, sigma = call("/", a$sigma, 2), tau = 0.5)),
  asymmetric_laplace = list(args = c("mu", "sigma", "p"), ir = \(a) call("dald", mu = a$mu, sigma = a$sigma, tau = a$p)),
  poisson = list(args = c("mu", "log"), one_of = list("mu", "log"), ir = \(a) call("dpois", lambda = dsl_mean(a))),
  # Negative binomial (neg_binomial_2 of Stan, theta of glm.nb): mean mu, variance mu + mu^2 / phi
  negative_binomial = list(args = c("mu", "phi", "log"), one_of = list("mu", "log"),
    ir = \(a) call("dnegbin", prob = call("/", a$phi, call("+", a$phi, dsl_mean(a))), size = a$phi)),
  # Zero-inflated Poisson: zi is the probability of a structural zero
  zero_inflated_poisson = list(args = c("mu", "zi", "log"), one_of = list("mu", "log"),
    ir = \(a) call("dzipois", lambda = dsl_mean(a), zi = a$zi)),
  # Weibull (shape and scale of R)
  weibull = list(args = c("shape", "scale"), ir = \(a) call("dweib", shape = a$shape, scale = a$scale)),
  logistic = list(args = c("mu", "s"), symmetric = TRUE, ir = \(a) call("dlogis", location = a$mu, scale = a$s)),
  # Beta regression (betareg, beta_family of glmmTMB): mean mu, precision phi
  beta_proportion = list(args = c("mu", "phi"), ir = \(a) {
    call("dbeta", shape1 = call("*", a$mu, a$phi), shape2 = call("*", call("-", 1, a$mu), a$phi))
  }),
  # Categorical: p = probabilities (they are normalized), or logit = the logit of each category (nominal response model,
  # multinomial logit)
  categorical = list(args = c("p", "logit"), one_of = list("p", "logit"), vec = c("p", "logit"),
    ir = \(a) if (is.null(a$logit)) call("dcat", prob = a$p) else call("dcatlogit", z = a$logit)),
  # Correlation matrix (LKJ; Lewandowski et al. 2009): R ~ lkj_corr(eta, dim = K)
  lkj_corr = list(args = "eta", default = list(eta = 1), out = "corr"),
  dirichlet = list(args = "alpha", vec = "alpha", out = "vector", ir = \(a) call("ddirch", alpha = a$alpha)),
  # Multivariate normal with cov =, with prec =, or with sd = and corr = (takes lkj_corr() directly).
  # dsl_dist_stmt() first makes cov from sd and corr, so only cov or prec reaches ir
  multi_normal = list(args = c("mu", "cov", "prec", "sd", "corr"), one_of = list("cov", "prec", c("sd", "corr")),
    vec = c("mu", "sd"), mat = c("cov", "prec", "corr"), out = "vector",
    ir = \(a) call("dmnorm", mean = a$mu, cov = a$cov %||% call("inverse", a$prec))),
  # wishart(nu, Sigma) and inv_wishart(nu, Sigma) of Stan: Sigma is the scale matrix
  wishart = list(args = c("nu", "Sigma"), mat = "Sigma", out = "matrix", ir = \(a) call("dwish", df = a$nu, scale = a$Sigma)),
  inv_wishart = list(args = c("nu", "Sigma"), mat = "Sigma", out = "matrix",
    ir = \(a) call("dinvwish", df = a$nu, scale = a$Sigma)),
  # Custom log-likelihood (general(ll) of SAS NLMIXED): y ~ loglik(expr, observed = TRUE)
  loglik = list(args = "ll", ir = \(a) call("dloglik", ll = a$ll)),
  # Stationary AR(1) with mean 0: first time point N(0, sigma / sqrt(1 - rho^2)), then N(rho * x[t - 1], sigma)
  ar1 = list(args = c("rho", "sigma"), out = "series", ir = list(
    first = \(a) call("dnorm", mean = 0, sd = call("/", a$sigma, call("sqrt", call("-", 1, call("^", a$rho, 2))))),
    step = \(a, prev) call("dnorm", mean = call("*", a$rho, prev), sd = a$sigma))),
  # Random walk: first time point N(0, init_sigma), then N(x[t - 1], sigma)
  random_walk = list(args = c("sigma", "init_sigma"), out = "series", ir = list(
    first = \(a) call("dnorm", mean = 0, sd = a$init_sigma),
    step = \(a, prev) call("dnorm", mean = prev, sd = a$sigma))),
  # First-order discrete Markov chain (LTA / HMM): z ~ markov(init = pi0, trans = P, dim = T or c(N, T)) |> enumerate()
  markov = list(args = c("init", "trans"), vec = "init", mat = "trans", out = "markov")
)


# The built-in words and the registered ones (register_distribution()), which become d_<name>(argument = ...) in the IR.
# cens_<density> is not a word: an engine writes it for censor()
dsl_dist_table <- function() {
  own <- grep("^d_cens_", ls(registered), value = TRUE, invert = TRUE)
  c(dsl_dists, lapply(stats::setNames(own, sub("^d_", "", own)), \(nm) {
    args <- registered[[nm]]$args
    list(args = args, symmetric = registered[[nm]]$symmetric, ir = \(a) as.call(c(list(as.name(nm)), a[args])))
  }))
}

# ---- Reading the two tables ----

# The record of an IR name, built-in or registered alike (exported for the engines). An unknown name stops
ir_dist <- function(dist) {
  named <- is.character(dist) && length(dist) == 1L && !is.na(dist) && nzchar(dist)
  (if (named) dist_spec[[dist]] %||% registered[[dist]]) %||% stop(sprintf("jaba: unknown distribution %s()", toString(dist)), call. = FALSE)
}

# The range of the density itself (before truncation)
ir_dist_support <- function(dist) if (is.na(dist) || !nzchar(dist)) c(-Inf, Inf) else ir_dist(dist)$support

# Densities whose values can be listed one by one: 1..K (with classes), or whole numbers in a finite range (0 and 1
# of dbern)
ir_dist_listed <- function(dist) {
  r <- ir_dist(dist)
  r$discrete && (!is.null(r$classes) || all(is.finite(r$support)))
}

# The facts of a word: put the names of its arguments into ir and read the record of that density; T() cuts the range, and
# location and scale are written with the arguments of the word. Only expressions are read; no value is tried.
# For a word without one single ir (lkj_corr, markov, ar1, random_walk) only out is known. A name that is not a word
# (a node without a distribution) gives NULL
dist_of_word <- function(word, table = dsl_dist_table()) {
  w <- if (length(word) == 1L) table[[word]]
  if (is.null(w)) return(NULL)
  out <- w$out %||% "scalar"
  if (!is.function(w$ir)) return(list(support = c(-Inf, Inf), discrete = out == "markov", symmetric = FALSE, out = out))
  e <- w$ir(lapply(stats::setNames(nm = w$args), as.name))
  cut <- identical(e[[1L]], as.name("T"))
  d <- if (cut) e[[2L]] else e
  r <- ir_dist(as.character(d[[1L]]))
  for (f in c("location", "scale")) if (!is.null(r[[f]])) r[[f]] <- do.call(substitute, list(r[[f]], as.list(d)[-1L]))
  if (cut) r$support <- c(max(r$support[1L], e[[3L]]), min(r$support[2L], e[[4L]]))
  c(r[c("support", "discrete", "classes", "location", "scale", "log")], list(symmetric = isTRUE(w$symmetric), out = out, vec = w$vec))
}

# One answer for each name; FALSE for a name that is not a word
dist_is_discrete <- function(dist) {
  table <- dsl_dist_table()
  vapply(dist, \(d) isTRUE(dist_of_word(d, table)$discrete), NA, USE.NAMES = FALSE)
}

# The range of a continuous word. Not given for whole numbers: 0 has a probability, so a lower end of 0 does not mean
# positive
dist_range <- function(dist) {
  w <- dist_of_word(dist)
  if (isFALSE(w$discrete)) w$support else c(-Inf, Inf)
}

# The value is always positive: continuous, with the range (0, Inf)
dist_is_positive <- function(dist) vapply(dist, \(d) identical(dist_range(d), c(0, Inf)), NA, USE.NAMES = FALSE)

# Every element has its own prior: one draw is one number, and every argument is one number too
dist_by_element <- function(dist) {
  w <- dist_of_word(dist)
  isFALSE(w$discrete) && w$out == "scalar" && is.null(w$vec)
}

# Arguments that set only the location: in location and not in scale (lower of uniform() also sets the scale, so it
# is not one)
dist_place_args <- function(dist) {
  w <- dist_of_word(dist)
  setdiff(all.vars(w$location), all.vars(w$scale))
}

# What one draw gives (out of dsl_dists), one answer for each name; "scalar" when it is no vector, matrix or series
dist_out <- function(dist) vapply(dist, \(d) dsl_dists[[d]]$out %||% "scalar", "", USE.NAMES = FALSE)
dist_is_chain <- function(dist) dist_out(dist) %in% c("series", "markov")

# ---- From the BUGS form to the standard arguments ----

# One distribution call -> list(dist, args), with args named by the standard parameterization
# Positional arguments fill, in order, the positions not yet taken by named arguments (or their alternative names):
# the 0 of dnorm(0, sd = 1) is mean
standardize_dist <- function(call) {
  dist <- as.character(call[[1]])
  spec <- ir_dist(dist)
  canon <- spec$args
  alt <- spec$bugs$alt
  args <- as.list(call)[-1]
  arg_names <- names(args)
  if (is.null(arg_names)) arg_names <- rep("", length(args))
  named <- arg_names[arg_names != ""]
  # Giving the standard name sd also takes the positions of the alternative names that target sd (tau, var)
  covers <- unlist(lapply(names(alt), \(a) if (alt[[a]]$to %in% named) a))
  free_pos <- setdiff(spec$bugs$pos %||% canon, c(named, covers))
  unnamed <- which(arg_names == "")
  # By position BUGS reads the matrix of dmnorm() as a precision and that of dwish() as an inverse scale, so a guess here could
  # exchange a precision with a covariance
  if (length(unnamed) > 0L && dist %in% c("dmnorm", "dwish", "dinvwish")) {
    stop(sprintf("jaba: %s() takes its arguments by name, %s: %s", dist, paste(canon, "=", collapse = ", "), deparse1(call)), call. = FALSE)
  }
  if (length(unnamed) > length(free_pos)) {
    stop(sprintf("jaba: too many arguments in %s", deparse1(call)), call. = FALSE)
  }
  arg_names[unnamed] <- free_pos[seq_along(unnamed)]
  names(args) <- arg_names
  unknown <- setdiff(arg_names, c(canon, names(alt)))
  if (length(unknown) > 0) {
    stop(sprintf("jaba: %s() has no parameter `%s`", dist, unknown[1]), call. = FALSE)
  }
  out <- list()
  for (nm in canon) {
    if (nm %in% arg_names) {
      out[[nm]] <- args[[nm]]
      next
    }
    alt_nm <- names(alt)[vapply(alt, \(a) a$to == nm, logical(1))]
    alt_nm <- intersect(alt_nm, arg_names)
    if (length(alt_nm) == 0) {
      stop(sprintf("jaba: %s needs `%s`", deparse1(call), nm), call. = FALSE)
    }
    out[[nm]] <- do.call(substitute, list(alt[[alt_nm[1]]]$expr, args))
  }
  list(dist = dist, args = out)
}
