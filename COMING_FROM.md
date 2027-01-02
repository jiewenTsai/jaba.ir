# Coming from another program

Three sections: lavaan, mirt / TAM / GDINA, Stan / JAGS / PyMC. Each entry has the line of the other program, the jaba
lines, and what to call for the result. Every jaba block was run on 2027-01-02 (jaba.graph 0.8.1, jaba.torch 1.0.0,
jaba.rcpp 0.12.0, jaba.nuts 0.2.0); the numbers and times are the ones seen, on one CPU thread. All blocks start with
`library(jaba.graph); library(jaba.torch); library(jaba.rcpp); library(jaba.nuts)`.

Two rules hold everywhere. The data are in **long format**: one row per answer, with an index column for the person and
one for the item. A statement with data on its left ends in `|> manifest()`.

## From lavaan

Data for the first three entries: the nine tests of Holzinger and Swineford, 301 persons.

```r
HS <- lavaan::HolzingerSwineford1939
Y <- as.matrix(HS[, paste0("x", 1:9)]); N <- nrow(Y); J <- 9
d <- list(y = c(Y), person = rep(1:N, times = J), item = rep(1:J, each = N), N = N, J = J,
  fac = rep(1:3, each = 3),                       # the factor of each item
  zero = rep(0, 3), I3 = diag(3),
  lamfix = c(1, NA, NA, 1, NA, NA, 1, NA, NA))    # 1 = marker loading, NA = free
ml <- variational(parameters = "point", prior = FALSE, seed = 1L)   # maximum likelihood
```

With `prior = FALSE` the priors of the parameters are left out, so the prior lines below only say which range a
parameter has. `ecm("ml")` gives the same estimates; it took 16 s where `ml` took 2 s on the first model.

### Three-factor CFA, marker loadings: `v =~ x1+x2+x3; t =~ x4+x5+x6; s =~ x7+x8+x9`

```r
cfa3 <- jaba_model({
  lam ~ normal(1, 1, dim = J) |> fix(lamfix)            # =~ ; fix() holds the markers at 1
  nu  ~ normal(0, 5, dim = J)                           # x1 ~ 1 (meanstructure = TRUE)
  psi ~ inv_gamma(2, 1, dim = J)                        # x1 ~~ x1, a variance
  Phi ~ inv_wishart(nu = 5, Sigma = I3)                 # v ~~ v, v ~~ t, ...
  eta ~ multi_normal(zero, cov = Phi, dim = N) |> latent()
  y   ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item])) |> manifest()
})
f <- fit(jaba_graph(cfa3, d), ml)                       # 2.2 s
```

| lavaan | jaba | seen |
|---|---|---|
| `logLik(fl)`, `AIC(fl)` | `logLik(f)`, `AIC(f)`, `BIC(f)` | -3737.745 (df 30) and 7535.49 in both |
| `parameterEstimates(fl)` | `coef(f)`, `confint(f)`, `summary(f)` | `lam[2]` 0.554, `lam[3]` 0.729 in both |
| `lavInspect(fl, "cov.lv")` | `matrix(coef(f)[grep("^Phi", names(coef(f)))], 3)` | 0.809, 0.408, 0.262, 0.979, 0.173, 0.384 in both |
| `lavPredict(fl)` | `predict(f, type = "eta")` | person 1, factor 1: -0.818 in both; rows are `eta[1, 1]`, `eta[2, 1]`, ... with `mean` and `sd` |

Standard errors come from the observed information: `lam[2]` has 0.109, which lavaan gives with
`information = "observed"` (its default, the expected information, gives 0.100). `confint()` is the
Wald interval for `ml` and for `ecm("ml")`, (0.339, 0.768) for `lam[2]` as in lavaan. After `variational()` with its default, the
posterior, it is taken from 1000 draws, (0.395, 0.856); the priors count there.

### Two groups, equal loadings: `cfa(mod, HS, group = "school", group.equal = "loadings")`

A parameter that differs between groups gets a group dimension and is read with `grp`. A parameter that is equal has none.
`inv_wishart()` gives one matrix, so a covariance matrix per group is written as regressions: each factor on the ones before
it, with slopes and an sd for each group. The likelihood is that of a free covariance matrix per group.

```r
d$grp <- as.integer(HS$school == "Grant-White") + 1L; d$G <- 2        # one value per person
metric <- jaba_model({
  lam ~ normal(1, 1, dim = J) |> fix(lamfix)            # no group dimension: equal loadings
  nu  ~ normal(0, 5, dim = c(J, G))
  psi ~ inv_gamma(2, 1, dim = c(J, G))
  s1  ~ half_normal(2, dim = G); s2 ~ half_normal(2, dim = G); s3 ~ half_normal(2, dim = G)
  b21 ~ normal(0, 1, dim = G); b31 ~ normal(0, 1, dim = G); b32 ~ normal(0, 1, dim = G)
  f1  ~ normal(0, s1[grp], dim = N) |> latent()
  f2  ~ normal(b21[grp] * f1, s2[grp], dim = N) |> latent()
  f3  ~ normal(b31[grp] * f1 + b32[grp] * f2, s3[grp], dim = N) |> latent()
  f   <- (fac[item] == 1) * f1[person] + (fac[item] == 2) * f2[person] + (fac[item] == 3) * f3[person]
  y   ~ normal(nu[item, grp[person]] + lam[item] * f, sqrt(psi[item, grp[person]])) |> manifest()
  var1  <- s1^2                                         # the covariance matrix of the factors, one number per group
  cov21 <- b21 * var1
  cov31 <- b31 * var1 + b32 * cov21
  var2  <- b21 * cov21 + s2^2
  cov32 <- b31 * cov21 + b32 * var2
  var3  <- b31 * cov31 + b32 * cov32 + s3^2
})
fm <- fit(jaba_graph(metric, d), ml)                    # 1.6 s; ecm("ml") 6.3 s
confint(fm, "cov21")                                    # (0.204, 0.627) and (0.242, 0.632), as after ecm("ml")
```

For free loadings write `lam ~ normal(1, 1, dim = c(J, G)) |> fix(lamfix2)` and `lam[item, grp[person]]`, with
`lamfix2 = cbind(lamfix, lamfix)` in the data (fit `fc`, 0.5 s). Result: `logLik(fm)` -3686.294 (df 54), `logLik(fc)` -3682.198 (df 60), as lavaan;
`anova(fm, fc)` gives chi-square 8.192 on 6 df, p = 0.224, as `anova()` of lavaan. In group 1 `coef(fm)` has `s1[1]` 0.897
and `b21[1]` 0.516, so the variance of the first factor is 0.805 and its covariance with the second 0.416, as
`lavInspect(, "cov.lv")`. `gibbs()` runs the same graph (4 x 1000 draws, 57 s).

**`Phi ~ inv_wishart(nu = 5, Sigma = I3, dim = G)` is not taken**: `jaba_graph()` stops and prints this form for two factors. The
prior of the form is not an inverse Wishart.

### A defined parameter: `ab := a*b`

`:=` is a `<-` line in the model; `summary(f, pars = "ab")` and `confint(f, "ab")` take its name. Regressions among factors are their prior means
(`PoliticalDemocracy`, 75 countries, 11 indicators, `k` is the factor of each item):

```r
  ind60 ~ normal(0, sqrt(v1), dim = N) |> latent()
  dem60 ~ normal(a * ind60, sqrt(v2), dim = N) |> latent()                 # dem60 ~ a*ind60
  dem65 ~ normal(cp * ind60 + b * dem60, sqrt(v3), dim = N) |> latent()    # dem65 ~ cp*ind60 + b*dem60
  ab    <- a * b                                                           # ab := a*b
  total <- cp + a * b
  eta   <- (k[item] == 1) * ind60[person] + (k[item] == 2) * dem60[person] + (k[item] == 3) * dem65[person]
  y     ~ normal(nu[item] + lam[item] * eta, sqrt(psi[item])) |> manifest()
```

with `a ~ normal(0, 5)`, `v1 ~ inv_gamma(2, 1)` and so on, and `lam`, `nu`, `psi` as above. Result (2.1 s):
`confint(f, c("ab", "total"))` gives (0.571, 1.977) and (0.991, 2.464); lavaan with `information = "observed"` gives the
same four numbers. `logLik(f)` is -1564.959 (df 36) in both.

### Growth: `i =~ 1*t1+1*t2+1*t3+1*t4; s =~ 0*t1+1*t2+2*t3+3*t4`, one residual variance

```r
growth <- jaba_model({                                  # data: y, person, occ, time = 0:3, N, I2 = diag(2)
  mu  ~ normal(0, 10, dim = 2)                          # i ~ 1, s ~ 1
  Phi ~ inv_wishart(nu = 4, Sigma = I2)                 # i ~~ i, i ~~ s, s ~~ s
  psi ~ inv_gamma(2, 1)                                 # t1 ~~ e*t1, ...
  b   ~ multi_normal(mu, cov = Phi, dim = N) |> latent()
  y   ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi)) |> manifest()
})
f <- fit(jaba_graph(growth, d), ml)                     # 2 s, simulated data, 200 persons
```

Result: `coef(f)` has `mu[1]` 5.046, `mu[2]` 0.765, `Phi[1,1]` 0.935, `Phi[2,1]` 0.276, `Phi[2,2]` 0.291, `psi` 0.521,
and `logLik(f)` -1234.768 (df 6); lavaan gives the same. Scores: `predict(f, type = "b")`.

### Missing data: `missing = "fiml"`

Nothing to write. An `NA` in `y` is left out (`65 missing values of y left out; 735 stay.`) and every person keeps the
answers that are there: this is full information maximum likelihood. Result on the growth data with 65 answers removed:
`logLik()` -1144.535 in jaba and in lavaan with `missing = "fiml"`; `nobs(f)` is 200.

### Ordinal indicators: `cfa(mod, data, ordered = TRUE)`

```r
  k   ~ normal(0, 3, dim = c(J, 3)) |> ordered()        # 3 thresholds per item (4 categories, coded 1..4)
  y   ~ ordered_probit(lam[item] * eta[person, fac[item]], k[item, ]) |> manifest()
```

in place of `nu`, `psi` and the `normal()` line. Result (2 s; 300 persons, 6 items, 2 factors): `coef(f)`, `logLik(f)`.
This is maximum likelihood with the factors integrated out. lavaan uses weighted least squares (DWLS) for ordered
indicators, so the numbers differ: `lam[2]` was 0.769 here and 0.858 in lavaan (`parameterization = "theta"`). With 3
factors, 9 items and 400 persons the same fit was stopped after 4.5 minutes: the cost grows fast with the number of
factors.

### What is absent

- The chi-square test of the model against the saturated model, CFI, TLI, RMSEA, SRMR. There are `logLik()`, `AIC()`,
  `BIC()` and `anova()` between two fitted models.
- The standardized solution (`standardizedSolution()`), modification indices, `lavInspect()`.
- The lavaan formula syntax. Equality constraints are made by sharing a parameter, as in the two-group model.
- Robust standard errors as an option of the fit. After `ecm("ml")`, `vcov(f, method = "sandwich")` gives them (seen on a
  2PL model, not on a CFA).

## From mirt / TAM / GDINA

`jaba_data()` turns a wide table (persons in rows, items in columns) into the long list `y`, `person`, `item`, `N`, `J`.
`ecm("ml")` is marginal maximum likelihood, the estimator of `mirt()`; `ecm()` without an argument keeps the priors
(posterior mode). `ml <- variational(parameters = "point", prior = FALSE, seed = 1L)` gives the same estimates.

### 2PL: `mirt(Y, 1)`

```r
Y <- mirt::expand.table(mirt::LSAT7)                    # 1000 persons, 5 items
d <- jaba_data(Y)
m2pl <- jaba_model({
  a ~ lognormal(0, 1, dim = J)                          # slopes a1
  d ~ normal(0, 5, dim = J)                             # intercepts d
  theta ~ normal(0, 1, dim = N) |> latent()
  y ~ bernoulli(logit = a[item] * theta[person] + d[item]) |> manifest()
})
f <- fit(jaba_graph(m2pl, d), ecm("ml"))                # 0.5 s
```

| mirt | jaba | seen |
|---|---|---|
| `coef(mm, simplify = TRUE)$items` | `coef(f)`, `confint(f)`, `summary(f)` | `a[1]` 0.988, `d[1]` 1.856, ... as mirt to 3 decimals |
| `logLik(mm)`, `anova(m1, m2)` | `logLik(f)`, `AIC(f)`, `BIC(f)`, `anova(f1, f2)` | -2658.805 (df 10) in both |
| `fscores(mm, full.scores.SE = TRUE)` | `predict(f, type = "theta")` | EAP -1.8698 and SD 0.6927 for person 1; mirt -1.8699, 0.6927 |
| marginal reliability | `reliability(f)` | 0.452 |
| `personfit(mm)` | `person_fit(f, seed = 1)` | one row per person with `statistic` and `p` |

`predict(f, type = "theta", method = "wle")` gives Warm's estimate, `"map"` the mode (not run here).

### Long format and how persons and items are numbered

```r
dl <- jaba_data(L$r, person = L$pid, item = L$it)       # L: one row per answer, ids are text, rows in any order
fl <- fit(jaba_graph(m2pl, dl), ecm("ml"))
```

Text ids are numbered **in the order in which they first appear** in the rows, not in alphabetical order; numeric ids are
sorted. `print(dl)` shows it: `items: 1 = Item.2, 2 = Item.5, 3 = Item.3, 4 = Item.1, 5 = Item.4`. The names keep the
numbers, and the column `label` of `summary()` and `predict()` says who they are:

```
> summary(fl, "a")
par   label   estimate     sd  lower  upper  z  p
a[1]  Item.2     1.081  0.169  0.796  1.468
a[2]  Item.5     0.736  0.151  0.492  1.100
...
> head(predict(fl, type = "theta"), 2)
               mean        sd label
theta[1] -1.5272581 0.6736275   p17
theta[2]  0.7271847 0.8009332  p775
```

The fit is the same (`logLik` -2658.805). For names with labels, `a[Item.2]`, write `dim = c(item = J)` and
`jaba_graph(m, dl, coords = attr(dl, "coords"))`, or make the column a factor. A missing answer is left
out (`jaba_data: 500 missing response(s) omitted.`), which gave -2403.224 where mirt gave -2403.223.

### 3PL: `mirt(Y, 1, "3PL")`

```r
  c ~ beta(5, 17, dim = J)                              # guessing
  y ~ bernoulli(p = c[item] + (1 - c[item]) * plogis(a[item] * theta[person] + d[item])) |> manifest()
```

with `a`, `d`, `theta` as in the 2PL. Fit with `ecm()` (posterior mode, 9.9 s for 1500 persons and 10 items) or
`variational(parameters = "point", seed = 1L)` (1.6 s); both gave `logLik` -9077.517. The prior of `c` is needed: without
it a guessing parameter often has no finite estimate. mirt puts its prior on the logit of `g`, so its numbers are not the
same (`parprior` with `norm, -1.1, 2` gave -9075.096 and other estimates).

### Graded response model: `mirt(Science, 1)`

```r
d <- jaba_data(mirt::Science); d$C <- 3L                # 4 categories coded 1..4, so 3 cutpoints
grm <- jaba_model({
  a ~ lognormal(0, 1, dim = J)
  k ~ normal(0, 5, dim = c(J, C)) |> ordered()          # increasing cutpoints of each item
  theta ~ normal(0, 1, dim = N) |> latent()
  y ~ ordered_logistic(a[item] * theta[person], k[item, ]) |> manifest()
})
f <- fit(jaba_graph(grm, d), ecm("ml"))                 # 0.5 s
```

Result: `logLik(f)` -1608.869 (mirt -1608.870). The cutpoints are minus the intercepts of mirt: `k[1,1]` -4.863 where
mirt has `d1` 4.864; `a[1]` 1.041 (mirt 1.042). For the partial credit model use `partial_credit(eta, steps, disc)`.

### Two dimensions with a correlation: `mirt.model("F1 = 1-5\nF2 = 6-10\nCOV = F1*F2")`

```r
d$fac <- rep(1:2, each = 5); d$zero <- c(0, 0); d$one <- c(1, 1)
m2d <- jaba_model({
  a ~ lognormal(0, 1, dim = J)
  d ~ normal(0, 5, dim = J)
  R ~ lkj_corr(2, dim = 2)
  theta ~ multi_normal(zero, sd = one, corr = R, dim = N) |> latent()
  y ~ bernoulli(logit = a[item] * theta[person, fac[item]] + d[item]) |> manifest()
})
f <- fit(jaba_graph(m2d, d), ml)                        # 0.3 s, 800 persons, 10 items
```

Result: `coef(f)["R[2,1]"]` 0.516, `confint(f, "R")` (0.399, 0.610), `logLik(f)` -4714.857 (df 21); mirt: 0.515 and
-4714.857. `ecm()` and `gibbs()` do not take `lkj_corr()`: there write `Phi ~ inv_wishart(nu = 4, Sigma = I2)` and
`multi_normal(zero, cov = Phi)`, with one slope per factor held at 1 by `fix()` (as in the CFA above; not run for this model).

### DIF with `anova()`: `multipleGroup()`

Covariates of the persons go through `jaba_data(Y, cov = data.frame(grp = grp, x = x))`; they are then `grp` and `x` in
the model, one value per person.

```r
  mu  ~ normal(0, 5)
  dif ~ normal(0, 5)
  theta ~ normal(mu * grp, 1, dim = N) |> latent()      # the groups differ in their mean
  y ~ bernoulli(logit = a[item] * theta[person] + d[item] + dif * is3[item] * grp[person]) |> manifest()
```

`is3` is a data column, 1 for the item under test. Fit the model with and without the `dif` term (`f1`, `f0`; 0.6 and
0.4 s) and call `anova(f0, f1)`: chi-square 19.146 on 1 df. `coef(f1)["dif"]` was -0.721 (simulated -0.6) and
`confint(f1, "dif")` (-1.056, -0.385). mirt frees slope and intercept of the item, so its test has 2 df (20.433).
`strucchange::sctest()` tests DIF from one fit (README of jaba.rcpp; not run here).

### Latent regression: `mirt(Y, 1, covdata = X, formula = ~ x)`

```r
  beta  ~ normal(0, 5)
  theta ~ normal(beta * x, 1, dim = N) |> latent()
```

Result (0.6 s): `coef(f)["beta"]` 0.463, `confint(f, "beta")` (0.380, 0.546), `logLik(f)` -4605.918; mirt 0.463 and
-4605.918.

The standard error of `beta` is larger than the one mirt 1.47 prints with `SE.type = "Oakes"`: 0.048 against 0.036 in a check with
one data set of 800 persons and 8 items. A numerical Hessian of the log-likelihood gave 0.048. The standard errors of the item
parameters agree.

### Latent classes (poLCA) and DINA (GDINA)

```r
lca <- jaba_model({                                     # data: jaba_data(Y) and K = 3
  w ~ dirichlet(rep(1, K))
  p ~ beta(1, 1, dim = c(J, K))
  cls ~ categorical(w, dim = N) |> latent()
  y ~ bernoulli(p = p[item, cls[person]]) |> manifest()
})
dina <- jaba_model({                                    # data: jaba_data(X), Q (items x attributes), K = ncol(Q)
  g ~ beta(1, 4, dim = J)                               # guessing; beta(1, 4) says which label is mastery
  s ~ beta(1, 4, dim = J)                               # slipping
  pa ~ beta(1, 1, dim = K)
  alpha ~ bernoulli(pa, dim = c(N, K)) |> latent()
  mastery <- prod(alpha[person, ]^Q[item, ])
  y ~ bernoulli(p = mastery * (1 - s[item]) + (1 - mastery) * g[item]) |> manifest()
})
```

Fit both with `ecm("ml")`. Ten starting points are tried, and the print says how many reached the highest value. LCA
(900 persons, 8 items; 1.3 s): `logLik` -3633.179 as poLCA, class sizes 0.301, 0.400, 0.299;
`predict(f, type = "cls")` has the class probabilities `p1`, `p2`, `p3` of each person. DINA (`sim10GDINA`, 1000 persons,
10 items, 3 attributes; 40 s): `logLik` -6090.631 (GDINA -6090.635), `g[1]` 0.016 and `s[1]` 0.261 (GDINA 0.021 and
0.260); `predict(f, type = "alpha")` has the probability of mastery in `mean`, one row per person and attribute. The rows
go column by column, so `matrix(predict(f, type = "alpha")$mean, N)` is the table persons x attributes.

For the probability of each attribute profile write the profile as one class: `w ~ dirichlet(rep(1, M))`,
`prof ~ categorical(w, dim = N) |> latent()`, and read the ideal answers from a data matrix, `E[prof[person], item]`, in the
place of `mastery`. Then `predict(f, type = "prof")` has one column per profile, `p1`, ..., `pM`. This model has a free
probability for every profile, while `alpha ~ bernoulli(pa)` has independent attributes: they are not the same model.

### Item curves: `plot(mm, type = "trace")`, `itemplot()`

```r
icc <- predict(f, newdata = list(person = 1, item = 3), at = list(theta = c(-2, 0, 2)))   # f: the 2PL above
```

```
  theta      mean      lower     upper
1    -2 0.1666260 0.07240039 0.3387044
2     0 0.8587805 0.80277950 0.9008440
3     2 0.9946224 0.97355885 0.9989248
```

`at` holds a whole variable at each number, and the interval is that of the item parameters. With
`theta = seq(-4, 4, 0.1)`, `plot(mean ~ theta, icc, type = "l")` draws the curve. It works after every method.

### What is absent

- Item fit statistics (S-X2, infit and outfit) and `itemfit()`. There is `person_fit()`.
- `mirt.model()` syntax, `itemtype =` names, M2 and other limited-information fit statistics.

## From Stan / JAGS / PyMC

One model serves the whole section: a logistic regression with a group effect (30 groups of 20).

The jaba lines come first. Below them is the Stan program that `cat(stan_code(g))` printed for them.

```r
d <- list(y = y, x = x, grp = grp, G = G)               # data block: a named list
m <- jaba_model({
  alpha ~ normal(0, 2.5)                                # a `~` line declares the parameter and gives its prior
  beta  ~ normal(0, 1)
  sigma ~ half_normal(1)                                # real<lower=0> sigma; sigma ~ normal(0, 1);
  u     ~ normal(0, sigma, dim = G) |> latent()         # vector[G] u; latent() says that it is a random effect
  odds  <- exp(beta)                                    # transformed parameters, generated quantities
  y     ~ bernoulli(logit = alpha + beta * x + u[grp]) |> manifest()
})
g <- jaba_graph(m, d)
```

```stan
data {
  int<lower=0> G;
  int<lower=0> N_y;
  array[N_y] int<lower=0, upper=1> y;
  vector[N_y] x;
  array[N_y] int<lower=1, upper=G> grp;
}
parameters {
  real alpha;
  real beta;
  real<lower=0> sigma;
  vector[G] u;
}
model {
  target += normal_lpdf(alpha | 0, 2.5);
  target += normal_lpdf(beta | 0, 1);
  target += normal_lpdf(sigma | 0, 1) - normal_lccdf(0 | 0, 1);
  target += normal_lpdf(u | 0, sigma);
  real odds = exp(beta);
  target += bernoulli_logit_lpmf(y | alpha + beta * x + u[grp]);
}
```

### Where each block goes

| Stan | jaba |
|---|---|
| `data` | the list given to `jaba_graph(model, data)`. Sizes are list entries (`G`); the number of rows is the length of the data column. |
| `transformed data` | compute it in R and put it in the list. |
| `parameters` | none. A `~` line without `\|> manifest()` is a parameter. Its size is `dim =`; a matrix is `dim = c(J, K)`. |
| bounds `<lower=0>` | follow from the prior: `half_normal()`, `lognormal()`, `gamma()`, `beta()`, `uniform(a, b)`. Otherwise `normal(1, 1, lower = 0)`. |
| `transformed parameters` | a `<-` line. |
| `model` | the `~` lines. Data have `\|> manifest()`. No loops: a column of the data used as an index (`u[grp]`) runs over the rows. |
| `target += ...` | `y ~ loglik(expression) \|> manifest()`: the expression is the log density of each row. |
| `generated quantities` | a `<-` line, read with `summary(f, pars = "odds")`; its draws: `posterior::as_draws(f, pars = "odds")`. |
| `ordered[K]`, `simplex[K]`, `corr_matrix[K]` | `\|> ordered()`, `dirichlet()`, `lkj_corr(eta, dim = K)`. |
| the program itself | `cat(stan_code(g))`; `attr(stan_code(g), "data")` is its data list, for cmdstanr. |

`normal(mu, sigma)` takes a standard deviation, as in Stan and PyMC; JAGS users: not a precision. `dim =` is `shape =`
of PyMC and `|> manifest()` is `observed =`.

### Fitting and reading draws

```r
fn <- fit(g, nuts(seed = 1, num_threads = 2))           # Stan, NUTS: 12 s with the compilation, 4 chains x 500
set.seed(1)
fg <- fit(g, gibbs(draws = 1000, warmup = 500))         # 15 s, 4 chains
fv <- fit(g, variational(seed = 1L))                    # 2.6 s, no sampling
dn <- posterior::as_draws(fn)                           # a draws_array; also for fg and fv
posterior::summarise_draws(posterior::subset_draws(dn, variable = c("alpha", "beta", "sigma")))
nuts_diagnostics(fn)[c("divergent", "max_treedepth_hits", "max_rhat", "min_ess_bulk", "min_ess_tail")]
```

Seen: posterior means of `alpha`, `beta`, `sigma` were -0.306, 0.756, 0.550 (`nuts()`; 0 divergent, R-hat 1.01, 430
effective draws at least), -0.307, 0.756, 0.541 (`gibbs()`), and -0.302, 0.754, 0.545 (`variational()`).
`|> latent()` on `u` lets the same graph run in all four engines. Without it `ecm()` and `variational()` stop and print the line with
`|> latent()`. They integrate `u` out, so the draws of `fv` hold `alpha`, `beta`, `sigma` only (1000 draws, one chain); the samplers
draw it. `predict(fv, type = "u")` gives its means and SDs after every engine.

### A derived quantity

`summary(f, pars = "odds")` and `confint(f, "odds")` work after every engine, alone or with parameters: (1.768, 2.599)
after `nuts()`, (1.762, 2.588) after `gibbs()`, (1.756, 2.566) after `variational()`. They use all draws, the same as the
parameters in the table:

```
> summary(fn, pars = c("beta", "odds"))
  par estimate      sd  lower  upper median   rhat ess_bulk ess_tail
 beta   0.7556 0.09743 0.5699 0.9551 0.7521 0.9995     3087     1491
 odds   2.1391 0.21035 1.7680 2.5989     NA     NA       NA       NA
```

`posterior::as_draws(fn, pars = c("beta", "odds"))` computes `odds` at every draw: mean 2.14, q5 1.82, q95 2.51. A quantity
that is not in the model comes from `posterior::mutate_variables(dn, odds = exp(beta))`.

### A predictive check with `simulate()`

```r
stat <- function(y) sd(tapply(y, grp, mean))            # spread of the group proportions
sims <- simulate(fn, nsim = 200, seed = 1)              # a list of 200 data lists like `d`
rep  <- sapply(sims, \(s) stat(s$y))
mean(rep >= stat(y))                                    # 0.55; observed 0.148, replicated mean 0.151
```

After a sampler each data set uses one draw of the parameters, for the same groups (0.1 s). After
`variational()` with `integrate_out(u)` the group effects are drawn again, so the groups are new (p = 0.57, 1.3 s). The graph
decides this, not the method: a variable with `|> latent()` or `integrate_out()` is drawn again after every method. The first
line that `simulate()` prints says which of the two it did.

### Priors and bounds

- `half_normal(s)`, `half_t(df, s)`, `exponential(rate)`, `gamma(shape, rate)`, `inv_gamma(shape, scale)`,
  `lkj_corr(eta, dim = K)`, `flat()`, `half_flat()`. There is no `half_cauchy()`: the message says `Did you mean
  half_t(1, scale)?`. `?distributions` has the whole list.
- `lower =`, `upper =` are for `normal`, `lognormal`, `student_t`, `exponential`, `gamma`, `beta`. `nuts()`, `gibbs()`
  and `ecm()` take both (seen with numbers as bounds). `variational()` takes two forms: `normal(m, s, lower = 0)`, and
  `normal(m, s, lower = a, upper = b)` with two finite numbers, such as `a ~ normal(1, 1, dim = J, lower = 0, upper = 3)`. It stops at
  every other bound and says so; `uniform(a, b)` is a third way.
- One element held at a value: `b ~ normal(0, 2, dim = J) |> fix(known)` with `known = c(0, NA, NA, ...)` in the data.
- A correlation matrix: `R ~ lkj_corr(2, dim = 2)` and `beta ~ multi_normal(mu, sd = tau, corr = R, dim = G)`; then
  `rho <- R[1, 2]` and `confint(f, "rho")`. Seen with 25 groups: `R[2,1]` 0.359 (`nuts()`) and 0.368
  (`variational()` after `integrate_out(beta)`, 25 s). `gibbs()` and `ecm()` stop: `lkj_corr() is not available`.

### Sum to zero

There is no `sum_to_zero_vector`. Give `J - 1` free values and write the last one as minus their sum. `item2`, `last`
and `Jm1` are data:

```r
d$item2 <- pmin(d$item, J - 1L); d$last <- as.integer(d$item == J); d$Jm1 <- J - 1L
md <- jaba_model({
  sd_t  ~ half_normal(2)
  bf    ~ normal(0, 2, dim = Jm1)                       # J - 1 free difficulties
  theta ~ normal(0, sd_t, dim = N) |> latent()
  bb    <- ifelse(last == 1, -sum(bf), bf[item2])       # the last one is minus the sum of the others
  y     ~ bernoulli(logit = theta[person] - bb) |> manifest()
})
```

Seen (150 persons, 8 items): `bf[1]` 0.288 and `sd_t` 1.176 after `nuts()`, 0.285 and 1.176 after `variational()`
(1.4 s).

### What is absent

- **Random numbers in generated quantities.** A `<-` line has a value at every draw, but no block runs once per draw with
  random numbers. Use `simulate()` for replicated data.
- **`loo` without draws of the posterior.** `loo::loo(f)` and `loo::waic(f)` work after `gibbs()` (elpd_loo -373.6 here) and after
  `nuts()`, which needs jaba.rcpp for it and so a model that `gibbs()` takes (not with `lkj_corr()` or `tie()`). After `variational()` and `ecm()` they stop and print the `gibbs()` line. There is no
  `log_lik` matrix to extract.
- `logLik()`, `AIC()`, `anova()` need a maximum: `logLik(fn)` stops and names `ecm(objective = "ml")`.
- Loops and `while`. Statements run over the rows of the data; an index column does what a loop does in Stan.
- Sampler settings other than those of `?nuts` (`draws`, `warmup`, `chains`, `init`, `adapt_delta`, `max_treedepth`).
  For more, take `stan_code(g)` and its data to cmdstanr.
