# Every part handed to jaba.torch must have a place there; a part that has none must stop and not be skipped

gate_data <- function() list(y = rep(c(0, 1, 1), 8), person = rep(1:6, 4), item = rep(1:4, each = 6), N = 6, J = 4, grp = c(1, 1, 2, 2))

test_that("a part of a statement that jaba.torch does not have stops the export", {
  d <- gate_data()
  send <- function(m, data = d) graph_gllvam_spec(jaba_graph(m, data))
  expect_error(send(jaba_model({
    b ~ normal(0, 2, dim = J) |> tie(grp)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })), "does not take the tie() of `b`", fixed = TRUE)
  expect_error(send(jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ normal(theta[person] - b[item], 1, lower = 0) |> manifest()
  })), "does not take the `lower =` of `y`", fixed = TRUE)
})

test_that("answers outside the range of their distribution stop", {
  m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  d <- gate_data()
  d$y <- rep(1:6, 4)
  expect_error(graph_gllvam_spec(jaba_graph(m, d)), "values from 1 to 6, but bernoulli() takes 0 and 1", fixed = TRUE)
})

test_that("labels keep the order of the coordinates", {
  d <- gate_data()
  id <- c("33", "205", "7", "110", "4", "62")
  d$pid <- id[d$person]
  d$person <- NULL
  m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = "pid") |> latent()
    y ~ bernoulli(logit = theta[pid] - b[item]) |> manifest()
  })
  dir <- tempfile()
  graph_gllvam_spec(jaba_graph(m, d, coords = list(pid = id)), out_dir = dir)
  at <- jsonlite::read_json(file.path(dir, "spec.json"))$data_manifest$pid
  bytes <- readBin(file.path(dir, "data.bin"), "raw", at$offset + at$nbytes)
  expect_identical(readBin(utils::tail(bytes, at$nbytes), "integer", 24L, size = 4L), rep(1:6, 4))
})

test_that("a missing argument and a misspelt name are named", {
  expect_error(jaba_graph(jaba_model({
    theta ~ normal(sigma = 2, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person]) |> manifest()
  }), gate_data()), "normal() needs mu", fixed = TRUE)
  stops <- \(prior) tryCatch(jaba_graph(eval(bquote(jaba_model({
    s ~ .(prior)
    y ~ normal(0, 1) |> manifest()
  }))), gate_data()), error = conditionMessage)
  expect_identical(stops(quote(pc_sd(alpha = 0.1))), "jaba_model: `s`: pc_sd() needs u; write pc_sd(u, alpha)")
  expect_identical(stops(quote(dirichlet(dim = 2))), "jaba_model: `s`: dirichlet() needs alpha; write dirichlet(alpha)")
  expect_identical(stops(quote(inv_wishart(5))), "jaba_model: `s`: inv_wishart() needs Sigma; write inv_wishart(nu, Sigma)")
  expect_identical(stops(quote(random_walk(0.5, dim = 3))), "jaba_model: `s`: random_walk() needs init_sigma; write random_walk(sigma, init_sigma)")
  expect_identical(stops(quote(binomial(p = 0.5))), "jaba_model: `s`: binomial() needs n; write binomial(n, p)")
  expect_identical(stops(quote(bernoulli(dim = 2))), "jaba_model: `s`: bernoulli() needs exactly one of p = or logit = or probit =")
  expect_identical(stops(quote(multi_normal(c(0, 0), sd = c(1, 1)))), "jaba_model: `s`: multi_normal() with sd = needs corr = too")
  expect_identical(stops(quote(multi_normal(c(0, 0), corr = R))), "jaba_model: `s`: multi_normal() with corr = needs sd = too")
  expect_identical(stops(quote(multi_normal(c(0, 0)))), "jaba_model: `s`: multi_normal() needs exactly one of cov = or prec = or sd = with corr =")
  # An argument that may be left out gets its default, which is written on the node
  expect_identical(jaba_graph(jaba_model({
    s ~ pc_sd(2)
    y ~ normal(0, s) |> manifest()
  }), gate_data())$nodes$s$args, list(u = 2, alpha = 0.01))
  expect_error(jaba_graph(jaba_model({
    bb ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }), gate_data()), "`y` reads `b`, which is not in the model or the data.\n  Did you mean `bb`?", fixed = TRUE)
})

test_that("the note on maximised variables is about variables of the persons only", {
  d <- gate_data()
  m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  expect_no_message(graph_note_maximised(jaba_graph(m, d) |> integrate_out(theta)))
  expect_message(graph_note_maximised(jaba_graph(m, d)), "Maximised: `b`.*`theta`")
})

test_that("an id that is given twice stops, and does not become a new number", {
  Y <- matrix(0:1, 4, 3)
  expect_error(jaba_data(Y, id = c("a", "b", "b", "c")), "`id` has b more than once. Is this a long table?", fixed = TRUE)
  expect_identical(attr(jaba_data(Y, id = letters[1:4]), "id"), letters[1:4])
})
