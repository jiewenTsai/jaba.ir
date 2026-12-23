# Tests for Block 4: ir_auto_layers() moral-graph / symbolic Cholesky tie-breaker on symmetric crossed designs.

test_that("ir_auto_layers breaks info ties by sparser remaining moral graph regardless of declaration order", {
  # 20 females x 20 males, 40 observations -> exact tie info(uf) == info(um) == 2.0.
  # Every female mates with 2 males (eliminating uf leaves sparse moral graph <= 20 edges on um).
  # Male 1 is a hub mating with 12 females (eliminating um creates a 12-clique = 66+ edges on uf!).
  set.seed(404)
  NF <- 20L
  NM <- 20L
  fem <- rep(seq_len(NF), each = 2L)
  # First 12 females all mate with male 1 + one neighbor; remaining 8 mate with adjacent males
  m1 <- c(rep(1L, 12L), 13L:20L)
  m2 <- c(2L:13L, c(14L:20L, 2L))
  mal <- as.integer(rbind(m1, m2))
  y <- rbinom(length(fem), 1L, 0.5)
  dat <- list(NF = NF, NM = NM, fem = fem, mal = mal, y = y)

  # Order A: uf declared BEFORE um
  mA <- jaba_model({
    b0 ~ normal(0, 5)
    sd_f ~ half_normal(1)
    sd_m ~ half_normal(1)
    uf ~ normal(0, sd_f, dim = NF)
    um ~ normal(0, sd_m, dim = NM)
    y ~ bernoulli(logit = b0 + uf[fem] + um[mal], observed = TRUE)
  })
  trA <- dsl_translate(mA, dat)
  irA <- ir_compile(trA$code, c(dat, trA$constants))
  layA <- ir_auto_layers(irA, names(dat))

  # Order B: um declared BEFORE uf (hub side declared first!)
  mB <- jaba_model({
    b0 ~ normal(0, 5)
    sd_f ~ half_normal(1)
    sd_m ~ half_normal(1)
    um ~ normal(0, sd_m, dim = NM)
    uf ~ normal(0, sd_f, dim = NF)
    y ~ bernoulli(logit = b0 + uf[fem] + um[mal], observed = TRUE)
  })
  trB <- dsl_translate(mB, dat)
  irB <- ir_compile(trB$code, c(dat, trB$constants))
  layB <- ir_auto_layers(irB, names(dat))

  # In BOTH declaration orders, uf MUST be eliminated (sr) and um placed in shared layer (random)
  expect_identical(layA$sr, "uf")
  expect_identical(layA$random, "um")
  expect_identical(layB$sr, "uf")
  expect_identical(layB$random, "um")
})
