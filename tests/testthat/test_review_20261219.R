# Defects found by the 2026-12-19 code review, one section per finding.

# ---- Horvitz-Thompson with one unit or cluster in an arm ----

test_that("the variance bound holds with a singleton arm, and is the permutation design's", {
  skip_if_not_installed("randomizr")
  set.seed(343)
  for (n in c(2, 4, 6)) {
    for (m in unique(c(1, n - 1))) {
      Z <- complete_assignments(n, m)
      structured <- randomizr::declare_ra(N = n, m = m)
      permutation <- randomizr::declare_ra(permutation_matrix = Z)
      y <- rnorm(n)
      for (pop in list(list(rep(c(1, -1), n / 2), rep(c(1, -1), n / 2)), list(y, y + rnorm(n)))) {
        lab <- paste(n, m)
        a <- enumerate_design(pop[[1]], pop[[2]], Z, ht_fit(structured))
        b <- enumerate_design(pop[[1]], pop[[2]], Z, ht_fit(permutation))
        expect_gte(a$reported, a$truth - 1e-10)
        expect_equal(a$draws, b$draws, tolerance = 1e-10, label = lab)
      }
    }
  }
})

test_that("the variance bound holds for matched pairs of units and of clusters", {
  skip_if_not_installed("randomizr")
  pair <- rep(1:3, each = 2)
  first <- t(as.matrix(expand.grid(rep(list(0:1), 3))))
  Z <- first[pair, ]
  Z[c(2, 4, 6), ] <- 1 - Z[c(2, 4, 6), ]
  y <- rep(c(1, -1), 3)
  units <- enumerate_design(y, y, Z, ht_fit(randomizr::declare_ra(blocks = pair, block_m = rep(1, 3))))
  expect_equal(units$truth, 4 / 3)
  expect_gte(units$reported, units$truth - 1e-10)

  g <- rep(1:6, each = 5)
  clusters <- enumerate_design(
    y[g], y[g], Z[g, ],
    ht_fit(randomizr::declare_ra(blocks = pair[g], clusters = g, block_m = rep(1, 3)))
  )
  expect_equal(clusters$truth, 4 / 3)
  expect_gte(clusters$reported, clusters$truth - 1e-10)
})

test_that("the variance bound holds with singleton arms among three", {
  skip_if_not_installed("randomizr")
  design <- randomizr::declare_ra(N = 3, conditions = c("a", "b", "c"), m_each = c(1, 1, 1))
  orders <- rbind(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  y <- c(-1, 0, 1)
  draws <- apply(orders, 1, function(o) {
    m <- horvitz_thompson(y ~ z, data = data.frame(y = y, z = c("a", "b", "c")[o]),
                          condition_prs = design, condition1 = "a", condition2 = "b")
    c(coef(m), m$std.error^2)
  })
  expect_equal(mean(draws[1, ]), 0)
  expect_gte(mean(draws[2, ]), mean(draws[1, ]^2))
})

# ---- designs and contrasts that are refused ----

test_that("horvitz_thompson() refuses a unit that could not have been in a condition", {
  dd <- data.frame(y = rnorm(40), z = rep(0:1, 20))
  expect_error(horvitz_thompson(y ~ z, data = dd, condition_prs = dd$z), "not identified")
  p <- rep(0.5, 40)
  p[2] <- 1
  expect_error(horvitz_thompson(y ~ z, data = dd, condition_prs = p),
               "probability 0 of condition 0 to 1 unit")

  # The unit is in neither arm of the contrast and still in the estimand.
  arms <- data.frame(y = rnorm(30), z = rep(c("a", "b", "c"), 10))
  prs <- cbind(a = rep(1 / 3, 30), b = 1 / 3)
  prs[3, "a"] <- 0
  expect_error(
    horvitz_thompson(y ~ z, data = arms, condition_prs = prs, condition1 = "a", condition2 = "b"),
    "probability 0 of condition a to 1 unit"
  )
})

test_that("horvitz_thompson() refuses probabilities that cannot be one unit's", {
  dd <- data.frame(y = 1:4, z = 0:1)
  expect_error(horvitz_thompson(y ~ z, dd, condition_prs = c("0" = 0.8, "1" = 0.8)),
               "total probability of 1.6")
  expect_error(horvitz_thompson(y ~ z, dd, condition_prs = c("0" = 0.4, "1" = 0.4)),
               "must sum to 1")
  expect_error(horvitz_thompson(y ~ z, dd, condition_prs = cbind(`0` = rep(0.8, 4), `1` = 0.8)),
               "total probability of 1.6")
  expect_error(horvitz_thompson(y ~ z, dd, condition_prs = cbind(`0` = rep(0.4, 4), `1` = 0.4)),
               "must sum to 1")
  one_unit <- cbind(`0` = rep(0.5, 4), `1` = 0.5)
  one_unit[3, ] <- c(0.7, 0.7)
  expect_error(horvitz_thompson(y ~ z, dd, condition_prs = one_unit), "1 unit\\(s\\)")
  # Rounding is not a violation.
  expect_no_error(horvitz_thompson(y ~ z, dd, condition_prs = c("0" = 1 / 3, "1" = 1 - 1 / 3)))

  # Two arms of three are a contrast within a larger design, and need not
  # sum to 1, as a vector or as a matrix; together they still cannot exceed it.
  arms <- data.frame(y = 1:9, z = rep(c("a", "b", "c"), 3))
  expect_no_error(horvitz_thompson(y ~ z, arms, condition_prs = c(a = 0.3, b = 0.3, c = 0.4),
                                   condition1 = "a", condition2 = "b"))
  expect_no_error(horvitz_thompson(y ~ z, arms, condition_prs = cbind(a = rep(0.3, 9), b = 0.3),
                                   condition1 = "a", condition2 = "b"))
  expect_error(horvitz_thompson(y ~ z, arms, condition_prs = cbind(a = rep(0.6, 9), b = 0.6),
                                condition1 = "a", condition2 = "b"),
               "total probability of 1.2")
  # Naming every arm makes it the whole design again.
  expect_error(horvitz_thompson(y ~ z, arms, condition_prs = c(a = 0.3, b = 0.3, c = 0.3),
                                condition1 = "a", condition2 = "b"),
               "must sum to 1")
})

test_that("a variance from marginal probabilities warns that it assumes independence", {
  # The warning fires once a session; "verbose" shows it every time.
  old <- options(rlib_warning_verbosity = "verbose")
  on.exit(options(old), add = TRUE)
  dd <- data.frame(y = c(1, -1), z = c(1, 0))
  expect_warning(
    fit <- horvitz_thompson(y ~ z, dd, condition_prs = c("0" = 0.5, "1" = 0.5)),
    "assumes each unit was assigned independently"
  )
  expect_equal(fit$std.error[[1]], sqrt(2))
  expect_warning(horvitz_thompson(y ~ z, dd, condition_prs = rep(0.5, 2)), "independently")
  expect_no_warning(horvitz_thompson(y ~ z, dd, condition_prs = c("0" = 0.5, "1" = 0.5),
                                     se_type = "none"))
  skip_if_not_installed("randomizr")
  expect_no_warning(fit <- horvitz_thompson(y ~ z, dd, condition_prs = randomizr::declare_ra(N = 2, m = 1)))
  expect_equal(fit$std.error[[1]], 2)
})

test_that("a condition is not compared with itself", {
  dd <- data.frame(y = rnorm(40), z = rep(0:1, 20))
  expect_error(difference_in_means(y ~ z, data = dd, condition1 = 1, condition2 = 1), "different conditions")
  expect_error(
    horvitz_thompson(y ~ z, data = dd, condition_prs = c("0" = 0.5, "1" = 0.5),
                     condition1 = 1, condition2 = 1),
    "different conditions"
  )
})

test_that("difference_in_means() refuses a standard error from one cluster in an arm", {
  dd <- data.frame(g = rep(1:10, each = 4), y = rep(1:10, each = 4))
  dd$one_treated <- as.integer(dd$g == 1)
  dd$one_control <- as.integer(dd$g != 1)
  dd$two_treated <- as.integer(dd$g <= 2)
  dd$w <- as.numeric(dd$g != 2)
  expect_error(difference_in_means(y ~ one_treated, data = dd, clusters = g), "at least two `clusters`")
  expect_error(difference_in_means(y ~ one_control, data = dd, clusters = g), "at least two `clusters`")
  expect_error(difference_in_means(y ~ two_treated, data = dd, clusters = g, weights = w),
               "at least two `clusters`")
  expect_no_error(difference_in_means(y ~ two_treated, data = dd, clusters = g))
  estimate <- difference_in_means(y ~ one_treated, data = dd, clusters = g, se_type = "none")
  expect_equal(unname(coef(estimate)), 1 - mean(2:10))
})

# ---- instrumental variables ----

test_that("an instrument orthogonal to the regressor identifies nothing", {
  set.seed(343)
  dd <- data.frame(z = rep(c(-1, 1), 20), x = rep(c(1, 1, -1, -1), 10), w = runif(40), y = rnorm(40))
  dd$x_w <- residuals(lm(x ~ z, data = dd, weights = w))
  fit <- function(...) iv_robust(..., unidentified = "drop")
  expect_error(iv_robust(y ~ x | z, data = dd), "not identified by the instruments: x")
  expect_true(is.na(coef(fit(y ~ x | z, data = dd))[["x"]]))
  expect_true(is.na(coef(fit(y ~ I(x * 1e9) | z, data = dd))[[2]]))
  expect_true(is.na(coef(fit(y ~ I(x + 1e6) | z, data = dd))[[2]]))
  expect_true(is.na(coef(fit(y ~ x - 1 | z - 1, data = dd))[["x"]]))
  expect_true(is.na(coef(fit(y ~ x_w | z, data = dd, weights = w))[["x_w"]]))
  # Weak is not zero.
  dd$weak <- dd$x + 1e-4 * dd$z
  expect_no_warning(weak <- iv_robust(y ~ weak | z, data = dd))
  expect_equal(coef(weak)[["weak"]], cov(dd$y, dd$z) / cov(dd$weak, dd$z), tolerance = 1e-6)
})

test_that("an underidentified model is refused unless the drop is asked for", {
  set.seed(343)
  dd <- data.frame(z = rnorm(60))
  dd$x <- dd$z + rnorm(60)
  dd$v <- 2 * dd$z + rnorm(60)
  dd$y <- dd$x + dd$v + rnorm(60)
  # One instrument, two endogenous regressors: the drop would choose which one
  # is restricted to zero by formula order, so neither order fits by default.
  expect_error(iv_robust(y ~ x + v | z, data = dd), "not identified by the instruments: v")
  expect_error(iv_robust(y ~ v + x | z, data = dd), "not identified by the instruments: x")

  xv <- expect_no_message(expect_no_warning(
    iv_robust(y ~ x + v | z, data = dd, unidentified = "drop")
  ))
  vx <- iv_robust(y ~ v + x | z, data = dd, unidentified = "drop")
  expect_identical(xv$unidentified, "v")
  expect_identical(vx$unidentified, "x")
  expect_equal(coef(xv)[c("(Intercept)", "x")], coef(iv_robust(y ~ x | z, data = dd)))
  expect_equal(coef(vx)[c("(Intercept)", "v")], coef(iv_robust(y ~ v | z, data = dd)))
  expect_output(print(summary(xv)), "restricted to no effect: v")
  expect_identical(iv_robust(y ~ x | z, data = dd)$unidentified, character())

  # Columns redundant in the design itself are dropped as before, by either setting.
  expect_no_warning(expect_message(iv_robust(y ~ x + I(2 * x) | z, data = dd), "collinear"))
})

# ---- reference distributions ----

test_that("a prediction at one coefficient has that coefficient's interval", {
  dd <- data.frame(g = rep(1:10, each = 4), f = factor(rep(c("a", "b"), 20)))
  set.seed(343)
  dd$x <- rnorm(40)
  dd$y <- dd$x + rnorm(40) + rnorm(10)[dd$g]
  for (st in c("CR0", "stata", "CR2")) {
    m <- lm_robust(y ~ x, data = dd, clusters = g, se_type = st)
    p <- predict(m, newdata = data.frame(x = 0), interval = "confidence")$fit
    expect_equal(unname(p[1, 2:3]), unname(confint(m)[1, ]), label = st)
  }
  skip_if_not_installed("emmeans")
  for (st in c("CR0", "stata", "CR2")) {
    m <- lm_robust(y ~ f, data = dd, clusters = g, se_type = st)
    e <- as.data.frame(emmeans::emmeans(m, "f"))
    expect_equal(e$df[1], m$df[[1]], label = st)
  }
})

# ---- prediction on new data ----

test_that("lm_lin() predicts only for treatment levels it was fit on", {
  set.seed(343)
  dd <- data.frame(y = rnorm(60), x = rnorm(60), z = rep(1:3, 20))
  m <- lm_lin(y ~ z, ~ x, data = dd)
  expect_error(predict(m, newdata = data.frame(z = c(1, 99), x = 1)), "new levels of the treatment.*99")
  expect_equal(unname(predict(m, newdata = data.frame(z = c(1, NA), x = 1)))[2], NA_real_)
  dd$o <- factor(dd$z, ordered = TRUE)
  expect_error(lm_lin(y ~ o, ~ x, data = dd), "ordered")
})

test_that("predict() with fixed effects omits the same rows from both parts", {
  set.seed(343)
  dd <- data.frame(y = rnorm(40), x = rnorm(40), g = rep(1:10, each = 4))
  m <- lm_robust(y ~ x, data = dd, fixed_effects = ~ g)
  nd <- dd[c(1, 6, 9), ]
  full <- predict(m, newdata = nd)
  for (v in c("x", "g")) {
    gap <- nd
    gap[2, v] <- NA
    expect_equal(predict(m, newdata = gap, na.action = na.omit), full[c(1, 3)], label = v)
    expect_equal(is.na(unname(predict(m, newdata = gap))), c(FALSE, TRUE, FALSE), label = v)
    expect_equal(predict(m, newdata = gap[1:2, ], na.action = na.omit), full[1],
                 ignore_attr = TRUE, label = v)
  }
})

# ---- covariance dimensions, cluster counts, and interval labels ----

test_that("vcov() expands a rank-deficient fit with several outcomes", {
  set.seed(343)
  dd <- data.frame(y1 = rnorm(40), y2 = rnorm(40), x = rnorm(40))
  m <- suppressMessages(lm_robust(cbind(y1, y2) ~ x + I(2 * x), data = dd))
  full <- vcov(m)
  kept <- !is.na(diag(full))
  expect_equal(dim(full), c(6L, 6L))
  expect_equal(full[kept, kept], vcov(lm_robust(cbind(y1, y2) ~ x, data = dd)))
})

test_that("a clustered fit without standard errors counts its clusters", {
  dd <- data.frame(y = rnorm(40), x = rnorm(40), g = rep(1:10, each = 4))
  dd$w <- as.numeric(dd$g > 1)
  expect_equal(lm_robust(y ~ x, data = dd, clusters = g, se_type = "none")$nclusters, 10)
  expect_equal(lm_robust(y ~ x, data = dd, clusters = g, weights = w, se_type = "none")$nclusters, 9)
})

test_that("confint() labels a one-sided interval by its own tail", {
  dd <- data.frame(y = rnorm(40), z = rep(0:1, 20))
  labels <- function(alternative, ...) {
    colnames(confint(difference_in_means(y ~ z, data = dd, alternative = alternative), ...))
  }
  expect_equal(labels("two.sided"), c("2.5 %", "97.5 %"))
  expect_equal(labels("greater"), c("5 %", "100 %"))
  expect_equal(labels("less", level = 0.9), c("0 %", "90 %"))
})

# ---- no regressor left ----

test_that("a fit with every regressor dropped returns NA under every se_type", {
  # An integer division by zero ended the R process on x86 and not on arm64.
  dd <- data.frame(y = rnorm(40), zero = 0, g = rep(1:10, each = 4), w = runif(40))
  dd$absorbed <- dd$g^2
  fit <- function(...) suppressWarnings(suppressMessages(lm_robust(...)))
  for (st in c("classical", "HC0", "HC1", "HC2", "HC3")) {
    expect_true(all(is.na(coef(fit(y ~ zero - 1, data = dd, se_type = st)))), label = st)
    expect_true(all(is.na(coef(fit(y ~ zero - 1, data = dd, weights = w, se_type = st)))), label = st)
    expect_true(all(is.na(coef(fit(y ~ absorbed, data = dd, fixed_effects = ~ g, se_type = st)))), label = st)
  }
  for (st in c("CR0", "stata", "CR2", "CR3")) {
    expect_true(all(is.na(coef(fit(y ~ zero - 1, data = dd, clusters = g, se_type = st)))), label = st)
    expect_true(all(is.na(coef(fit(y ~ absorbed, data = dd, fixed_effects = ~ g, clusters = g, se_type = st)))), label = st)
  }
})
