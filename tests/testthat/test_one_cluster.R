# A regressor that differs from its common value in a single cluster: the
# clustered variance leaves that cluster out, and the fit says so.

one_cluster_data <- function() {
  set.seed(343)
  dd <- data.frame(g = rep(1:10, each = 6), x = rnorm(60), b = rep(1:2, each = 30))
  dd$y <- dd$x + rnorm(60) + rnorm(10)[dd$g]
  dd$one <- as.integer(dd$g == 4)
  dd$but_one <- 1L - dd$one
  dd$two <- as.integer(dd$g %in% c(4, 7))
  dd$region <- c("n", "n", "n", "e", "e", "s", "w", "w", "w", "w")[dd$g]
  dd
}

test_that("the variance is a tenth of the truth with one of ten clusters treated", {
  dd <- one_cluster_data()
  ratio <- function(m, se_type) {
    e <- enumerate_design(dd$y, dd$y, complete_assignments(10, m)[dd$g, ], function(d) {
      fit <- suppressWarnings(lm_robust(y ~ z, data = cbind(d, g = dd$g), clusters = g, se_type = se_type))
      list(coefficients = coef(fit)["z"], std.error = fit$std.error["z"])
    })
    e$reported / e$truth
  }
  for (st in c("CR0", "stata", "CR2", "CR3")) expect_lt(ratio(1, st), 0.15, label = st)
  expect_equal(ratio(2, "CR2"), 1)
})

test_that("lm_robust() warns under every clustered se_type", {
  dd <- one_cluster_data()
  for (st in c("CR0", "stata", "CR2", "CR3")) {
    expect_warning(lm_robust(y ~ one, data = dd, clusters = g, se_type = st), "^one takes a single value")
    expect_warning(lm_robust(y ~ but_one + x, data = dd, clusters = g, se_type = st), "^but_one takes")
  }
  expect_warning(lm_robust(y ~ one * x, data = dd, clusters = g), "^one, one:x each take")
  expect_warning(lm_robust(cbind(y, x) ~ one, data = dd, clusters = g), "^one takes")
  expect_warning(lm_robust(y ~ one, data = dd, fixed_effects = ~ b, clusters = g, se_type = "CR0"), "^one takes")
  expect_warning(lm_robust(y ~ one + x - 1, data = dd, clusters = g), "^one takes")
  # A cluster without weight is not in the fit.
  dd$w <- as.numeric(dd$g != 7)
  expect_warning(lm_robust(y ~ two, data = dd, clusters = g, weights = w), "^two takes")
})

test_that("the score of the cluster is zero, which is what the warning reports", {
  dd <- one_cluster_data()
  fit <- suppressWarnings(lm_robust(y ~ one + x, data = dd, clusters = g))
  e <- dd$y - fitted(fit)
  expect_equal(sum(e[dd$g == 4]), 0)
  fit <- suppressWarnings(lm_robust(y ~ one, data = dd, fixed_effects = ~ b, clusters = g, se_type = "CR0"))
  expect_equal(sum((dd$y - fitted(fit))[dd$g == 4]), 0)
})

test_that("ordinary clustered fits do not warn", {
  dd <- one_cluster_data()
  expect_no_warning(lm_robust(y ~ two + x, data = dd, clusters = g))
  expect_no_warning(lm_robust(y ~ x + factor(g), data = dd, clusters = g))
  expect_no_warning(lm_robust(y ~ two * region, data = dd, clusters = g))
  expect_no_warning(lm_robust(y ~ x * factor(g), data = dd, clusters = g))
  expect_no_warning(lm_robust(y ~ one, data = dd))
  expect_no_warning(lm_robust(y ~ one, data = dd, clusters = g, se_type = "none"))
  # Without a constant in the model the common value has to be zero.
  expect_no_warning(lm_robust(y ~ but_one + x - 1, data = dd, clusters = g))
  # Neither a dropped regressor nor one already reported as NA has a standard
  # error to warn about.
  expect_no_warning(suppressMessages(
    lm_robust(y ~ one, data = dd, fixed_effects = ~ g, clusters = g, se_type = "CR0")
  ))
  expect_no_warning(suppressMessages(
    lm_robust(y ~ one, data = dd, clusters = g, subset = g %in% 4:5, se_type = "CR0")
  ))
})

test_that("lm_lin() warns about the treatment and not the covariates", {
  dd <- one_cluster_data()
  expect_warning(lm_lin(y ~ one, ~ x, data = dd, clusters = g), "^one takes a single value")
  expect_warning(lm_lin(y ~ arm, ~ x, data = transform(dd, arm = ifelse(g == 4, "c", ifelse(g > 5, "b", "a"))), clusters = g),
                 "^armc takes a single value")
  expect_no_warning(lm_lin(y ~ two, ~ x, data = dd, clusters = g))
  expect_no_warning(suppressMessages(lm_lin(y ~ two, ~ one + x, data = dd, clusters = g)))
})
