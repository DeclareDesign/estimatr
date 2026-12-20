# Where two methods describe the same quantity they give the same answer. Each
# interval here is a linear combination of coefficients, so confint(), tidy(),
# predict(), emmeans, and lh_robust() are five routes to one number.

agreement_data <- function() {
  set.seed(343)
  # Unequal clusters, so that CR2's degrees of freedom differ by coefficient.
  g <- rep(1:12, times = c(2, 3, 3, 4, 5, 5, 6, 8, 9, 12, 15, 20))
  n <- length(g)
  dd <- data.frame(
    g = g, x = rnorm(n) + rnorm(12)[g], z = as.integer(g %% 3 == 0), w = runif(n, 0.5, 2)
  )
  dd$inst <- dd$x + rnorm(n)
  dd$f <- factor(dd$z, labels = c("a", "b"))
  dd$y <- dd$x + dd$z + rnorm(n) + rnorm(12)[g]
  dd
}

unclustered <- c("classical", "HC0", "HC1", "HC2", "HC3")
clustered <- c("CR0", "stata", "CR2", "CR3")

# One fit per se_type, weighted and not, with the lh_robust() of `hypothesis`.
agreement_fits <- function(dd) {
  grid <- expand.grid(se_type = c(unclustered, clustered), weighted = c(FALSE, TRUE),
                      stringsAsFactors = FALSE)
  lapply(seq_len(nrow(grid)), function(i) {
    args <- list(formula = y ~ x + z, data = quote(dd), se_type = grid$se_type[i])
    if (grid$weighted[i]) args$weights <- quote(w)
    if (grid$se_type[i] %in% clustered) args$clusters <- quote(g)
    list(args = args, label = paste(grid$se_type[i], if (grid$weighted[i]) "weighted"))
  })
}

test_that("confint(), tidy(), and predict() agree on every coefficient", {
  dd <- agreement_data()
  for (case in agreement_fits(dd)) {
    m <- do.call(lm_robust, case$args)
    ci <- unname(confint(m))
    td <- tidy(m)
    expect_equal(cbind(td$conf.low, td$conf.high), ci, label = case$label)
    at_zero <- predict(m, newdata = data.frame(x = 0, z = 0), interval = "confidence")$fit
    expect_equal(unname(at_zero[1, 2:3]), ci[1, ], label = case$label)
  }
})

test_that("predict() and lh_robust() agree on a combination of coefficients", {
  skip_if_not_installed("car")
  dd <- agreement_data()
  at <- data.frame(x = c(1.5, -2), z = 1)
  hypotheses <- c("(Intercept) + 1.5*x + z = 0", "(Intercept) - 2*x + z = 0")
  for (case in agreement_fits(dd)) {
    m <- do.call(lm_robust, case$args)
    lh <- do.call(lh_robust, c(case$args, list(linear_hypothesis = hypotheses)))$lh
    p <- predict(m, newdata = at, interval = "confidence", se.fit = TRUE)
    expect_equal(unname(p$se.fit), lh$std.error, label = case$label)
    expect_equal(unname(p$fit), unname(cbind(lh$coefficients, lh$conf.low, lh$conf.high)),
                 label = case$label)
  }
})

test_that("predict() and lh_robust() agree under every `df_type`", {
  skip_if_not_installed("car")
  dd <- agreement_data()
  for (dt in c("residual", "satterthwaite", "welch")) {
    m <- lm_robust(y ~ z, data = dd, df_type = dt)
    lh <- lh_robust(y ~ z, data = dd, df_type = dt, linear_hypothesis = "(Intercept) + z = 0")$lh
    p <- predict(m, newdata = data.frame(z = 1), interval = "confidence")$fit
    expect_equal(unname(p[1, 2:3]), c(lh$conf.low, lh$conf.high), label = dt)
  }
})

test_that("a CR2 prediction has clubSandwich's degrees of freedom", {
  skip_if_not_installed("clubSandwich")
  dd <- agreement_data()
  L <- rbind(c(1, 1.5, 1), c(1, -2, 1))
  m <- lm_robust(y ~ x + z, data = dd, clusters = g)
  theirs <- clubSandwich::linear_contrast(
    lm(y ~ x + z, data = dd), vcov = "CR2", cluster = dd$g, contrasts = L, test = "Satterthwaite"
  )
  expect_equal(contrast_df_function(m)(L), theirs$df, tolerance = 1e-6)
  # Not the smallest of the coefficients', the approximation this replaced.
  expect_false(isTRUE(all.equal(contrast_df_function(m)(L)[1], min(m$df), tolerance = 1e-3)))
})

test_that("emmeans agrees with predict() on every se_type", {
  skip_if_not_installed("emmeans")
  dd <- agreement_data()
  for (st in c(unclustered, clustered)) {
    args <- list(formula = y ~ f + x, data = quote(dd), se_type = st)
    if (st %in% clustered) args$clusters <- quote(g)
    m <- do.call(lm_robust, args)
    e <- as.data.frame(emmeans::emmeans(m, "f", at = list(x = 1)))
    p <- predict(m, newdata = data.frame(f = c("a", "b"), x = 1), interval = "confidence")$fit
    expect_equal(cbind(e$emmean, e$lower.CL, e$upper.CL), unname(p), label = st)
    gap <- as.data.frame(pairs(emmeans::emmeans(m, "f"), reverse = TRUE))
    expect_equal(gap$df, m$df[["fb"]], label = st)
    expect_equal(gap$p.value, m$p.value[["fb"]], label = st)
  }
})

test_that("lm_lin() and iv_robust() predictions carry the fit's own inference", {
  dd <- agreement_data()
  lin <- lm_lin(y ~ z, ~ x, data = dd, clusters = g)
  p <- predict(lin, newdata = data.frame(z = 0, x = mean(dd$x)), interval = "confidence")$fit
  expect_equal(unname(p[1, 2:3]), unname(confint(lin)[1, ]))
  # Centred elsewhere, the same prediction is a single coefficient.
  iv <- iv_robust(y ~ x | inst, data = dd, clusters = g)
  shifted <- iv_robust(y ~ I(x - 2) | inst, data = dd, clusters = g)
  p <- predict(iv, newdata = data.frame(x = 2), interval = "confidence")$fit
  expect_equal(unname(p[1, 2:3]), unname(confint(shifted)[1, ]), tolerance = 1e-6)
})

test_that("a fit with `ci = FALSE` predicts with the degrees of freedom of one without", {
  dd <- agreement_data()
  at <- data.frame(x = 1, z = 1)
  for (st in clustered) {
    with_ci <- lm_robust(y ~ x + z, data = dd, clusters = g, se_type = st)
    without <- lm_robust(y ~ x + z, data = dd, clusters = g, se_type = st, ci = FALSE)
    expect_equal(predict(without, at, interval = "confidence"),
                 predict(with_ci, at, interval = "confidence"), label = st)
  }
})

test_that("predict() says so when the degrees of freedom are approximate", {
  dd <- agreement_data()
  m <- lm_robust(y ~ x + z, data = dd, clusters = g)
  at <- data.frame(x = 1, z = 1)
  exact <- predict(m, at, interval = "confidence")$fit
  dd$g <- rev(dd$g)
  expect_warning(p <- predict(m, at, interval = "confidence")$fit, "approximation")
  rm(dd)
  expect_warning(p <- predict(m, at, interval = "confidence")$fit, "approximation")
  expect_equal(p[1, 1], exact[1, 1])
  expect_equal(unname(p[1, 3] - p[1, 1]), qt(0.975, min(m$df)) * predict(m, at, se.fit = TRUE)$se.fit[[1]])
})
