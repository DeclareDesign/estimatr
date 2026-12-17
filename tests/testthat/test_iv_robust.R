library(estimatr)

# iv_robust's own behaviour: the 2SLS estimate, its residuals, its diagnostics,
# and the regressions filed against it.
#
# HC0 through HC3, CR0 and CR2 against sandwich and clubSandwich are in
# test_vs_sandwich.R and test_vs_clubsandwich.R; Stata's ivregress in
# test_vs_stata.R; reparameterisations and respelled instruments in
# test_invariance.R; underidentified models in test_degenerate.R.

iv_data <- function() {
  set.seed(42)
  n <- 200
  d <- data.frame(
    x = rnorm(n),
    w = rnorm(n),
    inst = rnorm(n),
    inst2 = rnorm(n),
    wt = runif(n, 0.5, 2)
  )
  d$en <- d$inst + 0.5 * d$inst2 + rnorm(n)
  d$y <- 1 + d$en + d$w + rnorm(n)
  d
}

d <- iv_data()

# Measured gaps against ivreg below are at most 4e-14.
IV_TOL <- 1e-10

test_that("2SLS matches ivreg, with an exogenous covariate and with weights", {
  # Classical, where ivreg's own vcov() is the same estimator. The robust
  # variances are compared through sandwich in test_vs_sandwich.R.
  skip_if_not_installed("ivreg")
  fit <- iv_robust(y ~ en + w | inst + w, data = d, se_type = "classical")
  ref <- ivreg::ivreg(y ~ en + w | inst + w, data = d)
  expect_equal(unname(fit$coefficients), unname(coef(ref)), tolerance = IV_TOL)
  expect_equal(unname(fit$vcov), unname(vcov(ref)), tolerance = IV_TOL)

  fit <- iv_robust(y ~ en + w | inst + w, data = d, se_type = "classical", weights = wt)
  ref <- ivreg::ivreg(y ~ en + w | inst + w, data = d, weights = wt)
  expect_equal(unname(fit$coefficients), unname(coef(ref)), tolerance = IV_TOL)
  expect_equal(unname(fit$vcov), unname(vcov(ref)), tolerance = IV_TOL)
})

test_that("just identified with one instrument, the slope is the ratio of covariances", {
  fit <- iv_robust(y ~ en | inst, data = d)
  expect_equal(fit$coefficients[["en"]], cov(d$y, d$inst) / cov(d$en, d$inst),
               tolerance = IV_TOL)
})

test_that("#345: iv_robust returns structural residuals", {
  m <- iv_robust(mpg ~ wt | am, data = mtcars)
  X <- cbind(1, mtcars$wt)
  expect_equal(unname(m$residuals), as.vector(mtcars$mpg - X %*% coef(m)),
               tolerance = 1e-12)
})

# ---- diagnostics ----

test_that("classical diagnostics match ivreg: weak instruments, Wu-Hausman, Sargan", {
  skip_if_not_installed("ivreg")
  fit <- iv_robust(y ~ en + w | inst + inst2 + w, data = d, se_type = "classical",
                   diagnostics = TRUE)
  ref <- summary(ivreg::ivreg(y ~ en + w | inst + inst2 + w, data = d),
                 diagnostics = TRUE)$diagnostics

  weak <- fit$diagnostic_first_stage_fstatistic
  expect_equal(weak[["value"]], ref["Weak instruments", "statistic"], tolerance = IV_TOL)
  expect_equal(weak[["nomdf"]], ref["Weak instruments", "df1"])
  expect_equal(weak[["dendf"]], ref["Weak instruments", "df2"])
  expect_equal(weak[["p.value"]], ref["Weak instruments", "p-value"], tolerance = IV_TOL)

  wu <- fit$diagnostic_endogeneity_test
  expect_equal(wu[["value"]], ref["Wu-Hausman", "statistic"], tolerance = IV_TOL)
  expect_equal(wu[["numdf"]], ref["Wu-Hausman", "df1"])
  expect_equal(wu[["dendf"]], ref["Wu-Hausman", "df2"])
  expect_equal(wu[["p.value"]], ref["Wu-Hausman", "p-value"], tolerance = IV_TOL)

  overid <- fit$diagnostic_overid_test
  expect_equal(overid[["value"]], ref["Sargan", "statistic"], tolerance = IV_TOL)
  expect_equal(overid[["df"]], ref["Sargan", "df1"])
  expect_equal(overid[["p.value"]], ref["Sargan", "p-value"], tolerance = IV_TOL)
})

test_that("robust weak-instrument and Wu-Hausman tests match ivreg given sandwich's variance", {
  # ivreg computes both as Wald tests when handed a variance function, which
  # makes it a reference for the robust versions too. It computes no robust
  # over-identification test; Wooldridge's score test is held to Stata's
  # `estat overid` in test_vs_stata.R.
  skip_if_not_installed("ivreg")
  skip_if_not_installed("sandwich")
  fml <- y ~ en + w | inst + inst2 + w
  ref_fit <- ivreg::ivreg(fml, data = d)
  for (ty in c("HC0", "HC1", "HC2", "HC3")) {
    fit <- iv_robust(fml, data = d, se_type = ty, diagnostics = TRUE)
    ref <- summary(ref_fit, vcov. = function(obj) sandwich::vcovHC(obj, type = ty),
                   diagnostics = TRUE)$diagnostics

    weak <- fit$diagnostic_first_stage_fstatistic
    expect_equal(weak[["value"]], ref["Weak instruments", "statistic"], tolerance = IV_TOL,
                 label = paste(ty, "weak-instrument F"))
    expect_equal(weak[["nomdf"]], ref["Weak instruments", "df1"])
    expect_equal(weak[["p.value"]], ref["Weak instruments", "p-value"], tolerance = IV_TOL,
                 label = paste(ty, "weak-instrument p"))

    wu <- fit$diagnostic_endogeneity_test
    expect_equal(wu[["value"]], ref["Wu-Hausman", "statistic"], tolerance = IV_TOL,
                 label = paste(ty, "Wu-Hausman"))
    expect_equal(wu[["numdf"]], ref["Wu-Hausman", "df1"])
    expect_equal(wu[["dendf"]], ref["Wu-Hausman", "df2"])
    expect_equal(wu[["p.value"]], ref["Wu-Hausman", "p-value"], tolerance = IV_TOL,
                 label = paste(ty, "Wu-Hausman p"))
  }
})

test_that("diagnostics are skipped with a warning under multiple outcomes, and the fit is unchanged", {
  # The score test died on a dims mismatch here, in 1.0.6 too.
  d2 <- d
  d2$y2 <- d$y + d$x
  expect_warning(
    both <- iv_robust(cbind(y, y2) ~ en + x | inst + inst2 + x, data = d2, diagnostics = TRUE),
    "not available with multiple outcomes"
  )
  plain <- iv_robust(cbind(y, y2) ~ en + x | inst + inst2 + x, data = d2)
  expect_null(both$diagnostic_endogeneity_test)
  expect_equal(both$coefficients, plain$coefficients)
  expect_equal(both$std.error, plain$std.error)
})

test_that("over-identified diagnostics work for every se_type, not just classical", {
  # `first_stage_fits` has its columns renamed `fit_<endog>`, and the rewritten
  # robust branch then indexed it by the bare endogenous names, so every
  # over-identified fit with a non-classical se_type died with "subscript out
  # of bounds". The classical branch took a different function and was fine,
  # which is why the whole path had no test.
  set.seed(2)
  n <- 500
  dd <- data.frame(z1 = rnorm(n), z2 = rnorm(n), z3 = rnorm(n), w = rnorm(n))
  dd$x <- dd$z1 + 0.5 * dd$z2 + 0.3 * dd$z3 + rnorm(n)
  dd$y <- dd$x + dd$w + rnorm(n)
  fml <- y ~ x + w | z1 + z2 + z3 + w

  for (ty in c("classical", "HC0", "HC1", "HC2", "HC3")) {
    m <- iv_robust(fml, data = dd, se_type = ty, diagnostics = TRUE)
    ov <- m$diagnostic_overid_test
    expect_equal(names(ov), c("value", "df", "p.value"), info = ty)
    expect_true(is.finite(ov[["value"]]), info = ty)
    expect_equal(unname(ov[["df"]]), 2, info = ty)   # 3 instruments, 1 endogenous
  }

  # The robust branch is Wooldridge's score test, a different statistic from
  # Sargan's, and every non-classical se_type shares it.
  classical <- iv_robust(fml, data = dd, se_type = "classical", diagnostics = TRUE)
  rb <- vapply(c("HC0", "HC1", "HC2", "HC3"), function(ty) {
    iv_robust(fml, data = dd, se_type = ty, diagnostics = TRUE)$diagnostic_overid_test[["value"]]
  }, numeric(1))
  expect_equal(unname(diff(range(rb))), 0)
  expect_false(isTRUE(all.equal(rb[["HC0"]], classical$diagnostic_overid_test[["value"]])))
})

test_that("a clustered over-identification test sums the score's variance within clusters", {
  # estimatr 1.0.6, and the rewrite until this test, reported the unclustered
  # statistic for a clustered fit. Stata's estat overid computes nothing after
  # vce(cluster), so the reference is the definition: s' S^-1 s, with s the sum
  # of the score contributions and S their outer product summed within clusters.
  set.seed(3)
  n_clusters <- 40
  n <- 10 * n_clusters
  dd <- data.frame(g = rep(seq_len(n_clusters), each = 10), id = seq_len(n),
                   z1 = rnorm(n), z2 = rnorm(n), z3 = rnorm(n), w = rnorm(n))
  dd$x <- dd$z1 + 0.5 * dd$z2 + 0.3 * dd$z3 + rnorm(n)
  dd$y <- dd$x + dd$w + rnorm(n) + rep(rnorm(n_clusters), each = 10)
  fml <- y ~ x + w | z1 + z2 + z3 + w
  overid <- function(...) {
    iv_robust(fml, data = dd, diagnostics = TRUE, ...)$diagnostic_overid_test
  }

  X <- cbind(1, dd$x, dd$w)
  Z <- cbind(1, dd$z1, dd$z2, dd$z3, dd$w)
  xhat <- qr.fitted(qr(Z), X)
  u <- as.vector(dd$y - X %*% qr.coef(qr(xhat), dd$y))
  k <- qr.resid(qr(xhat), cbind(dd$z2, dd$z3)) * u
  s <- colSums(k)
  by_definition <- drop(s %*% solve(crossprod(rowsum(k, dd$g)), s))

  for (ty in c("CR0", "stata", "CR2")) {
    ov <- overid(clusters = g, se_type = ty)
    expect_equal(ov[["value"]], by_definition, tolerance = 1e-10, label = ty)
    expect_equal(unname(ov[["df"]]), 2, label = ty)
  }
  expect_false(isTRUE(all.equal(by_definition, overid(se_type = "HC0")[["value"]])))

  # One observation per cluster is the unclustered statistic.
  expect_equal(overid(clusters = id, se_type = "CR0")[["value"]],
               overid(se_type = "HC0")[["value"]], tolerance = 1e-12)

  # With no more clusters than restrictions S is singular, and the statistic
  # would equal the number of clusters whatever the data.
  dd$g2 <- rep(1:2, each = n / 2)
  expect_warning(ov <- overid(clusters = g2, se_type = "CR0"),
                 "no more clusters than overidentifying restrictions")
  expect_true(is.na(ov[["value"]]))

  # A cluster whose weights are all zero is not a cluster. The guard counted
  # rows of the cluster sums, where such a cluster is a row of zeros, so three
  # clusters with one weighted out returned exactly 2 on 2 df with no warning.
  dd$g3 <- rep(1:3, length.out = n)
  dd$w3 <- as.numeric(dd$g3 != 3)
  expect_warning(ov <- overid(weights = w3, clusters = g3, se_type = "CR0"),
                 "no more clusters than overidentifying restrictions")
  expect_true(is.na(ov[["value"]]))
})

test_that("the robust over-identification test does not depend on instrument order (#436)", {
  # The test residualized the first m excluded instruments by position. Here
  # take-up is equal in the control and b arms, so xhat is exactly
  # 0.2 + 0.6 a and residualizing `a` left only rounding error: `a + b` gave
  # p = 0.107 and `b + a` gave 0.00048. The reference residualizes `b`, the
  # instrument that still varies once xhat is fixed.
  dd <- data.frame(arm = rep(0:2, each = 100))
  dd$a <- as.integer(dd$arm == 1)
  dd$b <- as.integer(dd$arm == 2)
  dd$x <- as.integer(rep(1:100, 3) <= rep(c(20, 80, 20), each = 100))
  dd$g <- rep(1:30, 10)
  set.seed(343)
  dd$y <- dd$x + 0.6 * dd$b + rnorm(300)
  dd$wt <- runif(300, 0.5, 2)

  xhat <- qr.fitted(qr(cbind(1, dd$a, dd$b)), cbind(1, dd$x))
  u <- as.vector(dd$y - cbind(1, dd$x) %*% qr.coef(qr(xhat), dd$y))
  k <- qr.resid(qr(xhat), dd$b) * u
  by_definition <- sum(k)^2 / sum(k^2)
  by_definition_cl <- sum(k)^2 / sum(rowsum(k, dd$g)^2)

  overid <- function(fml, ...) {
    iv_robust(fml, data = dd, diagnostics = TRUE, ...)$diagnostic_overid_test[["value"]]
  }
  for (fml in list(y ~ x | a + b, y ~ x | b + a)) {
    lab <- deparse(fml)
    expect_equal(overid(fml, se_type = "HC2"), by_definition, tolerance = 1e-10, label = lab)
    expect_equal(overid(fml, clusters = g, se_type = "CR2"), by_definition_cl,
                 tolerance = 1e-10, label = lab)
  }
  expect_equal(overid(y ~ x | a + b, weights = wt, clusters = g),
               overid(y ~ x | b + a, weights = wt, clusters = g), tolerance = 1e-10)

  # Two restrictions: every order of three instruments gives one statistic,
  # weighted and clustered as well.
  set.seed(343)
  n <- 400
  ee <- data.frame(z1 = rnorm(n), z2 = rnorm(n), z3 = rnorm(n), w = rnorm(n),
                   wt = runif(n, 0.5, 2), g = rep(1:40, 10))
  ee$x <- ee$z1 + 0.5 * ee$z2 + rnorm(n)
  ee$y <- ee$x + ee$w + 0.3 * ee$z3 + rnorm(n)
  orders <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  by_order <- vapply(orders, function(o) {
    fml <- as.formula(paste("y ~ x + w | w +", paste0("z", o, collapse = " + ")))
    iv_robust(fml, data = ee, weights = wt, clusters = g, diagnostics = TRUE)$diagnostic_overid_test[["value"]]
  }, numeric(1))
  expect_equal(diff(range(by_order)), 0, tolerance = 1e-10)

})

test_that("the over-identification test counts the restrictions the fit can test", {
  # An endogenous regressor the instruments do not identify leaves no IV fit to
  # test. Sargan's statistic was then n R^2 of y on the instruments, the
  # reduced form, on one df too few; the score test tested whichever
  # instrument came first.
  set.seed(343)
  ff <- data.frame(a = rep(c(0, 1, 0), each = 50), b = rep(c(0, 0, 1), each = 50))
  ff$x <- rep(c(rep(1, 10), rep(0, 40)), 3)
  ff$y <- rnorm(150)
  for (ty in c("classical", "HC2")) {
    expect_warning(
      ov <- suppressMessages(iv_robust(y ~ x | a + b, data = ff, se_type = ty,
                                       diagnostics = TRUE)),
      "an endogenous regressor is not identified", label = ty
    )
    expect_true(all(is.na(ov$diagnostic_overid_test)), label = ty)
  }

  # Fewer instruments than endogenous regressors: the count was -1 df, with a
  # "NaNs produced" warning under the classical test.
  n <- 300
  gg <- data.frame(z1 = rnorm(n), z2 = rnorm(n), z3 = rnorm(n))
  gg$x1 <- gg$z1 + gg$z2 + rnorm(n)
  gg$x2 <- gg$z1 + rnorm(n)
  gg$y <- gg$x1 + 0.3 * gg$z3 + rnorm(n)
  for (ty in c("classical", "HC2")) {
    expect_warning(
      ov <- suppressMessages(iv_robust(y ~ x1 + x2 | z1, data = gg, se_type = ty,
                                       diagnostics = TRUE)),
      "an endogenous regressor is not identified", label = ty
    )
    expect_true(all(is.na(ov$diagnostic_overid_test)), label = ty)
    # Wu-Hausman had compared against residuals for the dropped regressor
    # too, so it did not test the fit that is reported, y ~ x1 | z1.
    expect_true(all(is.na(ov$diagnostic_endogeneity_test)), label = ty)
    expect_true(all(is.finite(ov$diagnostic_first_stage_fstatistic)), label = ty)
  }

  # An endogenous regressor dropped as collinear with another is not a
  # regressor to identify: the test is the one on the model without it.
  # Counting it ran the test on one df too few, or not at all.
  gg$x1_double <- 2 * gg$x1
  overid <- function(fml, ...) {
    suppressMessages(iv_robust(fml, data = gg, diagnostics = TRUE, ...))$diagnostic_overid_test
  }
  for (ty in c("classical", "HC2")) {
    expect_equal(overid(y ~ x1 + x1_double | z1 + z2 + z3, se_type = ty),
                 overid(y ~ x1 | z1 + z2 + z3, se_type = ty),
                 tolerance = 1e-10, label = ty)
    expect_equal(overid(y ~ x1 + x1_double | z1 + z2, se_type = ty),
                 overid(y ~ x1 | z1 + z2, se_type = ty),
                 tolerance = 1e-10, label = ty)
  }
  expect_equal(unname(overid(y ~ x1 + x1_double | z1 + z2 + z3)[["df"]]), 2)
})

test_that("with weights, each diagnostic is the test on the weighted model under the fit's variance", {
  # estimatr 1.0.6 returned NA for a weighted over-identification test silently.
  # Each statistic is now the unweighted one on the weighted fit's transformed
  # data, sqrt(w) times each column, under the variance the fit uses for its
  # coefficients: Sargan's for classical, the score test for robust. That
  # transformation is the reference.
  set.seed(4)
  n <- 300
  dd <- data.frame(g = rep(1:30, each = 10), z1 = rnorm(n), z2 = rnorm(n),
                   w = rnorm(n), wt = runif(n, 0.5, 2))
  dd$x <- dd$z1 + 0.5 * dd$z2 + rnorm(n)
  dd$y <- dd$x + dd$w + rnorm(n) + rep(rnorm(30), each = 10)
  fml <- y ~ x + w | z1 + z2 + w
  overid <- function(...) {
    iv_robust(fml, data = dd, diagnostics = TRUE, ...)$diagnostic_overid_test[["value"]]
  }

  sw <- sqrt(dd$wt)
  X <- cbind(1, dd$x, dd$w) * sw
  Z <- cbind(1, dd$z1, dd$z2, dd$w) * sw
  xhat <- qr.fitted(qr(Z), X)
  u <- as.vector(dd$y * sw - X %*% qr.coef(qr(xhat), dd$y * sw))
  k <- qr.resid(qr(xhat), cbind(dd$z2 * sw)) * u
  s <- colSums(k)
  by_definition <- drop(s %*% solve(crossprod(k), s))
  by_definition_cl <- drop(s %*% solve(crossprod(rowsum(k, dd$g)), s))

  expect_silent(hc <- iv_robust(fml, data = dd, weights = wt, se_type = "HC1",
                                diagnostics = TRUE))
  expect_equal(hc$diagnostic_overid_test[["value"]], by_definition, tolerance = 1e-10)
  expect_true(is.finite(hc$diagnostic_endogeneity_test[["value"]]))
  expect_equal(overid(weights = wt, clusters = g, se_type = "CR2"), by_definition_cl,
               tolerance = 1e-10)

  # Rescaling the weights changes nothing, and unit weights give the unweighted test.
  dd$wt10 <- 10 * dd$wt
  dd$one <- 1
  expect_equal(overid(weights = wt10, se_type = "HC1"), by_definition, tolerance = 1e-10)
  expect_equal(overid(weights = one, se_type = "HC1"), overid(se_type = "HC1"),
               tolerance = 1e-10)

  # Classical: Sargan's statistic, n times the uncentered R^2 of the transformed
  # residuals on the transformed instruments.
  sargan_by_definition <- n * sum(qr.fitted(qr(Z), u)^2) / sum(u^2)
  expect_silent(cl <- iv_robust(fml, data = dd, weights = wt, se_type = "classical",
                                diagnostics = TRUE))
  expect_equal(cl$diagnostic_overid_test[["value"]], sargan_by_definition, tolerance = 1e-10)
  expect_true(is.finite(cl$diagnostic_endogeneity_test[["value"]]))

  # A zero-weight row is not an observation: both statistics equal the fit with
  # those rows dropped.
  dd$wt0 <- replace(dd$wt, 1:5, 0)
  for (ty in c("classical", "HC1")) {
    expect_equal(overid(weights = wt0, se_type = ty),
                 iv_robust(fml, data = dd[-(1:5), ], weights = wt, se_type = ty,
                           diagnostics = TRUE)$diagnostic_overid_test[["value"]],
                 tolerance = 1e-10, label = ty)
  }
})

test_that("printed diagnostics carry every first stage and its degrees of freedom", {
  # The table read the first-stage df as "numdf", a name the vector does not
  # have, so Df1 printed NA on every fit; with two endogenous regressors the
  # statistic and p-value printed NA too, since those entries are named
  # "<var>:value".
  one <- summary(iv_robust(mpg ~ hp + gear | wt + am + gear, data = mtcars,
                           diagnostics = TRUE))
  tab <- build_ivreg_diagnostics_mat(one)
  fs <- one$diagnostic_first_stage_fstatistic
  expect_equal(rownames(tab), c("Weak instruments", "Wu-Hausman", "Score (robust)"))
  expect_equal(unname(tab["Weak instruments", ]),
               unname(fs[c("value", "nomdf", "dendf", "p.value")]))

  two <- summary(iv_robust(mpg ~ hp + am | wt + gear, data = mtcars,
                           se_type = "classical", diagnostics = TRUE))
  tab2 <- build_ivreg_diagnostics_mat(two)
  fs2 <- two$diagnostic_first_stage_fstatistic
  expect_equal(rownames(tab2),
               c("Weak instruments (hp)", "Weak instruments (am)", "Wu-Hausman", "Sargan"))
  expect_equal(unname(tab2[1:2, "value"]), unname(fs2[c("hp:value", "am:value")]))
  expect_equal(unname(tab2[1:2, "p.value"]), unname(fs2[c("hp:p.value", "am:p.value")]))
  expect_false(anyNA(tab2[1:3, ]))
  expect_output(print(two), "Weak instruments \\(am\\)")
})

test_that("#389: glance() works with multiple endogenous regressors", {
  m <- iv_robust(mpg ~ hp + wt | am + cyl, data = mtcars, diagnostics = TRUE)
  g <- glance(m)
  expect_equal(nrow(g), 1L)
  # reports the weakest of the per-regressor first stages
  fs <- m$diagnostic_first_stage_fstatistic
  expect_equal(g$statistic.weakinst, unname(min(fs[grep("(^|:)value$", names(fs))])))
})

test_that("#397: model.frame() on iv_robust returns the model variables", {
  # Called directly: loading clubSandwich registers a model.frame method for
  # this class too, so bare dispatch depends on what the suite loaded first.
  m <- iv_robust(mpg ~ wt + hp | am + hp, data = mtcars)
  mf <- estimatr:::model.frame.iv_robust(m)
  expect_equal(nrow(mf), nrow(mtcars))
  expect_setequal(names(mf), c("mpg", "wt", "hp", "am"))
})

test_that("a `.` on either side of the IV formula expands against the data", {
  # `lm_robust(y ~ ., ...)` has been tested since 1.0; the IV case never was,
  # and it takes a different route. A dot in a two-part formula is expanded by
  # the Formula package, which records the result in a `Formula_without_dot`
  # attribute that clean_model_data() reads instead of the call's own formula.
  # The regressor and instrument sides expand separately, and the exclusion
  # arithmetic (`. - en`) has to survive on both.
  d <- iv_data()
  explicit <- iv_robust(y ~ en + x + w | inst + inst2 + x + w, data = d)
  kept <- names(explicit$coefficients)

  cases <- list(
    instruments = iv_robust(y ~ en + x + w | . - en - wt, data = d),
    regressors  = iv_robust(y ~ . - inst - inst2 - wt | inst + inst2 + x + w, data = d),
    both        = iv_robust(y ~ . - inst - inst2 - wt | . - en - wt, data = d)
  )
  for (nm in names(cases)) {
    # Compared by name, because a dot expands in the data frame's column order
    # and so reaches the same model with the terms in a different order. That
    # is `lm()`'s behaviour too, and it is pinned below rather than worked
    # around here.
    expect_setequal(names(cases[[nm]]$coefficients), kept)
    expect_equal(cases[[nm]]$coefficients[kept], explicit$coefficients,
                 label = paste(nm, "coefficients"))
    expect_equal(cases[[nm]]$std.error[kept], explicit$std.error,
                 label = paste(nm, "standard errors"))
  }

  # The dot's expansion order is the data frame's, not the explicit formula's.
  expect_equal(cases$instruments$term, c("(Intercept)", "en", "x", "w"))
  expect_equal(cases$regressors$term, c("(Intercept)", "x", "w", "en"))
  expect_equal(cases$both$term, c("(Intercept)", "x", "w", "en"))

  # Second channel: the expansion is a formula question rather than an estimatr
  # one, so it is pinned against the package that owns the convention.
  skip_if_not_installed("ivreg")
  a <- ivreg::ivreg(y ~ en + x + w | inst + inst2 + x + w, data = d)
  expect_equal(cases$both$coefficients[kept], coef(a)[kept])
})

test_that("#305: the first-stage F skips an excluded instrument the weights made collinear", {
  # The zero weights on group A leave the B and C dummies summing to the
  # intercept, so the weighted first stage drops C and returns it as NA. The
  # coefficients were NA-padded while the variance matrix was not, so the
  # tested positions pointed at the wrong rows and the F came back NA.
  set.seed(343)
  n <- 300
  b <- data.frame(
    group = factor(rep(c("A", "B", "C"), n / 3)),
    weights = rep(c(0, 1, 2), n / 3),
    z = rnorm(n)
  )
  b$x <- 2 * b$z + rnorm(n)
  b$y <- 3 * b$x + rnorm(n)

  fit <- suppressMessages(suppressWarnings(
    iv_robust(y ~ x | z + group, data = b, weights = weights, se_type = "classical",
              diagnostics = TRUE)
  ))
  fs <- fit$diagnostic_first_stage_fstatistic

  pos <- b[b$weights > 0, ]
  reference <- anova(
    lm(x ~ 1, data = pos, weights = weights),
    lm(x ~ z + group, data = pos, weights = weights)
  )
  expect_false(is.na(fs[["value"]]))
  expect_equal(fs[["nomdf"]], 2)
  expect_equal(fs[["value"]], reference$F[2], tolerance = 1e-8)
})

test_that("#305: a regressor the weights made collinear stays exogenous", {
  # The same zero weights, now with group among the regressors. The first
  # stage reproduces the C dummy on every row with positive weight and misses
  # it on group A, so measured unweighted C was called endogenous: it got a
  # first-stage F of its own and the overidentification test ran on -1
  # degrees of freedom. Every diagnostic should be the one the fit gives with
  # the zero-weight rows dropped.
  set.seed(343)
  n <- 300
  b <- data.frame(
    group = factor(rep(c("A", "B", "C"), n / 3)),
    weights = rep(c(0, 1, 2), n / 3),
    z = rnorm(n),
    z2 = rnorm(n)
  )
  b$x <- 2 * b$z + b$z2 + rnorm(n)
  b$y <- 3 * b$x + rnorm(n)
  pos <- b[b$weights > 0, ]

  diagnostics_of <- function(formula, data, se_type) {
    fit <- suppressMessages(suppressWarnings(
      iv_robust(formula, data = data, weights = weights, se_type = se_type,
                diagnostics = TRUE)
    ))
    unlist(fit[grep("^diagnostic", names(fit))])
  }

  for (se_type in c("classical", "HC2")) {
    for (formula in list(y ~ group + x | z + group, y ~ group + x | z + z2 + group)) {
      full <- diagnostics_of(formula, b, se_type)
      expect_equal(full, diagnostics_of(formula, pos, se_type), tolerance = 1e-8)
      expect_false(any(grepl("groupC", names(full))))
    }
  }
})

test_that("model.frame() on iv_robust keeps the fit's rows when a cluster is missing", {
  d <- mtcars
  d$cl <- rep(1:8, 4)
  d$cl[2] <- NA
  expect_warning(m <- iv_robust(mpg ~ wt + hp | am + hp, data = d, clusters = cl), "cluster")
  mf <- estimatr:::model.frame.iv_robust(m)
  expect_equal(nrow(mf), nobs(m))
  expect_false("Mazda RX4 Wag" %in% rownames(mf))
})

test_that("#335: each first-stage fit is the lm_robust fit of its endogenous regressor", {
  di <- d
  di$en2 <- di$inst2 - 0.3 * di$inst + rnorm(nrow(di))
  di$cl <- rep(1:20, each = 10)
  di$g <- rep(1:8, 25)
  cases <- list(
    list(),
    list(se_type = "classical"),
    list(clusters = quote(cl), se_type = "stata"),
    list(weights = quote(wt), clusters = quote(cl)),
    list(fixed_effects = quote(~ g), se_type = "HC2"),
    list(fixed_effects = quote(~ g), clusters = quote(cl), se_type = "CR2"),
    list(se_type = "HC2", df_type = "satterthwaite")
  )
  fields <- c("coefficients", "std.error", "df", "p.value", "conf.low", "conf.high",
              "vcov", "r.squared", "adj.r.squared", "fstatistic", "proj_r.squared",
              "nobs", "df.residual", "fitted.values", "residuals", "fixed_effects")
  for (a in cases) {
    fit <- do.call(iv_robust, c(list(y ~ en + en2 + w | inst + inst2 + w, data = quote(di), first_stage = TRUE), a))
    expect_identical(names(fit$first_stage), c("en", "en2"))
    for (endog in c("en", "en2")) {
      ref <- do.call(lm_robust, c(list(reformulate(c("inst", "inst2", "w"), endog), data = quote(di)), a))
      expect_s3_class(fit$first_stage[[endog]], "lm_robust")
      expect_equal(fit$first_stage[[endog]][fields], ref[fields], tolerance = 1e-12)
      expect_equal(tidy(eval(fit$first_stage[[endog]]$call)), tidy(ref))
    }
  }
})

test_that("#335: a factor's dummy columns each get a first-stage fit and no call", {
  fit <- iv_robust(mpg ~ factor(gear) + am | carb + wt + am, data = mtcars, first_stage = TRUE)
  expect_identical(names(fit$first_stage), c("factor(gear)4", "factor(gear)5"))
  expect_null(fit$first_stage[["factor(gear)4"]]$call)
  ref <- lm_robust(as.numeric(gear == 4) ~ carb + wt + am, data = mtcars)
  expect_equal(fit$first_stage[["factor(gear)4"]]$std.error, ref$std.error)
})

test_that("#335: the first stage is returned only when asked for", {
  fit <- iv_robust(mpg ~ hp | wt, data = mtcars)
  expect_false("first_stage" %in% names(fit))
  fit_fs <- iv_robust(mpg ~ hp | wt, data = mtcars, first_stage = TRUE)
  expect_s3_class(fit_fs$first_stage$hp, "lm_robust")
  expect_null(fit_fs$first_stage$hp$call$first_stage)
  expect_equal(tidy(fit_fs), tidy(fit))
})

test_that("#376: a three-part formula is ivreg's two-part one, endogenous regressors first", {
  d <- iv_data()
  args <- list(
    list(),
    list(clusters = quote(round(x))),
    list(weights = quote(wt)),
    list(fixed_effects = ~ round(w)),
    list(diagnostics = TRUE, se_type = "classical")
  )
  for (a in args) {
    three <- do.call(iv_robust, c(list(y ~ x + w | en | inst + inst2, data = quote(d), first_stage = TRUE), a))
    two <- do.call(iv_robust, c(list(y ~ en + x + w | inst + inst2 + x + w, data = quote(d), first_stage = TRUE), a))
    lab <- paste(names(a), collapse = ", ")
    expect_equal(tidy(three), tidy(two), label = lab)
    expect_equal(three$first_stage, two$first_stage, label = lab)
    expect_equal(three$diagnostic_overid_test, two$diagnostic_overid_test, label = lab)
  }

  # The stored formula is the two-part one, as ivreg stores it, so every
  # method that rebuilds the design reads one form; the call keeps the user's.
  fit <- iv_robust(y ~ x + w | en | inst + inst2, data = d, first_stage = TRUE)
  expect_identical(deparse1(formula(fit)), "y ~ en + x + w | inst + inst2 + x + w")
  expect_identical(deparse1(fit$call$formula), "y ~ x + w | en | inst + inst2")
  expect_identical(deparse1(fit$first_stage$en$call$formula), "en ~ inst + inst2 + x + w")
  two <- iv_robust(y ~ en + x + w | inst + inst2 + x + w, data = d)
  expect_equal(coef(update(fit, . ~ . - w | . - w)),
               coef(iv_robust(y ~ en + x | inst + inst2 + x, data = d)))
  expect_equal(coef(update(fit, . ~ . - w)), coef(update(two, . ~ . - w)))
  expect_equal(model.frame(fit), model.frame(two))

  # With no exogenous regressors the first part is the intercept alone.
  expect_equal(coef(iv_robust(y ~ 1 | en | inst, data = d)),
               coef(iv_robust(y ~ en | inst, data = d)))

  expect_error(iv_robust(y ~ x | en | inst | inst2, data = d), "at most three parts")

  # Second channel: the same formula in ivreg, compared with the names on, so
  # the order of the coefficients is pinned along with their values.
  skip_if_not_installed("ivreg")
  ref <- ivreg::ivreg(y ~ x + w | en | inst + inst2, data = d)
  # ivreg's stored formula keeps the parentheses `en + (x + w)`; the terms of
  # each part, in order, are the same.
  part_labels <- function(f, i) attr(terms(Formula::as.Formula(f), rhs = i), "term.labels")
  for (i in 1:2) {
    expect_identical(part_labels(formula(fit), i), part_labels(formula(ref), i))
  }
  expect_equal(fit$coefficients, coef(ref), tolerance = IV_TOL)
  expect_equal(predict(fit, newdata = d[1:5, ]), predict(ref, newdata = d[1:5, ]),
               tolerance = IV_TOL)
})
