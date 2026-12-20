library(estimatr)

# Fixed effects are absorbed via Frisch-Waugh-Lovell (FWL) demeaning.
# This gives bit-identical coefficients and residuals to the dummy-variable
# formulation.
#
# SE type support with fixed_effects. Every se_type is available; what differs
# is whether the fixed effects have to be expanded into dummies to get it.
#
#   Absorbed, no dummy matrix ever built:
#     HC0, HC1, HC2, HC3, classical, stata   (no clusters)
#     CR0, stata                             (with clusters)
#
#   Expands the dummies:
#     CR2                                    (with clusters)
#
# HC2 and HC3 need the hat values of the full [X | FE dummies] design, but
# those decompose exactly, for ANY number of factors: h_ii is the demeaned-X
# hat value plus diag(P_D), and fe_leverage() computes diag(P_D) without
# building D. An earlier version of this comment said HC2, HC3 and CR2 all
# errored under fixed_effects; only the first two were ever expensive, and
# neither is any more.
#
# CR2 is the one left that expands. It needs the whole per-cluster BLOCK of the
# hat matrix rather than its diagonal, and no such decomposition exists, so it
# costs roughly O(J^3) in the number of FE levels, exactly as 1.0.6 did. It is
# built only when CR2 is actually asked for, never to satisfy a default: with
# fixed_effects and clusters the default is CR0, with a warning saying so.
# Weighted CR2 with fixed_effects is refused, as it was in 1.0.6.

dat <- ref_data_fe()
n <- nrow(dat)

test_that("FE df.residual is n - k - (B-1) - 1", {
  m <- lm_robust(y ~ z + x, data = dat, fixed_effects = ~bl)
  # 2 covariates, 20 blocks (19 dummies + intercept absorbed) → 200 - 2 - 20 = 178
  expect_equal(m$df.residual, n - 2L - 20L)
})

# ---- defaults and se_type behaviour ----

test_that("one-way FE default se_type is HC2 (no clusters)", {
  # Was HC1: HC2 used to be unaffordable with absorbed FE. The leverage
  # identity makes it exact and cheap, so the default is the package's
  # ordinary one again, and it matches estimatr for this call.
  # See test_fe_leverage.R.
  m <- lm_robust(y ~ z, data = dat, fixed_effects = ~bl)
  expect_equal(m$se_type, "HC2")
})

test_that("FE default se_type is CR0 (with clusters)", {
  expect_warning(m <- lm_robust(y ~ z, data = dat, fixed_effects = ~bl, clusters = cl),
                 "`se_type` defaults to")
  expect_equal(m$se_type, "CR0")
})

test_that("HC1 with FE does not warn", {
  expect_no_warning(lm_robust(y ~ z, data = dat, fixed_effects = ~bl, se_type = "HC1"))
})

test_that("classical with FE does not warn", {
  expect_no_warning(lm_robust(y ~ z, data = dat, fixed_effects = ~bl, se_type = "classical"))
})

# ---- numerical identity with estimatr ----
#
# HC0/HC1/stata/classical/CR0 match estimatr exactly via FWL: these SE types
# use only residuals (and cluster memberships for CR0), not hat values, so the
# FWL demeaned-X model gives the same result as the full [X|FE dummies] model.
#
# HC2, HC3 and CR2 need hat values from the full [X | FE dummies] design. One
# fixed-effect factor supplies HC2 and HC3 from a leverage vector instead (see
# test_fe_leverage.R); everything else expands the dummies, which costs roughly
# O(g^3) in the number of levels. That is why no *default* reaches for them.

test_that("FE HC1 coefs, SEs, df, and fitted values identical to estimatr", {
  m0 <- ref("fe_HC1")
  mz <- lm_robust(y ~ z + x, data = dat, fixed_effects = ~bl, se_type = "HC1")
  expect_equal(coef(mz),         coef(m0),         tolerance = REF_TOL)
  expect_equal(mz$std.error,     m0$std.error,     tolerance = REF_TOL)
  expect_equal(mz$df.residual,   m0$df.residual)
  expect_equal(mz$fitted.values, m0$fitted.values, tolerance = REF_TOL)
})

test_that("FE HC0 coefs and SEs identical to estimatr", {
  m0 <- ref("fe_HC0")
  mz <- lm_robust(y ~ z + x, data = dat, fixed_effects = ~bl, se_type = "HC0")
  expect_equal(coef(mz),     coef(m0),     tolerance = REF_TOL)
  expect_equal(mz$std.error, m0$std.error, tolerance = REF_TOL)
})

test_that("FE stata cluster SEs identical to estimatr", {
  m0 <- ref("fe_cl_stata")
  mz <- lm_robust(y ~ z + x, data = dat, fixed_effects = ~bl,
                  clusters = cl, se_type = "stata")
  expect_equal(coef(mz),     coef(m0),     tolerance = REF_TOL)
  expect_equal(mz$std.error, m0$std.error, tolerance = REF_TOL)
})

test_that("FE default coefs and fitted values identical to estimatr HC1", {
  m0 <- ref("fe_HC1")
  mz <- lm_robust(y ~ z + x, data = dat, fixed_effects = ~bl)
  expect_equal(coef(mz),         coef(m0),         tolerance = REF_TOL)
  expect_equal(mz$fitted.values, m0$fitted.values, tolerance = REF_TOL)
  expect_equal(mz$df.residual,   m0$df.residual)
})

test_that("two-way FE HC2 and HC3 identical to estimatr", {
  for (se in c("HC2", "HC3")) {
    m0 <- ref(paste0("fe_2way_", se))
    mz <- lm_robust(y ~ z + x, data = dat, fixed_effects = ~ bl + cl, se_type = se)
    expect_equal(coef(mz),     coef(m0),     tolerance = REF_TOL)
    expect_equal(mz$std.error, m0$std.error, tolerance = REF_TOL)
    expect_equal(mz$df,        m0$df,        tolerance = REF_TOL)
  }
})

test_that("FE clustered CR2 identical to estimatr", {
  m0 <- ref("fe_cl_CR2")
  mz <- lm_robust(y ~ z + x, data = dat, fixed_effects = ~ bl, clusters = cl,
                  se_type = "CR2")
  expect_equal(coef(mz),     coef(m0),     tolerance = REF_TOL)
  expect_equal(mz$std.error, m0$std.error, tolerance = REF_TOL)
  expect_equal(mz$df,        m0$df,        tolerance = REF_TOL)
})

test_that("iv_robust FE clustered CR2 identical to estimatr", {
  m0 <- ref("fe_iv_cl_CR2")
  mz <- iv_robust(y ~ z | iv, data = dat, fixed_effects = ~ bl, clusters = cl,
                  se_type = "CR2")
  expect_equal(coef(mz),     coef(m0),     tolerance = REF_TOL)
  expect_equal(mz$std.error, m0$std.error, tolerance = REF_TOL)
  expect_equal(mz$df,        m0$df,        tolerance = REF_TOL)
})

test_that("FE weighted HC1 coefs and SEs identical to estimatr", {
  dat_w <- ref_data_fe_weighted()
  m0 <- ref("fe_w_HC1")
  mz <- lm_robust(y ~ z + x, data = dat_w, fixed_effects = ~bl,
                  weights = w, se_type = "HC1")
  expect_equal(coef(mz),     coef(m0),     tolerance = REF_TOL)
  expect_equal(mz$std.error, m0$std.error, tolerance = REF_TOL)
})

# ---- return object ----

test_that("FE model has proj_r.squared and r.squared", {
  m <- lm_robust(y ~ z + x, data = dat, fixed_effects = ~bl)
  expect_true(!is.null(m$proj_r.squared))
  expect_true(!is.null(m$r.squared))
  expect_gte(m$r.squared, 0)
  expect_lte(m$r.squared, 1)
})

test_that("FE fes flag is TRUE", {
  m <- lm_robust(y ~ z, data = dat, fixed_effects = ~bl)
  expect_true(m$fes)
})

test_that("no FE fes flag is FALSE", {
  m <- lm_robust(y ~ z, data = dat)
  expect_false(m$fes)
})

test_that("#409: iv_robust diagnostics with fixed effects are those of the dummies", {
  set.seed(343)
  n <- 160
  di <- data.frame(z1 = rnorm(n), z2 = rnorm(n), x = rnorm(n), cl = rep(1:20, each = 8),
                   g = factor(rep(1:8, 20)), h = factor(rep(1:5, 32)), w = runif(n))
  di$d1 <- di$z1 + 0.5 * di$z2 + as.numeric(di$g) / 4 + rnorm(n)
  di$y <- di$d1 + di$x + as.numeric(di$g) / 3 + rnorm(n) + 0.4 * (di$d1 - di$z1)
  cases <- list(
    list(se_type = "classical"),
    list(se_type = "HC1"),
    list(se_type = "HC2"),
    list(clusters = quote(cl), se_type = "CR0"),
    list(clusters = quote(cl), se_type = "CR2"),
    list(clusters = quote(cl), se_type = "stata"),
    list(weights = quote(w), se_type = "HC2")
  )
  diagnostics <- c("diagnostic_first_stage_fstatistic", "diagnostic_endogeneity_test",
                   "diagnostic_overid_test")
  for (a in cases) {
    absorbed <- do.call(iv_robust, c(list(y ~ d1 + x | z1 + z2 + x, data = quote(di),
                                          fixed_effects = ~ g + h, diagnostics = TRUE), a))
    dummies <- do.call(iv_robust, c(list(y ~ d1 + x + g + h | z1 + z2 + x + g + h,
                                         data = quote(di), diagnostics = TRUE), a))
    expect_equal(absorbed[diagnostics], dummies[diagnostics], tolerance = 1e-9)
  }
})

# ---- The fixed-effects term keeps its name when rows are dropped ----

# With one fixed-effects factor, dropping any row for missingness degrades the
# model frame's one-column code matrix to a vector, and rebuilding it as a
# matrix loses the column name. Three things downstream read that name, and all
# three broke silently: `fe_factors()` handed `model.matrix(~ 0 + .)` an
# unnamed data frame and CR2 died with "'.' in formula", the absorbed effects
# came back as "1", "2", "3" instead of "g1", "g2", "g3", and `predict()`
# rejected its own newdata as containing new levels. The suite saw none of it,
# because every fixed-effects test until now used complete data.
test_that("a single FE factor keeps its term name with missing data", {
  set.seed(20260820)
  n <- 400
  d <- data.frame(
    y  = rnorm(n),
    x1 = rnorm(n),
    g  = factor(sample(6, n, TRUE)),
    cl = sample(5, n, TRUE)
  )
  d_na <- d
  d_na$y[c(1, 200, n)] <- NA

  complete_names <- names(lm_robust(y ~ x1, data = d, fixed_effects = ~ g)$fixed_effects)
  for (se in c("HC1", "HC2", "classical", "stata")) {
    m <- lm_robust(y ~ x1, data = d_na, fixed_effects = ~ g, se_type = se)
    expect_equal(names(m$fixed_effects), complete_names)
    expect_equal(names(m$felevels), "g")
  }

  # CR2 is the case that errored outright: it is the one se_type that still
  # builds the dummy matrix, so it is the only one that reads the name through
  # model.matrix().
  m_cr2 <- lm_robust(y ~ x1, data = d_na, fixed_effects = ~ g,
                     clusters = cl, se_type = "CR2")
  expect_equal(names(m_cr2$fixed_effects), complete_names)

  # Absorbed and explicit-dummy CR2 must still agree, which is what says the
  # restored path computes the right thing rather than merely returning.
  m_dum <- lm_robust(y ~ x1 + g, data = d_na, clusters = cl, se_type = "CR2")
  expect_equal(unname(m_cr2$std.error["x1"]), unname(m_dum$std.error["x1"]),
               tolerance = 1e-12)
  expect_equal(unname(m_cr2$df["x1"]), unname(m_dum$df["x1"]), tolerance = 1e-12)

  # predict() matches newdata against these names, so it fails on the fit's own
  # data when they are lost.
  m <- lm_robust(y ~ x1, data = d_na, fixed_effects = ~ g)
  rows <- c("2", "3", "4", "5")
  expect_equal(
    unname(predict(m, newdata = d_na[rows, ])),
    unname(m$fitted.values[rows]),
    tolerance = 1e-12
  )
})

# A factor can carry a declared level the data never uses. When those levels
# sit BELOW the maximum used code they leave a gap, and clean_model_data()
# renumbers around it. When they sit at the top there is no gap to find, so the
# codes run 1..max and `felevels` keeps every declared level, including the
# unused ones. `absorbed_group_effects()` then has more levels than groups, and
# the level with no rows has no representative row to evaluate at.
#
# It must come back NA, with the vector still one entry per level. The index
# that finds representative rows is built by scatter assignment over the codes,
# and an unused level keeps the 0 that vector was initialised with. Zero is a
# DROP index in R, not a missing one, so leaving it there silently shortens the
# result and `dim<-` fails with "dims [product 10] do not match the length of
# object [6]". This is the only configuration that reaches it.
test_that("a fixed-effects factor with unused trailing levels gives NA effects", {
  set.seed(7)
  n <- 600
  d <- data.frame(y = rnorm(n), x = rnorm(n))
  d$f <- factor(sample(1:6, n, TRUE), levels = 1:10)

  m <- lm_robust(y ~ x, data = d, fixed_effects = ~ f, se_type = "HC1")

  expect_equal(length(m$fixed_effects), 10L)
  expect_equal(sum(is.na(m$fixed_effects)), 4L)
  expect_equal(names(m$fixed_effects), paste0("f", c(1, 10, 2:9)))
  expect_equal(length(m$felevels[[1]]), 10L)

  # The estimates themselves must be untouched by any of this.
  m_dum <- lm_robust(y ~ x + f, data = d, se_type = "HC1")
  expect_equal(unname(m$std.error["x"]), unname(m_dum$std.error["x"]),
               tolerance = 1e-12)
  expect_equal(unname(coef(m)["x"]), unname(coef(m_dum)["x"]), tolerance = 1e-12)
  expect_equal(m$df.residual, m_dum$df.residual)

  # A gap BELOW the maximum is renumbered instead, so no level is left empty.
  d$h <- factor(sample(c(1:4, 9, 10), n, TRUE), levels = 1:10)
  mh <- lm_robust(y ~ x, data = d, fixed_effects = ~ h, se_type = "HC1")
  expect_equal(length(mh$fixed_effects), 6L)
  expect_false(anyNA(mh$fixed_effects))
})


# ---- se_type validation runs before the fixed-effects branches ----

test_that("`fixed_effects` does not put an se_type back on the menu", {
  # check_se_type() used to test the fixed-effects cases first and return
  # before the cluster/no-cluster menu, so `fixed_effects` widened the menu:
  # HC2 with `clusters` was accepted and the clusters were then silently
  # ignored, and CR2 with no `clusters` reached the C++ with a NULL cluster
  # vector. 1.0.6 errored on both. The message must not depend on whether
  # `fixed_effects` was passed.
  set.seed(1); n <- 200
  d <- data.frame(y = rnorm(n), x = rnorm(n),
                  bl = sample(10, n, TRUE), cl = sample(20, n, TRUE))

  for (se in c("HC0", "HC1", "HC2", "HC3", "classical")) {
    expect_error(
      lm_robust(y ~ x, fixed_effects = ~ bl, clusters = cl, data = d, se_type = se),
      "when `clusters` are specified", info = se
    )
  }
  for (se in c("CR0", "CR2")) {
    expect_error(
      lm_robust(y ~ x, fixed_effects = ~ bl, data = d, se_type = se),
      "reserved for a case with clusters", info = se
    )
  }
  expect_error(
    iv_robust(y ~ x | bl, fixed_effects = ~ cl, data = d, se_type = "CR2"),
    "reserved for a case with clusters"
  )

  # every combination that was always legal still is, and the defaults hold
  expect_silent(lm_robust(y ~ x, fixed_effects = ~ bl, data = d, se_type = "HC2"))
  expect_equal(lm_robust(y ~ x, fixed_effects = ~ bl, data = d)$se_type, "HC2")
  cr <- suppressWarnings(
    lm_robust(y ~ x, fixed_effects = ~ bl, clusters = cl, data = d, se_type = "CR2")
  )
  expect_equal(cr$se_type, "CR2")
  expect_equal(
    suppressWarnings(lm_robust(y ~ x, fixed_effects = ~ bl, clusters = cl, data = d))$se_type,
    "CR0"
  )
})


test_that("B3: multi-way demeaning that runs out of sweeps says so", {
  # Alternating projections are exact in one sweep for a single factor and
  # converge geometrically for several, at a rate set by how well connected the
  # factors are. The cap was silent, so a weakly connected design returned
  # coefficients that were wrong rather than approximate, with no signal.
  set.seed(11); n <- 3000
  worker <- sample(300, n, TRUE)
  d <- data.frame(
    worker = worker,
    firm = pmin(((worker - 1) %/% 10) + 1 + sample(0:1, n, TRUE), 30),
    x = rnorm(n)
  )
  d$y <- 1.45 * d$x + rnorm(n) + d$worker * 0.01 + d$firm * 0.02

  expect_warning(
    lm_robust(y ~ x, fixed_effects = ~ worker + firm, data = d),
    "did not converge"
  )
  a <- suppressWarnings(lm_robust(y ~ x, fixed_effects = ~ worker + firm, data = d))
  b <- lm(y ~ x + factor(worker) + factor(firm), data = d)
  # it really has not converged: the answer differs from the exact fit
  expect_gt(abs(coef(a)[["x"]] - coef(b)[["x"]]), 1e-8)

  # a single factor converges in one sweep and must stay silent
  expect_silent(lm_robust(y ~ x, fixed_effects = ~ worker, data = d))
})

# ---- how the fixed_effects argument is read (estimatr #303, #304, #348) ----

issue_data <- function() {
  set.seed(42)
  n <- 200
  data.frame(y = rnorm(n), x = rnorm(n), z = rbinom(n, 1, 0.5),
             block = rep(1:20, each = 10))
}

test_that("#348: a formula() object passed to fixed_effects works", {
  d <- issue_data()
  fe_form <- formula(~ block)
  expect_equal(coef(lm_robust(y ~ z, data = d, fixed_effects = fe_form)),
               coef(lm_robust(y ~ z, data = d, fixed_effects = ~ block)),
               tolerance = 1e-12)
})

test_that("#303 and A5: a fit with nothing but fixed effects is a fit", {
  d <- issue_data()
  m <- lm_robust(y ~ 1, data = d, fixed_effects = ~ block)
  expect_s3_class(m, "lm_robust")
  expect_equal(length(m$coefficients), 0L)
  expect_equal(m$df.residual, nrow(d) - 20L)
  expect_equal(m$r.squared, summary(lm(y ~ factor(block), data = d))$r.squared,
               tolerance = 1e-10)
  expect_equal(length(m$fitted.values), nrow(d))
  # every method reads it without erroring, which is what the class buys
  expect_output(print(m))
  expect_s3_class(tidy(m), "data.frame")
  expect_equal(nrow(glance(m)), 1L)
  expect_equal(nobs(m), nrow(d))
  expect_equal(length(predict(m, newdata = d)), nrow(d))

  # iv_robust cannot answer this and says which function can, rather than
  # dying on "length of 'dimnames' [2] not equal to array extent" as 1.0.6 did
  expect_error(iv_robust(y ~ 1 | 1, fixed_effects = ~ block, data = d),
               "nothing to instrument")
})

test_that("#304: a bare grouping vector warns but still works", {
  # #304 asked for the formula to be enforced. A warning naming the argument
  # and the expected form does that without breaking code written against
  # 1.x, which accepted the bare vector; `RCT` on CRAN passes one.
  d <- issue_data()
  expect_warning(fit <- lm_robust(y ~ x, data = d, fixed_effects = block),
                 "deprecated")
  expect_equal(fit$std.error,
               lm_robust(y ~ x, data = d, fixed_effects = ~ block)$std.error)
  expect_equal(names(fit$felevels), "block")
  # Anything that is neither a formula nor a grouping vector is still an error.
  expect_error(lm_robust(y ~ x, data = d, fixed_effects = list(1, 2)),
               "must be a one-sided formula")
})

test_that("C13: a fixed effect with one level contributes an intercept, not contrasts", {
  # fe_dummy_matrix() is built only for CR2, which is the one estimator that
  # has to materialise the dummies, and it has a branch for a factor with a
  # single level: model.matrix() would return a zero-column matrix for it.
  # Neither the all-single-level case nor the mixed one had been run.
  set.seed(343)
  n <- 200
  d <- data.frame(x = rnorm(n), cl = rep(1:20, 10), fe = rep(1:10, 20))
  d$one <- 1L
  d$y <- d$x + rnorm(n)

  # On its own the single-level factor is the intercept, so the fit is the
  # plain clustered one.
  solo <- lm_robust(y ~ x, fixed_effects = ~ one, clusters = cl, data = d,
                    se_type = "CR2")
  plain <- lm_robust(y ~ x, clusters = cl, data = d, se_type = "CR2")
  # `plain` reports the intercept the absorbed fit does not, so the comparison
  # is on the slope the two share.
  expect_equal(coef(solo)[["x"]], coef(plain)[["x"]])
  expect_equal(solo$std.error[["x"]], plain$std.error[["x"]])

  # Alongside a real factor its span is already inside that factor's, so it is
  # dropped and the answer is the one the real factor gives alone.
  both <- lm_robust(y ~ x, fixed_effects = ~ one + fe, clusters = cl, data = d,
                    se_type = "CR2")
  just_fe <- lm_robust(y ~ x, fixed_effects = ~ fe, clusters = cl, data = d,
                       se_type = "CR2")
  expect_equal(coef(both)[["x"]], coef(just_fe)[["x"]])
  expect_equal(unname(both$std.error), unname(just_fe$std.error))
})

# ---- the row names the fixed-effects paths re-attach ----

test_that("every input shape gives the fixed-effects fits row names to re-attach", {
  # The model frame's row names are carried once, in model_data[["obs_names"]],
  # and the fixed-effects paths rebuild fitted.values after lm_return() has
  # already attached them, so they re-attach through attach_obs_names(). It
  # guards against a NULL obs_names and the guard has never been taken:
  # obs_names is rownames(model.matrix(...)), which the model frame supplies on
  # every route into the package. Assert the property rather than leave it to
  # the guard, because if it ever stopped holding the fitted values would lose
  # their names silently and no error would be raised.
  set.seed(343)
  n <- 40
  make <- function() data.frame(y = rnorm(n), x = rnorm(n), g = rep(1:8, each = 5))

  shapes <- list(
    default_row_names = make(),
    character_row_names = { z <- make(); rownames(z) <- paste0("obs", seq_len(n)); z },
    subset_row_names = { z <- make(); z[z$x > -Inf, ][-(1:3), ] }
  )
  for (nm in names(shapes)) {
    z <- shapes[[nm]]
    fit <- lm_robust(y ~ x, data = z, fixed_effects = ~ g)
    expect_equal(names(fit$fitted.values), rownames(z), label = paste(nm, "fitted names"))
    iv <- iv_robust(y ~ x | x, data = z, fixed_effects = ~ g)
    expect_equal(names(iv$fitted.values), rownames(z), label = paste(nm, "IV fitted names"))
  }

  # Variables taken from the calling environment rather than a data frame, and
  # a matrix column as the outcome: the two shapes with no row names of their
  # own. The model frame still numbers the rows, so the names are still there.
  y <- rnorm(n); x <- rnorm(n); g <- rep(1:8, each = 5)
  expect_equal(names(lm_robust(y ~ x, fixed_effects = ~ g)$fitted.values),
               as.character(seq_len(n)))
  m <- cbind(y = y, x = x)
  expect_equal(names(lm_robust(m[, "y"] ~ m[, "x"], fixed_effects = ~ g)$fitted.values),
               as.character(seq_len(n)))
})

# By Frisch-Waugh-Lovell the absorbed design's bread is the coefficients' block
# of the dummy fit's, and so is every sandwich built from it. bread() on a
# fixed-effects fit had been refused, and a version built on model.matrix(),
# the undemeaned design, ignored the fixed effects altogether (#422).
test_that("#422: sandwich methods on a fixed-effects fit are the dummy fit's block", {
  skip_if_not_installed("sandwich")
  # Earlier test files load clubSandwich, whose bread() replaces estimatr's for
  # the rest of the session. Its 0.7.0 bread on a weighted fixed-effects fit is
  # not lm's block (about 4 percent off here). These are estimatr's methods
  # under test.
  with_estimatr_bread <- function(code) {
    classes <- c("lm_robust", "iv_robust")
    table <- asNamespace("sandwich")[[".__S3MethodsTable__."]]
    old <- mget(paste0("bread.", classes), envir = table)
    on.exit(for (i in seq_along(classes)) {
      registerS3method("bread", classes[i], old[[i]], envir = asNamespace("sandwich"))
    })
    for (cls in classes) {
      registerS3method("bread", cls, get(paste0("bread.", cls), envir = asNamespace("estimatr")),
                       envir = asNamespace("sandwich"))
    }
    force(code)
  }
  set.seed(343)
  n <- 300
  d <- data.frame(
    g = factor(sample(1:30, n, TRUE)), h = factor(sample(1:6, n, TRUE)),
    x1 = rnorm(n), x2 = rnorm(n), w = runif(n)
  )
  d$w[1:4] <- 0
  d$z <- d$x2 + rnorm(n)
  d$x1 <- d$x1 + as.numeric(d$g) / 5
  d$y <- as.numeric(d$g) / 10 + d$x1 + rnorm(n)

  expect_block <- function(full, fe) {
    b <- names(coef(fe))
    expect_equal(sandwich::bread(full)[b, b], sandwich::bread(fe))
    expect_equal(sandwich::sandwich(full)[b, b], sandwich::sandwich(fe))
    for (type in c("HC0", "HC2", "HC3")) {
      expect_equal(sandwich::vcovHC(full, type = type)[b, b],
                   sandwich::vcovHC(fe, type = type))
    }
    expect_equal(unname(hatvalues(full)), unname(hatvalues(fe)))
  }

  with_estimatr_bread({
  expect_block(lm(y ~ 0 + g + x1 + x2, d), lm_robust(y ~ x1 + x2, d, fixed_effects = ~g))
  expect_block(lm(y ~ g + h + x1 + x2, d), lm_robust(y ~ x1 + x2, d, fixed_effects = ~g + h))
  expect_block(
    lm_robust(y ~ 0 + g + x1 + x2, d, weights = w),
    lm_robust(y ~ x1 + x2, d, fixed_effects = ~g, weights = w)
  )
  expect_block(
    iv_robust(y ~ 0 + g + x1 + x2 | g + z + x2, d),
    iv_robust(y ~ x1 + x2 | z + x2, d, fixed_effects = ~g)
  )
  expect_block(
    iv_robust(y ~ 0 + g + x1 + x2 | g + z + x2, d, weights = w),
    iv_robust(y ~ x1 + x2 | z + x2, d, fixed_effects = ~g, weights = w)
  )

  # vcovHC(type = "HC2") is the fit's own HC2 variance
  fe <- lm_robust(y ~ x1 + x2, d, fixed_effects = ~g + h, se_type = "HC2")
  expect_equal(sandwich::vcovHC(fe, type = "HC2"), vcov(fe))
  })
})

test_that("a one-column fixed effects matrix keeps its shape when rows are dropped (#430)", {
  d <- datasets::ChickWeight
  d$Chick[3:8] <- NA_integer_
  dropped <- suppressWarnings(
    lm_robust(weight ~ Time:Diet, data = d, fixed_effects = ~Chick)
  )
  complete <- lm_robust(
    weight ~ Time:Diet, data = d, subset = !is.na(Chick), fixed_effects = ~Chick
  )
  # estimatr's method by name: clubSandwich, loaded by another test file,
  # registers its own model.frame() for lm_robust.
  fe_dropped <- estimatr:::model.frame.lm_robust(dropped)[["(fixed_effects)"]]
  fe_complete <- estimatr:::model.frame.lm_robust(complete)[["(fixed_effects)"]]
  expect_equal(dim(fe_dropped), c(nrow(d) - 6L, 1L))
  expect_identical(dimnames(fe_dropped), dimnames(fe_complete))
  expect_equal(unname(fe_dropped), unname(fe_complete))

  d$x <- d$Time
  d$x[1:2] <- NA
  scaled <- estimatr:::model.frame.lm_robust(lm_robust(weight ~ scale(x), data = d))
  expect_equal(dim(scaled[["scale(x)"]]), c(nrow(d) - 2L, 1L))
})

test_that("a fixed-effects formula held in a variable is the one the methods use", {
  # terms(), hatvalues(), and model.frame() re-evaluated the call's
  # `fixed_effects` expression outside the caller, so a formula held in a local
  # variable was "not found", and a same-named object in the workspace was
  # used in its place without a word. The fit now stores the formula it used.
  set.seed(343)
  d <- data.frame(y = rnorm(30), x = rnorm(30), g = rep(letters[1:3], 10))
  direct <- lm_robust(y ~ x, data = d, fixed_effects = ~ g)
  fit_in <- function(d) {
    fe <- ~ g
    lm_robust(y ~ x, data = d, fixed_effects = fe)
  }
  fe <- ~ x
  held <- fit_in(d)
  expect_identical(attr(terms(held), "term.labels"), attr(terms(direct), "term.labels"))
  expect_equal(hatvalues(held), hatvalues(direct))
  expect_equal(
    estimatr:::model.frame.lm_robust(held)[["g"]],
    estimatr:::model.frame.lm_robust(direct)[["g"]]
  )
})

test_that("a regressor the fixed effects absorb is dropped in any factor order (#434)", {
  # Ryan Briggs's example from #434, seed and all, so the numbers there can be
  # checked against this test. `x` is constant within levels of `b`, so it is
  # absorbed by `fixed_effects = ~ a + b` in either order. Sweeping `a` first
  # used to leave it as ~1e-9 residue that the rank test kept as a predictor,
  # and the CR2 degrees of freedom for `z` fell from 15.2 to 0.17.
  set.seed(11)
  n <- 240
  d <- data.frame(
    y = rnorm(n),
    a = factor(sample(1:10, n, replace = TRUE)),
    b = factor(sample(1:10, n, replace = TRUE)),
    g = sample(1:20, n, replace = TRUE),
    z = rnorm(n)
  )
  d$x <- as.numeric(as.integer(d$b) > 5)
  d$y <- d$y + 0.15 * d$z
  d$w <- runif(n, 0.5, 2)

  fit <- function(formula, fe, weights = NULL) {
    d$wt <- weights
    suppressMessages(lm_robust(
      formula, data = d, clusters = g, fixed_effects = fe, se_type = "CR2",
      weights = if (is.null(weights)) NULL else wt
    ))
  }

  for (weights in list(NULL, d$w)) {
    reference <- fit(y ~ z, ~ a + b, weights)
    for (formula in c(y ~ x + z, y ~ z + x)) {
      for (fe in c(~ a + b, ~ b + a)) {
        m <- fit(formula, fe, weights)
        expect_true(is.na(coef(m)[["x"]]))
        expect_equal(m$std.error[["z"]], reference$std.error[["z"]])
        expect_equal(m$df[["z"]], reference$df[["z"]])
      }
    }
  }
})

test_that("an absorbed regressor costs no residual degree of freedom (#434)", {
  # The same residue under HC2 without clusters left the residual df one short
  # and moved the standard error, so the bug was never specific to CR2. The
  # regressor here takes arbitrary values, not 0 and 1.
  set.seed(343)
  n <- 300
  d <- data.frame(
    y = rnorm(n),
    a = factor(sample(1:12, n, replace = TRUE)),
    b = factor(sample(1:9, n, replace = TRUE)),
    z = rnorm(n),
    w = runif(n, 0.3, 3)
  )
  d$x <- rnorm(9)[d$b]

  reference <- lm_robust(y ~ z, data = d, fixed_effects = ~ a + b, weights = w)
  m <- suppressMessages(
    lm_robust(y ~ z + x, data = d, fixed_effects = ~ a + b, weights = w)
  )
  expect_true(is.na(coef(m)[["x"]]))
  expect_equal(m$df[["z"]], reference$df[["z"]])
  expect_equal(m$std.error[["z"]], reference$std.error[["z"]])
})

test_that("an instrument the fixed effects absorb identifies nothing (#434)", {
  # An absorbed instrument used to survive demeaning as rounding residue, and
  # with no other instrument iv_robust() returned an estimate identified by
  # that residue alone. With a second, real instrument the residue was nearly
  # harmless, and the fit must match the one that leaves it out.
  set.seed(343)
  n <- 300
  d <- data.frame(
    a = factor(sample(1:12, n, replace = TRUE)),
    b = factor(sample(1:9, n, replace = TRUE)),
    g = sample(1:25, n, replace = TRUE),
    z = rnorm(n)
  )
  d$zb <- rnorm(9)[d$b] + 0.1
  d$e <- d$z + rnorm(n)
  d$y <- rnorm(n) + 0.2 * d$e

  m <- suppressMessages(suppressWarnings(
    iv_robust(y ~ e | zb, data = d, fixed_effects = ~ a + b, clusters = g, se_type = "CR2",
              unidentified = "drop")
  ))
  expect_true(is.na(coef(m)[["e"]]))

  reference <- iv_robust(
    y ~ e | z, data = d, fixed_effects = ~ a + b, clusters = g, se_type = "CR2"
  )
  m <- suppressMessages(suppressWarnings(
    iv_robust(y ~ e | z + zb, data = d, fixed_effects = ~ a + b, clusters = g, se_type = "CR2")
  ))
  expect_equal(coef(m)[["e"]], reference$coefficients[["e"]])
  expect_equal(m$std.error[["e"]], reference$std.error[["e"]])
})

test_that("a regressor absorbed jointly by three or four factors is dropped in any order (#434)", {
  # `x` is a sum of level effects of every factor, so no single factor absorbs
  # it and only the full set does. Every factor order must drop it and leave
  # the fit for `z` as it is without `x`.
  set.seed(343)
  n <- 400
  for (k in 3:4) {
    fe_names <- paste0("f", seq_len(k))
    d <- as.data.frame(lapply(
      stats::setNames(fe_names, fe_names),
      function(f) factor(sample(1:8, n, replace = TRUE))
    ))
    d$g <- sample(1:30, n, replace = TRUE)
    d$z <- rnorm(n)
    d$y <- rnorm(n) + 0.2 * d$z
    d$x <- Reduce(`+`, lapply(fe_names, function(f) rnorm(8)[d[[f]]]))

    fe_formula <- function(order) stats::reformulate(order)
    reference <- lm_robust(
      y ~ z, data = d, fixed_effects = fe_formula(fe_names), clusters = g, se_type = "CR2"
    )
    orders <- list(fe_names, rev(fe_names), c(fe_names[-1], fe_names[1]))
    for (order in orders) {
      m <- suppressMessages(lm_robust(
        y ~ z + x, data = d, fixed_effects = fe_formula(order), clusters = g, se_type = "CR2"
      ))
      expect_true(is.na(coef(m)[["x"]]))
      expect_equal(m$std.error[["z"]], reference$std.error[["z"]])
      expect_equal(m$df[["z"]], reference$df[["z"]])
    }
  }
})
