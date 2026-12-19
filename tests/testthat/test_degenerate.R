library(estimatr)

# Designs at the edge of what can be estimated, and what each estimator must
# do there.
#
# Three answers are acceptable at a degenerate design, in order of preference:
# the answer lm() or the reduced model gives, an error that says what is wrong,
# or an answer with a warning that says why it cannot be trusted. What is not
# acceptable is a clean-looking fit, and every refusal below exists because
# 1.0.6 or an earlier 2.0 returned one.
#
# Rank deficiency in lm_robust's own design, at multiplicity one and two and
# across the approach to singularity, and leverage at or near 1 (#395), are the
# last sections. Small and singleton blocks are in test_blocked_variance.R;
# singleton fixed-effect groups are in test_fe_leverage.R.
#
# A rank-deficient fit and its reduced model run the same arithmetic on the
# same columns, so they agree to rounding: every comparison below holds at
# 1e-15, and DEG_TOL leaves the cross-platform room the other files leave.
DEG_TOL <- 1e-10

deg_data <- function() {
  set.seed(3)
  n <- 80
  d <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    z = rep(0:1, 40),
    cl = rep(1:16, 5),
    g = factor(rep(1:8, each = 10)),
    w = runif(n, 0.5, 2),
    inst = rnorm(n)
  )
  d$en <- d$inst + rnorm(n)
  d$y <- 1 + d$x1 + d$en + rnorm(n)
  d$dup <- d$x1
  d$dup2 <- 2 * d$x1
  d$dup3 <- d$x2 - d$x1
  d$inst_copy <- d$inst
  d$const <- 5
  d$g_level <- as.numeric(d$g) / 3
  d
}

d <- deg_data()
n <- nrow(d)

# The rank-deficient fit against the reduced fit, over the whole return surface.
#
# This compared coefficients, standard errors and degrees of freedom, and
# nothing else, which is how b96ab8b shipped in 2.0.0: summary()$fstatistic
# came back NA whenever the dropped column was not the last one, under every
# robust se_type and in lm_robust(), lm_lin() and iv_robust() alike, and no
# call site here was looking at a model-level field. test_return_surface.R
# reads every field but its data is full rank, so the defect sat in the cell
# where the two suites cross. The walk below closes it for every existing call
# site at once, and for any estimator added later.
#
# `k` counts the columns asked for where `rank` counts the ones kept, so it
# differs from the reduced fit by construction; the rest are inputs, or carry
# environments.
REDUCES_SKIP <- c("call", "terms", "formula", "terms_regressors", "outcome",
                  "weights", "model", "k")

expect_reduces_to <- function(full, reduced, label) {
  kept <- names(reduced$coefficients)
  expect_true(all(is.na(full$coefficients[setdiff(names(full$coefficients), kept)])),
              label = paste(label, "dropped terms are NA"))
  expect_equal(full$coefficients[kept], reduced$coefficients, tolerance = DEG_TOL,
               label = paste(label, "coefficients"))
  expect_equal(full$std.error[kept], reduced$std.error, tolerance = DEG_TOL,
               label = paste(label, "standard errors"))
  expect_equal(full$df[kept], reduced$df, tolerance = DEG_TOL, label = paste(label, "df"))

  # Everything else the fit returns. A field is coefficient-indexed if it is as
  # long as the full coefficient vector, in which case it is subset to the kept
  # terms; otherwise it has to match outright.
  at <- match(kept, full$term)
  n_checked <- 0L
  for (f in setdiff(names(reduced), REDUCES_SKIP)) {
    a <- full[[f]]
    b <- reduced[[f]]
    if (is.null(a) || is.null(b)) next
    if (!is.numeric(a) && !is.character(a) && !is.logical(a)) next
    lab <- paste(label, f)
    if (is.matrix(a) || is.matrix(b)) {
      if (!identical(dim(a), dim(b))) next
      expect_equal(unname(a), unname(b), tolerance = DEG_TOL, label = lab)
    } else if (length(a) == length(full$coefficients) && length(b) == length(kept)) {
      expect_equal(unname(a[at]), unname(b), tolerance = DEG_TOL, label = lab)
    } else if (length(a) == length(b)) {
      expect_equal(unname(a), unname(b), tolerance = DEG_TOL, label = lab)
    } else {
      next
    }
    n_checked <- n_checked + 1L
  }
  # A walk that silently compared nothing would be a green empty test.
  expect_gt(n_checked, 0)

  sf <- summary(full)
  sr <- summary(reduced)
  expect_false(anyNA(sf$fstatistic), label = paste(label, "F statistic is not NA"))
  expect_equal(unname(sf$fstatistic), unname(sr$fstatistic), tolerance = DEG_TOL,
               label = paste(label, "F statistic"))
}

# ---- collinearity outside lm_robust's own design ----

test_that("iv_robust with a collinear exogenous regressor is the fit without it", {
  for (st in c("HC2", "classical", "CR2")) {
    cluster_ids <- if (st == "CR2") d$cl else NULL
    expect_message(
      full <- iv_robust(y ~ en + x1 + dup | inst + x1 + dup, data = d, se_type = st,
                        clusters = cluster_ids),
      "collinear"
    )
    reduced <- iv_robust(y ~ en + x1 | inst + x1, data = d, se_type = st,
                         clusters = cluster_ids)
    expect_reduces_to(full, reduced, st)
  }
})

test_that("a weighted IV drops the column in every one of its design matrices", {
  # drop_collinear() keeps four matrices in step on a weighted second stage:
  # the weighted and unweighted second-stage regressors, and the weighted and
  # unweighted copies of the original regressors the fitted values are built
  # from. The unweighted original is the only one no test had ever made it
  # subset, because every collinear IV case here was unweighted and every
  # weighted IV case was full rank. The combination is ordinary input.
  for (st in c("HC2", "classical", "CR2")) {
    cluster_ids <- if (st == "CR2") d$cl else NULL
    expect_message(
      full <- iv_robust(y ~ en + x1 + dup | inst + x1 + dup, data = d, se_type = st,
                        clusters = cluster_ids, weights = w),
      "collinear"
    )
    reduced <- iv_robust(y ~ en + x1 | inst + x1, data = d, se_type = st,
                         clusters = cluster_ids, weights = w)
    expect_reduces_to(full, reduced, paste("weighted", st))
  }
})

test_that("a rank-deficient IV builds its fitted values from the original regressors", {
  # Second-stage fitted values use the ORIGINAL regressor matrix, not the
  # projected one, which is why the residuals are the IV residuals rather than
  # the second-stage OLS residuals. That matrix is passed as iv_stage[[2]] and
  # is the same width as X, so drop_collinear() subsets both to the same
  # columns and the later `x_rank < ncol(X_fit)` subset in lm_robust_fit() can
  # never fire. What keeps it dead is the width agreement, and the width
  # agreement is only visible here: if the matrix ever became the instruments,
  # as its name `X_first_stage` suggests, the two would diverge and these
  # fitted values would silently become the wrong ones.
  for (weighted in c(FALSE, TRUE)) {
    wts <- if (weighted) d$w else NULL
    full <- suppressMessages(
      iv_robust(y ~ en + x1 + dup | inst + x1 + dup, data = d, weights = wts)
    )
    kept <- !is.na(full$coefficients)
    X_orig <- cbind(`(Intercept)` = 1, en = d$en, x1 = d$x1, dup = d$dup)[, kept, drop = FALSE]
    expect_equal(unname(full$fitted.values),
                 unname(drop(X_orig %*% full$coefficients[kept])),
                 tolerance = DEG_TOL,
                 label = paste("fitted values, weighted =", weighted))
    expect_equal(unname(full$residuals), unname(d$y - full$fitted.values),
                 tolerance = DEG_TOL,
                 label = paste("residuals, weighted =", weighted))
  }
})

test_that("a redundant instrument changes nothing, diagnostics included", {
  copied <- iv_robust(y ~ en + x1 | inst + inst_copy + x1, data = d, diagnostics = TRUE)
  single <- iv_robust(y ~ en + x1 | inst + x1, data = d, diagnostics = TRUE)
  expect_reduces_to(copied, single, "copied instrument")
  expect_equal(copied$diagnostic_first_stage_fstatistic,
               single$diagnostic_first_stage_fstatistic, tolerance = DEG_TOL)
  expect_equal(copied$diagnostic_endogeneity_test,
               single$diagnostic_endogeneity_test, tolerance = DEG_TOL)
  # Just identified once the copy is set aside, so there is nothing to test.
  expect_true(is.na(copied$diagnostic_overid_test[["value"]]))
})

test_that("lm_lin with a duplicated or constant covariate is lm_lin without it", {
  reduced <- lm_lin(y ~ z, covariates = ~ x1, data = d)
  expect_message(
    duplicated <- lm_lin(y ~ z, covariates = ~ x1 + dup, data = d),
    "dup_c, z:dup_c"
  )
  expect_reduces_to(duplicated, reduced, "duplicated covariate")
  expect_message(
    constant <- lm_lin(y ~ z, covariates = ~ x1 + const, data = d),
    "const_c, z:const_c"
  )
  expect_reduces_to(constant, reduced, "constant covariate")
})

test_that("a regressor the fixed effects absorb is NA, and the rest are unchanged", {
  cases <- list(
    HC2 = list(se_type = "HC2", clusters = NULL),
    CR2 = list(se_type = "CR2", clusters = d$cl)
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    expect_message(
      full <- lm_robust(y ~ x1 + g_level, data = d, fixed_effects = ~ g,
                        se_type = cs$se_type, clusters = cs$clusters),
      "g_level"
    )
    reduced <- lm_robust(y ~ x1, data = d, fixed_effects = ~ g,
                         se_type = cs$se_type, clusters = cs$clusters)
    expect_reduces_to(full, reduced, nm)
  }
  # The same NA the dummy expansion gives, with the dummies ahead of the
  # regressor as absorption effectively places them; written the other way
  # round, lm() drops a dummy instead.
  expect_true(is.na(coef(lm(y ~ x1 + g + g_level, data = d))[["g_level"]]))
})

test_that("weighted, clustered designs short of full rank by two are the reduced fit", {
  for (st in c("CR2", "stata", "CR0")) {
    expect_message(
      full <- lm_robust(y ~ x1 + x2 + dup2 + dup3, data = d, weights = w,
                        clusters = cl, se_type = st),
      "dup2, dup3"
    )
    reduced <- lm_robust(y ~ x1 + x2, data = d, weights = w, clusters = cl, se_type = st)
    expect_reduces_to(full, reduced, st)
  }
})

# ---- no estimate exists ----

# An exactly flat first stage: `X` is balanced on `Z` within every level of
# `W`, so the instrument adds nothing and `X`'s fitted values lie in the span
# of the intercept and `W`. This is the DesignLibrary `binary_iv` draw, where a
# binary instrument and a binary regressor give an exactly balanced 2x2 table
# on about 1% of draws at N = 100.
flat_iv_data <- function(n = 80) {
  set.seed(343)
  b <- data.frame(
    W = rep(c(0, 1), each = n / 2),
    Z = rep(rep(c(0, 1), each = n / 4), 2),
    X = rep(rep(c(0, 1), each = n / 8), 4)
  )
  b$Y <- rnorm(n) + 0.5 * b$W
  b
}

test_that("an underidentified regressor is NA and the rest of the fit stands", {
  # Until 2.0.1 each of these was an error. 1.0.6 was worse than either: it
  # warned, let lm_solver's pivot choose, and the pivot took the intercept, so
  # the endogenous regressor came back carrying the intercept's value under its
  # own name. That is the number a reader takes for the LATE, so which column
  # is dropped is an answer here and not a naming question.
  #
  # Too few instruments by count. `hp` keeps a just-identified estimate and
  # `cyl` goes, as stats::lm() drops the later column.
  expect_warning(
    full <- iv_robust(mpg ~ hp + cyl | am, data = mtcars),
    "not identified by the instruments: cyl"
  )
  expect_reduces_to(full, iv_robust(mpg ~ hp | am, data = mtcars), "too few instruments")

  # Enough instruments by count, but one is a copy of the exogenous regressor,
  # so the endogenous regressor has none. The endogenous `en` sits ahead of the
  # exogenous `x1` in the formula, so column order alone would drop the wrong
  # one; the exogenous columns are moved to the front before the drop set is
  # chosen.
  for (cs in list(list(se_type = "HC2", clusters = NULL),
                  list(se_type = "CR2", clusters = d$cl))) {
    expect_warning(
      full <- iv_robust(y ~ en + x1 | x1 + dup, data = d,
                        clusters = cs$clusters, se_type = cs$se_type),
      "not identified by the instruments: en"
    )
    reduced <- lm_robust(y ~ x1, data = d, clusters = cs$clusters,
                         se_type = cs$se_type)
    expect_reduces_to(full, reduced, paste("copied instrument", cs$se_type))
  }

  # A first stage that is flat rather than short of instruments by count.
  b <- flat_iv_data()
  expect_warning(full <- iv_robust(Y ~ X | Z, data = b), "not identified by the instruments: X")
  expect_reduces_to(full, lm_robust(Y ~ 1, data = b), "flat first stage")

  expect_warning(full <- iv_robust(Y ~ X + W | Z + W, data = b), "not identified by the instruments: X")
  expect_reduces_to(full, lm_robust(Y ~ W, data = b), "flat first stage, exogenous W")
})

test_that("ivreg agrees where it drops the unidentified regressor", {
  skip_if_not_installed("ivreg")
  expect_warning(full <- iv_robust(mpg ~ hp + cyl | am, data = mtcars),
                 "not identified by the instruments: cyl")
  ref <- suppressWarnings(ivreg::ivreg(mpg ~ hp + cyl | am, data = mtcars))
  expect_equal(coef(full), coef(ref), tolerance = DEG_TOL)

  b <- flat_iv_data()
  expect_warning(full <- iv_robust(Y ~ X + W | Z + W, data = b), "not identified by the instruments: X")
  expect_equal(coef(full), coef(ivreg::ivreg(Y ~ X + W | Z + W, data = b)),
               tolerance = DEG_TOL)

  # Where ivreg drops by column position it keeps the unidentified regressor
  # instead, and this is the one case the two deliberately disagree. `en`'s
  # fitted values lie in the span of the intercept and `x1` to 6e-16, so ivreg's
  # `en` coefficient is that combination wearing `en`'s name, and its residuals
  # are formed from `en` rather than from what was fitted.
  expect_warning(ref <- ivreg::ivreg(y ~ en + x1 | x1 + dup, data = d),
                 "instrumental variables are collinear")
  expect_true(is.na(coef(ref)[["x1"]]))
  expect_false(is.na(coef(ref)[["en"]]))
  expect_warning(full <- iv_robust(y ~ en + x1 | x1 + dup, data = d),
                 "not identified by the instruments: en")
  expect_true(is.na(coef(full)[["en"]]))
  expect_equal(coef(full)[["x1"]], coef(lm_robust(y ~ x1, data = d))[["x1"]],
               tolerance = DEG_TOL)
})

test_that("the F statistic survives a dropped column that is not the last one", {
  # `coefficients` carries an NA where a column went, while the F statistic's
  # indices and its variance matrix both count positions in the kept set. Where
  # the dropped column was not last the two disagreed, the statistic read the
  # NA, and every robust se_type reported F as NA where lm() and the classical
  # branch returned it. Which of `x1` and `dup2` the pivot takes does not
  # matter: either way the fit spans the reduced model's columns, so it is the
  # reduced model's F statistic.
  for (st in c("HC2", "HC1", "HC3", "stata", "classical")) {
    reduced <- lm_robust(y ~ x1 + x2, data = d, se_type = st)
    for (form in list(y ~ x1 + dup2 + x2, y ~ x1 + x2 + dup2)) {
      expect_message(full <- lm_robust(form, data = d, se_type = st),
                     "collinear with other regressors")
      expect_equal(summary(full)$fstatistic, summary(reduced)$fstatistic,
                   tolerance = DEG_TOL,
                   label = paste(st, deparse(form), "F statistic"))
    }
  }
})

test_that("a fit with no observations left is refused", {
  no_outcome <- d
  no_outcome$y <- NA
  expect_error(lm_robust(y ~ x1, data = no_outcome), "No observations are left")
  expect_error(lm_robust(y ~ x1, data = d, subset = x1 > 100), "No observations are left")
  expect_error(iv_robust(y ~ en | inst, data = no_outcome), "No observations are left")
  expect_error(lm_lin(y ~ z, covariates = ~ x1, data = no_outcome), "No observations are left")
  expect_error(difference_in_means(y ~ z, data = no_outcome), "No observations are left")
  expect_error(difference_in_means(y ~ z, data = d, blocks = g, subset = x1 > 100),
               "No observations are left")
})

test_that("Horvitz-Thompson refuses a unit observed where its probability was 0", {
  # The inverse-probability weight is infinite, and the estimate came back as
  # NaN or Inf with no message.
  expect_error(horvitz_thompson(y ~ z, data = d, condition_prs = c("0" = 0, "1" = 1)),
               "probability 0 of condition 0 to 40 unit\\(s\\) observed in it")
  expect_error(horvitz_thompson(y ~ z, data = d, condition_prs = c("0" = 1, "1" = 0)),
               "probability 0 of condition 1 to 40 unit\\(s\\) observed in it")
  # Per-unit probabilities: one treated unit given no chance of treatment.
  per_unit <- rep(0.5, n)
  per_unit[which(d$z == 1)[1]] <- 0
  expect_error(horvitz_thompson(y ~ z, data = d, condition_prs = per_unit),
               "probability 0 of condition 1 to 1 unit\\(s\\)")
  # A probability strictly inside (0, 1) is the ordinary case.
  expect_no_error(horvitz_thompson(y ~ z, data = d, condition_prs = c("0" = 0.5, "1" = 0.5)))
})

test_that("a difference in means with a single unit in an arm is refused in the right words", {
  d1 <- d
  d1$treated_once <- as.integer(seq_len(n) == 5)
  err <- expect_error(difference_in_means(y ~ treated_once, data = d1), "at least two units")
  expect_false(grepl("every block", conditionMessage(err)))

  d1$all_treated <- 1L
  expect_error(difference_in_means(y ~ all_treated, data = d1), "more than one value")
})

# ---- estimates exist, and inference does not ----

test_that("a saturated design returns lm()'s coefficients and says inference failed", {
  saturated <- d[1:3, ]
  for (st in c("classical", "HC1", "HC2")) {
    warnings <- character()
    fit <- withCallingHandlers(
      lm_robust(y ~ x1 + x2, data = saturated, se_type = st),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_equal(unname(fit$coefficients), unname(coef(lm(y ~ x1 + x2, data = saturated))),
                 tolerance = DEG_TOL, label = st)
    expect_true(any(grepl("degrees of freedom have been estimated as negative or zero", warnings)),
                label = paste(st, "warns about the degrees of freedom"))
    expect_true(all(is.na(fit$p.value)), label = paste(st, "p-values"))
  }
})

test_that("more coefficients than observations drops as many as lm() does", {
  tiny <- d[1:2, ]
  warnings <- character()
  messages <- character()
  fit <- withCallingHandlers(
    lm_robust(y ~ x1 + x2, data = tiny, se_type = "classical"),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_equal(sum(is.na(fit$coefficients)), sum(is.na(coef(lm(y ~ x1 + x2, data = tiny)))))
  expect_true(any(grepl("collinear", messages)))
  expect_true(any(grepl("degrees of freedom have been estimated as negative or zero", warnings)))
})

# Collecting messages rather than using expect_message, because each fit below
# emits several and the assertion is about one of them.
collect_messages <- function(expr) {
  msgs <- character()
  value <- withCallingHandlers(
    expr,
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(value = value, messages = msgs)
}

test_that("an outcome the regressors fit exactly returns NA standard errors", {
  d1 <- d
  d1$y_exact <- 1 + 2 * d$x1 - d$x2
  d1$y_const <- 3
  for (st in c("classical", "HC2", "CR2")) {
    cluster_ids <- if (st == "CR2") d1$cl else NULL

    got <- collect_messages(
      lm_robust(y_exact ~ x1 + x2, data = d1, se_type = st, clusters = cluster_ids)
    )
    exact <- got$value
    expect_equal(unname(exact$coefficients), c(1, 2, -1), tolerance = DEG_TOL, label = st)
    expect_true(all(is.na(exact$std.error)), label = paste(st, "exact std.error"))
    expect_true(all(is.na(exact$p.value)), label = paste(st, "exact p.value"))
    expect_true(is.na(exact$fstatistic[[1]]), label = paste(st, "exact F"))
    expect_true(any(grepl("reproduces the outcome exactly", got$messages)),
                label = paste(st, "exact message"))

    got <- collect_messages(
      lm_robust(y_const ~ x1 + x2, data = d1, se_type = st, clusters = cluster_ids)
    )
    constant <- got$value
    expect_equal(unname(constant$coefficients), c(3, 0, 0), tolerance = DEG_TOL, label = st)
    expect_true(all(is.na(constant$std.error)), label = paste(st, "constant std.error"))
    expect_true(is.na(constant$fstatistic[[1]]), label = paste(st, "constant F"))
    expect_true(any(grepl("reproduces the outcome exactly", got$messages)),
                label = paste(st, "constant message"))
    # A constant outcome has a variance of exactly 0, so the message must not
    # name a magnitude; it said "of order 1e-17" until 2026-09-30.
    expect_false(any(grepl("1e-17", got$messages, fixed = TRUE)),
                 label = paste(st, "constant magnitude"))
  }
})

# A coefficient whose variance is zero while the rest of the fit is ordinary.
# No observation here is at leverage 1, so the full-leverage rule cannot see
# it: arms a and b are fitted exactly and arm c is not.
sparse_arm <- data.frame(
  arm = factor(rep(c("a", "b", "c"), each = 20)),
  y = as.numeric(rep(c(0, 0, 0, 1), times = c(20, 20, 18, 2)))
)

test_that("a coefficient identified only by exactly-fitted rows is NA", {
  got <- collect_messages(lm_robust(y ~ arm, data = sparse_arm, se_type = "HC2"))
  fit <- got$value

  expect_equal(fit$n_leverage_near_one, 0L)
  expect_true(all(is.na(fit$std.error[1:2])))
  expect_true(all(is.na(fit$p.value[1:2])))
  expect_false(is.na(fit$std.error[[3]]))
  # The clause that names the mechanism, not the first clause: the message has
  # twice been rewritten wrongly because a test grepped only the opening words.
  expect_true(any(grepl(
    "every observation that identifies those coefficients is fitted exactly",
    got$messages, fixed = TRUE
  )))
  expect_false(any(grepl("cluster-level scores", got$messages, fixed = TRUE)))
  expect_false(any(grepl("1e-17", got$messages, fixed = TRUE)))

  # The coefficient that is estimable keeps the standard error sandwich gives
  # it, which is the whole point of naming the set rather than refusing the
  # fit. sandwich returns NaN for every coefficient on this design.
  hc2 <- sandwich::vcovHC(lm(y ~ arm, data = sparse_arm), type = "HC2")
  expect_equal(fit$std.error[[3]], sqrt(hc2[3, 3]), tolerance = DEG_TOL)
})

# A cluster-robust variance is built from within-cluster sums of scores, and
# those can be numerically zero while no observation is fitted exactly. One
# pair of tasks per respondent with exactly one profile chosen makes the
# outcome sum to 1 within respondent, so a regressor that is constant within
# respondent has a cluster score of exactly zero. Reported by meta_ir
# 2026-09-27; the wording that named the exact-fit mechanism was false here.
paired_conjoint <- local({
  set.seed(343)
  n_resp <- 300
  chosen <- rbinom(n_resp, 1, 0.5)
  data.frame(
    resp_id = rep(seq_len(n_resp), each = 2),
    z_age = rep(rnorm(n_resp), each = 2),
    z_college = rep(rbinom(n_resp, 1, 0.5), each = 2),
    x_attr = rbinom(2 * n_resp, 1, 0.5),
    y = as.numeric(rbind(chosen, 1 - chosen))
  )
})

test_that("a cluster-constant coefficient with zero cluster scores is NA", {
  for (st in c("CR0", "CR2")) {
    got <- collect_messages(
      lm_robust(y ~ z_age + z_college, data = paired_conjoint,
                clusters = resp_id, se_type = st)
    )
    fit <- got$value

    expect_true(all(is.na(fit$std.error)), label = st)
    expect_equal(fit$n_leverage_near_one, 0L, label = st)
    # Nothing here is fitted exactly: the residuals are plus and minus 0.5 and
    # it is their within-cluster sums that vanish.
    expect_equal(max(abs(fit$residuals)), 0.5, tolerance = DEG_TOL, label = st)
    expect_lt(max(abs(tapply(fit$residuals, paired_conjoint$resp_id, sum))), 1e-12)
    expect_true(any(grepl(
      "the cluster-level scores for those coefficients sum to numerically zero",
      got$messages, fixed = TRUE
    )), label = st)
    expect_false(any(grepl("fitted exactly", got$messages, fixed = TRUE)),
                 label = st)
  }

  # The same design without clusters has ordinary standard errors, so the NA is
  # the clustering and not the fit.
  hc2 <- collect_messages(
    lm_robust(y ~ z_age + z_college, data = paired_conjoint, se_type = "HC2")
  )
  expect_false(any(is.na(hc2$value$std.error)))
  expect_length(hc2$messages, 0)
})

# The other mechanism under clustering. A one-sided encouragement design, where
# no one in control takes the treatment, fits the first-stage intercept exactly
# from the control rows, so every score behind it is zero. The clustered
# sandwiches round that zero coarser than the numerically-zero tolerance: CR0,
# stata, and weighted CR2 returned 5e-19, reported as a standard error of 7e-10
# with p near 0, and unweighted CR2 and CR3 returned a negative diagonal and the
# singular-design warning. The ?iv_robust example with `clusters = cl` printed
# that warning from its first stage.
one_sided <- local({
  set.seed(343)
  n <- 200
  dat <- data.frame(z = rbinom(n, 1, 0.5), cl = rep(1:20, each = 10), w = runif(n))
  dat$x <- dat$z * rbinom(n, 1, 0.7)
  dat
})

test_that("an exactly fitted coefficient is NA under every clustered se_type", {
  for (st in c("CR0", "CR2", "CR3", "stata")) {
    for (wt in c(FALSE, TRUE)) {
      label <- paste(st, if (wt) "weighted" else "unweighted")
      ws <- character(0)
      got <- withCallingHandlers(
        collect_messages(lm_robust(
          x ~ z, data = one_sided, clusters = cl, se_type = st,
          weights = if (wt) w else NULL
        )),
        warning = function(w) {
          ws <<- c(ws, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      fit <- got$value

      expect_true(is.na(fit$std.error[["(Intercept)"]]), label = label)
      expect_false(is.na(fit$std.error[["z"]]), label = label)
      expect_length(ws, 0)
      # The residuals behind the intercept are zero, so the wording that says
      # they are not would be false here.
      expect_true(any(grepl(
        "every observation that identifies that coefficient is fitted exactly",
        got$messages, fixed = TRUE
      )), label = label)
      expect_false(any(grepl("cluster-level scores", got$messages, fixed = TRUE)),
                   label = label)
    }
  }

  # The classical variance pools the residuals, so the intercept keeps one.
  classical <- lm_robust(x ~ z, data = one_sided, se_type = "classical")
  expect_gt(classical$std.error[["(Intercept)"]], 0.01)

  # And the IV fit that reaches it through its first stage is quiet.
  one_sided$y <- one_sided$x + rnorm(nrow(one_sided))
  expect_no_warning(suppressMessages(
    iv_robust(y ~ x | z, data = one_sided, clusters = cl)
  ))
})

test_that("a regressor that varies within cluster restores the variance", {
  # The discriminator, checked rather than assumed: the property belongs to
  # regressors that are constant within cluster on a design whose residuals
  # cancel over the cluster, and one within-respondent attribute breaks it.
  got <- collect_messages(
    lm_robust(y ~ z_age + z_college + x_attr, data = paired_conjoint,
              clusters = resp_id, se_type = "CR2")
  )
  expect_false(any(is.na(got$value$std.error)))
  expect_equal(got$value$std.error[["z_age"]], 0.00111, tolerance = 1e-2)
  expect_length(got$messages, 0)
})

test_that("the F statistic is NA where its variance block cannot be inverted", {
  got <- collect_messages(lm_robust(y ~ arm, data = sparse_arm, se_type = "HC2"))
  fit <- got$value
  expect_true(is.na(fit$fstatistic[[1]]))
  expect_equal(unname(fit$fstatistic[2:3]), c(2, 57))

  # Before this rule chol() succeeded on the block and chol2inv() returned an
  # inverse built out of cancellation, so the statistic came back finite.
  expect_lt(rcond(fit$vcov[2:3, 2:3]), .Machine$double.eps)
})

test_that("a fit that is merely very precise is left alone", {
  set.seed(343)
  precise <- data.frame(x = rnorm(60))
  precise$y <- 3 * precise$x + rnorm(60) * 1e-5
  fit <- lm_robust(y ~ x, data = precise, se_type = "HC2")

  expect_gt(fit$r.squared, 1 - 1e-8)
  expect_true(all(is.finite(fit$std.error)))
  expect_true(is.finite(fit$fstatistic[[1]]))
  expect_equal(
    unname(fit$std.error),
    unname(sqrt(diag(sandwich::vcovHC(lm(y ~ x, data = precise), type = "HC2")))),
    tolerance = DEG_TOL
  )
})

test_that("an ordinary fit is untouched by the degeneracy rule", {
  fit <- lm_robust(y ~ x1 + x2, data = d, se_type = "HC2")
  expect_true(all(is.finite(fit$std.error)))
  expect_equal(
    unname(fit$std.error),
    unname(sqrt(diag(sandwich::vcovHC(lm(y ~ x1 + x2, data = d), type = "HC2")))),
    tolerance = DEG_TOL
  )
})

test_that("the collinearity message says what the dropped column is spanned by", {
  set.seed(343)
  span <- data.frame(Z = rep(0:1, each = 20), X_income = rnorm(40), y = rnorm(40))

  span$X_woman <- 1
  got <- collect_messages(lm_robust(y ~ Z + X_woman + X_income, data = span))
  expect_true(any(grepl("X_woman is constant", got$messages)))

  span$X_woman <- span$Z
  got <- collect_messages(lm_robust(y ~ Z + X_woman + X_income, data = span))
  expect_true(any(grepl("X_woman is identical to Z", got$messages)))

  span$X_sum <- span$Z + span$X_income
  got <- collect_messages(lm_robust(y ~ Z + X_income + X_sum, data = span))
  expect_true(any(grepl(
    "X_sum is a linear combination of Z and X_income", got$messages, fixed = TRUE
  )))

  # One spanning column at a coefficient other than 1 used to fall through to
  # the three-or-more branch and print "a linear combination of , and X_income".
  span$X_double <- 2 * span$X_income
  got <- collect_messages(lm_robust(y ~ Z + X_income + X_double, data = span))
  expect_true(any(grepl(
    "X_double is a multiple of X_income.", got$messages, fixed = TRUE
  )))

  span$X_three <- span$Z + span$X_income + 1
  got <- collect_messages(lm_robust(y ~ Z + X_income + X_three, data = span))
  expect_true(any(grepl(
    "X_three is a linear combination of (Intercept), Z, and X_income",
    got$messages, fixed = TRUE
  )))
})

# ---- rank deficiency in lm_robust's own design ----

# Built for this section; each test makes its own deficient copy.
set.seed(42)
n <- 200
dat <- data.frame(
  x1 = rnorm(n),
  x2 = rnorm(n),
  x3 = rnorm(n),
  z = rnorm(n),
  cl = rep(1:20, each = 10)
)
dat$y <- 1 + dat$x1 + dat$x2 + dat$x3 + rnorm(n)

test_that("try_cholesky still drops an exactly collinear column", {
  dup <- dat
  dup$x2 <- dup$x1
  fit <- suppressWarnings(
    lm_robust(y ~ x1 + x2 + x3, data = dup, try_cholesky = TRUE)
  )
  expect_equal(sum(is.na(coef(fit))), 1L)
  expect_equal(unname(coef(fit)),
               unname(coef(lm(y ~ x1 + x2 + x3, data = dup))),
               tolerance = 1e-10)

  const <- data.frame(x = rep(1, n), z = rnorm(n), y = rnorm(n))
  cfit <- suppressWarnings(lm_robust(y ~ x + z, data = const, try_cholesky = TRUE))
  expect_equal(sum(is.na(coef(cfit))), 1L)
})

# The normalization must not cost the rank deficiency the 1e-7 threshold was
# added to catch (#351, #395): an exactly collinear column can otherwise
# survive as a pivot of order 1e-14 and produce a coefficient of order 1e11
# where lm() gives NA.
test_that("exactly collinear columns are still dropped", {
  const <- data.frame(x = rep(1, n), z = rnorm(n), y = rnorm(n))
  expect_message(lm_robust(y ~ x + z, data = const), "collinear")
  fit_const <- suppressWarnings(lm_robust(y ~ x + z, data = const))
  expect_equal(sum(is.na(coef(fit_const))), 1L)
  expect_equal(sum(is.na(coef(fit_const))),
               sum(is.na(coef(lm(y ~ x + z, data = const)))))

  dup <- dat
  dup$x2 <- dup$x1
  expect_message(lm_robust(y ~ x1 + x2 + x3, data = dup), "collinear")
  fit_dup <- suppressWarnings(lm_robust(y ~ x1 + x2 + x3, data = dup))
  expect_equal(sum(is.na(coef(fit_dup))), 1L)
  expect_equal(sum(is.na(coef(fit_dup))),
               sum(is.na(coef(lm(y ~ x1 + x2 + x3, data = dup)))))
})

# stats::lm() detects rank with LINPACK dqrdc2, which is ORDER PRESERVING: it
# walks the columns left to right and drops the LATER column of a collinear
# set, so the ordering the modeller wrote decides which coefficient is NA.
# 2.0.0 used Eigen's ColPivHouseholderQR, which pivots by largest remaining
# norm and drops whichever column is smallest at the end. Here that is x1, the
# FIRST regressor: x2 is nearly parallel to x1 and x4 = x1 - x2 is exactly
# dependent, so the norm-ranked pivot keeps x2 and x4 and discards x1, where
# lm() keeps x1 and drops x4. On one replication's 30 rank-deficient subgroup
# fits the same rule dropped the treatment column 6 times and lm() none.
test_that("a collinear set drops its later column, as lm() does", {
  set.seed(343)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x3 = rnorm(n))
  d$x2 <- d$x1 + 0.05 * rnorm(n)
  d$x4 <- d$x1 - d$x2
  d$y <- rnorm(n)

  b_lm <- coef(lm(y ~ x1 + x2 + x3 + x4, data = d))
  fit <- suppressMessages(lm_robust(y ~ x1 + x2 + x3 + x4, data = d))
  expect_true(is.na(coef(fit)[["x4"]]))
  expect_false(is.na(coef(fit)[["x1"]]))
  expect_equal(names(which(is.na(coef(fit)))), names(which(is.na(b_lm))))
  expect_equal(coef(fit)[!is.na(coef(fit))], b_lm[!is.na(b_lm)],
               tolerance = 1e-9)

  # The meat is read off its own factorization, so it has to make the same
  # choice: a deficient HC2 fit equals the reduced fit that drops x4 by hand.
  full <- suppressMessages(
    lm_robust(y ~ x1 + x2 + x3 + x4, data = d, se_type = "HC2")
  )
  red <- lm_robust(y ~ x1 + x2 + x3, data = d, se_type = "HC2")
  expect_equal(unname(full$std.error[!is.na(coef(full))]),
               unname(red$std.error), tolerance = 1e-10)
})

# The rule has to hold generally, not only on the case that exposed it. Under
# the norm-ranked pivot, 57 of 300 designs built this way agreed with lm().
test_that("drop sets match lm() across random rank-deficient designs", {
  set.seed(343)
  n_match <- 0L
  for (i in 1:40) {
    n <- 60
    p <- 8
    X <- matrix(rnorm(n * p), n, p)
    X[, 1] <- 1
    dep <- sample(3:p, 2)
    for (j in dep) {
      src <- sample(setdiff(2:p, dep), 2)
      X[, j] <- X[, src, drop = FALSE] %*% rnorm(2)
    }
    colnames(X) <- paste0("x", seq_len(p))
    y <- rnorm(n)
    b_lm <- coef(lm(y ~ X - 1))
    b_er <- coef(suppressMessages(lm_robust(y ~ X - 1)))
    n_match <- n_match + identical(unname(which(is.na(b_lm))),
                                   unname(which(is.na(b_er))))
  }
  expect_equal(n_match, 40L)
})


# ---- which column is dropped, across the estimators ----

# The two tests above measure the ordering rule in lm_robust's own design and
# nowhere else, which is the whole surface 9bd227a3 changed but not the whole
# surface that reads the answer. Every estimator here reaches the same solver,
# so each of these would have passed before the fix only by accident.
#
# THE CONSTRUCTION MATTERS, and an exact duplicate will not do it. Where x2 is
# a copy of x1 the two columns have equal norms, the norm-ranked pivot breaks
# the tie by position, and it drops the same column lm() drops: the test is
# green under both rules and measures nothing. What separates them is a
# dependency whose residual norm disagrees with its column position, so every
# design below is built the one way that has it. `a2` is `a1` with 5% noise
# and `a3 = a1 - a2` is exactly dependent and small, so dqrdc2 drops `a3`, the
# LATER column, where the norm-ranked pivot keeps `a3` and drops `a1` or `a2`.
# Each assertion was run against the pre-fix build and fails there.
order_data <- function() {
  set.seed(343)
  n <- 200
  d <- data.frame(
    a1 = rnorm(n),
    b1 = rnorm(n),
    q = rnorm(n),
    z = rbinom(n, 1, 0.5),
    cl = rep(1:20, each = 10),
    w = runif(n, 0.5, 2),
    inst = rnorm(n),
    g = factor(rep(1:8, each = 25))
  )
  d$a2 <- d$a1 + 0.05 * rnorm(n)
  d$a3 <- d$a1 - d$a2
  d$b2 <- d$b1 + 0.05 * rnorm(n)
  d$b3 <- d$b1 - d$b2
  d$c1 <- rnorm(n)
  d$c2 <- d$c1 + 0.05 * rnorm(n)
  d$c3 <- d$c1 - d$c2
  d$y <- 1 + d$a1 + d$b1 + rnorm(n)
  d$y2 <- d$q + rnorm(n)
  d$en <- d$inst + rnorm(n)
  d
}

od <- order_data()

na_names <- function(b) names(which(is.na(b)))

# Two dependencies, so two columns go and they are NOT adjacent: `a3` at
# position 4 and `b3` at position 7, with `b1` and `b2` between them. That is
# what getMeatXtX()'s in-place left shift needs in order to be wrong in the
# way its comment describes, and every earlier probe of that code was short of
# full rank by exactly one, where there is nothing to order. The reduced fit
# names the columns dqrdc2 keeps, so its standard errors are a reference only
# if the drop set is right.
test_that("two dependencies drop the later column of each, as lm() does", {
  form <- y ~ a1 + a2 + a3 + b1 + b2 + b3
  b_lm <- coef(lm(form, data = od))
  expect_equal(na_names(b_lm), c("a3", "b3"))

  full <- suppressMessages(lm_robust(form, data = od))
  expect_equal(na_names(coef(full)), c("a3", "b3"))
  expect_equal(coef(full)[!is.na(coef(full))], b_lm[!is.na(b_lm)],
               tolerance = 1e-8)

  for (this_type in c("classical", "HC0", "HC1", "HC2", "HC3")) {
    full <- suppressMessages(
      lm_robust(form, data = od, se_type = this_type)
    )
    reduced <- lm_robust(y ~ a1 + a2 + b1 + b2, data = od, se_type = this_type)
    expect_reduces_to(full, reduced, paste("two dependencies,", this_type))
  }

  for (this_type in c("CR0", "CR2")) {
    full <- suppressMessages(
      lm_robust(form, data = od, clusters = cl, se_type = this_type)
    )
    reduced <- lm_robust(y ~ a1 + a2 + b1 + b2, data = od, clusters = cl,
                         se_type = this_type)
    expect_reduces_to(full, reduced, paste("two dependencies,", this_type))
  }
})

# Order preservation says the modeller's ordering decides the answer, so the
# NA has to MOVE when the columns are permuted, and move to where lm() puts
# it. A rule that always dropped `a3` would pass the test above and fail here.
test_that("permuting the columns moves the NA, as it does in lm()", {
  for (form in list(y ~ a1 + a2 + a3,
                    y ~ a3 + a1 + a2,
                    y ~ a2 + a3 + a1,
                    y ~ a3 + a2 + a1)) {
    lab <- deparse(form)
    b_lm <- coef(lm(form, data = od))
    b_er <- coef(suppressMessages(lm_robust(form, data = od)))

    expect_equal(length(na_names(b_lm)), 1L, info = lab)
    expect_equal(na_names(b_er), na_names(b_lm), info = lab)
    expect_equal(b_er[!is.na(b_er)], b_lm[!is.na(b_lm)], tolerance = 1e-8,
                 info = lab)

    # The span does not depend on which column is dropped, so the fitted
    # values are the one quantity that is the same under both rules. They are
    # here to show that the permutation changed the parameterization and not
    # the fit.
    expect_equal(unname(fitted(suppressMessages(lm_robust(form, data = od)))),
                 unname(fitted(lm(form, data = od))),
                 tolerance = 1e-8, info = lab)
  }
})

# Weights, fixed effects and a second outcome each rebuild the design before
# it reaches the solver: weights scale the rows, absorption sweeps the fixed
# effects out, and a second outcome makes the right-hand side a matrix. None
# of the three may change which column is dropped. The pre-fix build dropped a
# DIFFERENT pair under weights (a2, b1) and under absorption (a1, b2) than it
# did without them, so these are three separate statements.
test_that("weights do not move the drop set", {
  form <- y ~ a1 + a2 + a3 + b1 + b2 + b3
  b_lm <- coef(lm(form, data = od, weights = w))
  full <- suppressMessages(lm_robust(form, data = od, weights = w))

  expect_equal(na_names(b_lm), c("a3", "b3"))
  expect_equal(na_names(coef(full)), na_names(b_lm))
  expect_equal(coef(full)[!is.na(coef(full))], b_lm[!is.na(b_lm)],
               tolerance = 1e-8)
})

test_that("absorbed fixed effects do not move the drop set", {
  full <- suppressMessages(
    lm_robust(y ~ a1 + a2 + a3 + b1 + b2 + b3, data = od, fixed_effects = ~ g)
  )
  b_lm <- coef(lm(y ~ a1 + a2 + a3 + b1 + b2 + b3 + g, data = od))

  expect_equal(na_names(b_lm), c("a3", "b3"))
  expect_equal(na_names(coef(full)), c("a3", "b3"))
  expect_equal(coef(full)[!is.na(coef(full))],
               b_lm[c("a1", "a2", "b1", "b2")], tolerance = 1e-8)

  reduced <- lm_robust(y ~ a1 + a2 + b1 + b2, data = od, fixed_effects = ~ g)
  expect_reduces_to(full, reduced, "absorbed fixed effects")
})

test_that("every outcome of a multivariate fit drops the same columns", {
  mv <- suppressMessages(
    lm_robust(cbind(y, y2) ~ a1 + a2 + a3 + b1 + b2 + b3, data = od)
  )
  dropped <- apply(mv$coefficients, 2, function(b) mv$term[is.na(b)])
  expect_equal(dropped[, "y"], c("a3", "b3"))
  expect_equal(dropped[, "y2"], c("a3", "b3"))

  # The C++ loop fills one column per outcome, so the drop set has to be the
  # one the univariate fit of the same outcome gets, not merely consistent
  # across the two columns.
  for (this_y in c("y", "y2")) {
    uni <- suppressMessages(
      lm_robust(reformulate(c("a1", "a2", "a3", "b1", "b2", "b3"), this_y),
                data = od)
    )
    expect_equal(mv$term[is.na(mv$coefficients[, this_y])],
                 na_names(coef(uni)), info = this_y)
    expect_equal(unname(mv$coefficients[, this_y]), unname(coef(uni)),
                 tolerance = 1e-8, info = this_y)
  }
})

# lm_lin() centres the covariates and interacts them with the treatment, so a
# dependency among the covariates appears TWICE in the design it builds, once
# among the main effects and once among the interactions. Both copies must
# drop their later column, and the comparison is against lm() on the same
# expansion built by hand rather than against another estimatr fit.
test_that("lm_lin drops the later column in both halves of its expansion", {
  lin <- suppressMessages(
    lm_lin(y ~ z, covariates = ~ c1 + c2 + c3, data = od)
  )
  centred <- transform(od,
                       c1_c = c1 - mean(c1),
                       c2_c = c2 - mean(c2),
                       c3_c = c3 - mean(c3))
  b_lm <- coef(lm(y ~ z * (c1_c + c2_c + c3_c), data = centred))

  expect_equal(na_names(b_lm), c("c3_c", "z:c3_c"))
  expect_equal(lin$term[is.na(lin$coefficients)], c("c3_c", "z:c3_c"))
  expect_equal(unname(coef(lin)[!is.na(coef(lin))]),
               unname(b_lm[!is.na(b_lm)]), tolerance = 1e-8)
})

# A treatment interaction that goes is a different event from a covariate that
# goes, and the coefficient the reader takes for the effect is the one it
# changes. Where the covariate is constant within one arm, the intercept, the
# treatment indicator, the centred covariate and its interaction are an exact
# four-column dependency: the fit is the same under either drop and the
# treatment coefficient is not, so nothing in the fit's own numbers reveals it.
test_that("lm_lin says what a dropped treatment interaction costs", {
  set.seed(343)
  n <- 200
  e <- data.frame(z = rep(0:1, each = n / 2), w = rnorm(n))
  e$x <- ifelse(e$z == 1, rbinom(n, 1, 0.4), 0)
  e$y <- rnorm(n) + 0.3 * e$z + 0.5 * e$x + 0.2 * e$w

  ms <- character(0)
  withCallingHandlers(
    fit <- lm_lin(y ~ z, covariates = ~ x + w, data = e),
    message = function(m) {
      ms <<- c(ms, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_equal(fit$term[is.na(fit$coefficients)], "z:x_c")
  expect_true(any(grepl("returned as NA: z:x_c", ms, fixed = TRUE)))
  expect_true(any(grepl("z is no longer the effect at the covariate means",
                        ms, fixed = TRUE)))

  # The four-column dependency is exact, and the drop is not free: refitting
  # with the treatment interaction forced out by hand gives the same fitted
  # values and a treatment coefficient that moves when the intercept is
  # dropped in its place instead.
  centred <- transform(e, x_c = x - mean(x), w_c = w - mean(w))
  by_hand <- lm(y ~ z * (x_c + w_c), data = centred)
  expect_equal(na_names(coef(by_hand)), "z:x_c")
  expect_equal(unname(fitted(by_hand)), unname(fit$fitted.values),
               tolerance = DEG_TOL)
  other_drop <- lm(y ~ 0 + z + x_c + w_c + z:x_c + z:w_c, data = centred)
  expect_equal(unname(fitted(other_drop)), unname(fit$fitted.values),
               tolerance = DEG_TOL)
  expect_false(isTRUE(all.equal(coef(other_drop)[["z"]], coef(fit)[["z"]],
                                tolerance = 1e-6)))

  # A dropped treatment indicator is the louder case and gets a warning. It
  # takes a constant treatment column to reach it under the order-preserving
  # drop rule, since the only column ahead of the treatment is the intercept,
  # which is a subgroup cell with one arm empty. CRAN 2.0.0's norm-ranked
  # pivot reached it on 6 of 30 fits of one published replication.
  one_arm <- data.frame(z = rep(1, 120), w = rnorm(120))
  one_arm$y <- rnorm(120) + one_arm$w
  expect_warning(
    expect_message(
      fit1 <- lm_lin(y ~ z, covariates = ~ w, data = one_arm),
      "returned as NA: z, z:w_c"
    ),
    "dropped the treatment indicator z"
  )
  expect_true(is.na(coef(fit1)[["z"]]))

  # It does not fire where the treatment survives, which is every fit above.
  expect_no_warning(suppressMessages(
    lm_lin(y ~ z, covariates = ~ x + w, data = e)
  ))

  # A duplicated or constant covariate takes its own main effect with it, the
  # remaining fit IS lm_lin() on the covariates that are left, and the extra
  # sentence must not fire there.
  ms <- character(0)
  withCallingHandlers(
    lm_lin(y ~ z, covariates = ~ x1 + dup, data = d),
    message = function(m) {
      ms <<- c(ms, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("collinear with other regressors", ms)))
  expect_false(any(grepl("no longer the effect at the covariate means", ms)))
})

# In an instrumental variables fit which column carries the NA is not a
# naming question: 1.0.6 let the pivot take the intercept and returned its
# value under the endogenous regressor's name, which is the number a reader
# takes for the LATE. Here the dependency is among the exogenous regressors,
# which appear in both stages, and `en` is identified throughout, so the
# answer is the fit without `a3`.
test_that("iv_robust drops the later exogenous column, as ivreg does", {
  full <- suppressMessages(
    iv_robust(y ~ en + a1 + a2 + a3 | inst + a1 + a2 + a3, data = od)
  )
  expect_equal(full$term[is.na(full$coefficients)], "a3")
  expect_false(is.na(coef(full)[["en"]]))

  reduced <- iv_robust(y ~ en + a1 + a2 | inst + a1 + a2, data = od)
  expect_equal(coef(full)[!is.na(coef(full))], coef(reduced), tolerance = 1e-8)

  skip_if_not_installed("ivreg")
  ref <- suppressWarnings(
    ivreg::ivreg(y ~ en + a1 + a2 + a3 | inst + a1 + a2 + a3, data = od)
  )
  expect_equal(na_names(coef(ref)), "a3")
  expect_equal(coef(full), coef(ref), tolerance = DEG_TOL)
})

# try_cholesky selects the arithmetic and never the answer, which means the
# same drop set and not merely the same number of drops.
#
# The Cholesky guard read L_ii off the GRAM matrix and compared it against
# dqrdc2's 1e-7, and a Gram matrix carries about half the digits of the
# residual L_ii stands for. On this design the exactly dependent columns come
# back at 2.4e-7, above the threshold, so no fallback fired and the fit
# returned seven finite coefficients at a design of rank five. The other
# near-dependencies in this file are built as a + eps * noise, which does not
# cancel and so lands below 1e-7; this is the shape that exposes it. The
# threshold is now the Cholesky's own resolution.
test_that("try_cholesky changes the arithmetic and not the drop set", {
  form <- y ~ a1 + a2 + a3 + b1 + b2 + b3
  qr_fit <- suppressMessages(lm_robust(form, data = od, try_cholesky = FALSE))
  ch_fit <- suppressMessages(lm_robust(form, data = od, try_cholesky = TRUE))

  expect_equal(na_names(coef(ch_fit)), c("a3", "b3"))
  expect_equal(na_names(coef(ch_fit)), na_names(coef(qr_fit)))
  expect_equal(ch_fit$rank, qr_fit$rank)
  expect_equal(coef(ch_fit), coef(qr_fit), tolerance = 1e-8)
  expect_equal(ch_fit$std.error, qr_fit$std.error, tolerance = 1e-8)
})

test_that("a rescaled collinear column is still dropped", {
  dup <- dat
  dup$x2 <- dup$x1 * 1e9
  expect_message(lm_robust(y ~ x1 + x2 + x3, data = dup), "collinear")
  fit <- suppressWarnings(lm_robust(y ~ x1 + x2 + x3, data = dup))
  expect_equal(sum(is.na(coef(fit))), 1L)
  expect_equal(sum(is.na(coef(fit))),
               sum(is.na(coef(lm(y ~ x1 + x2 + x3, data = dup)))))
})

test_that("an all-zero column does not divide by its norm", {
  zeroed <- dat
  zeroed$x2 <- 0
  expect_message(lm_robust(y ~ x1 + x2 + x3, data = zeroed), "collinear")
  fit <- suppressWarnings(lm_robust(y ~ x1 + x2 + x3, data = zeroed))
  expect_true(is.na(coef(fit)[["x2"]]))
  expect_false(anyNA(coef(fit)[c("(Intercept)", "x1", "x3")]))
  expect_equal(unname(coef(fit)),
               unname(coef(lm(y ~ x1 + x2 + x3, data = zeroed))),
               tolerance = 1e-10)
})

# Multiplicity two. getMeatXtX() removes the QR's tossed columns by in-place
# left shift in pivot order, which is correct only in descending order, and
# with one dropped column there is nothing to order. Every probe recorded as
# verification of that code until now was rank deficient by exactly one, so
# none of them tested the ordering at all.
#
# The reference has to be independent rather than the other path: at exact
# rank deficiency the Cholesky path falls back to the QR, so the two paths
# run the same code and their agreement proves nothing. Making x2 and x3
# exact copies of x1 fixes the comparison instead: whichever column survives
# the pivot carries x1's column, so the surviving estimate and its standard
# error must equal the reduced fit's, for every se_type that reads the meat.
test_that("rank deficiency of two keeps the reduced fit's answers", {
  dup2 <- dat
  dup2$x2 <- dup2$x1
  dup2$x3 <- dup2$x1

  ref_lm <- lm(y ~ x1 + x2 + x3, data = dup2)
  expect_equal(sum(is.na(coef(ref_lm))), 2L)

  for (this_type in c("classical", "HC0", "HC1", "HC2", "HC3")) {
    full <- suppressWarnings(
      lm_robust(y ~ x1 + x2 + x3, data = dup2, se_type = this_type)
    )
    reduced <- lm_robust(y ~ x1, data = dup2, se_type = this_type)

    expect_equal(sum(is.na(coef(full))), 2L,
                 info = paste("dropped count,", this_type))
    kept <- !is.na(coef(full))
    expect_equal(unname(coef(full)[kept]), unname(coef(reduced)),
                 tolerance = 1e-10, info = paste("coefficients,", this_type))
    expect_equal(unname(full$std.error[kept]), unname(reduced$std.error),
                 tolerance = 1e-10, info = paste("standard errors,", this_type))
  }

  for (this_type in c("CR0", "CR2")) {
    full <- suppressWarnings(
      lm_robust(y ~ x1 + x2 + x3, data = dup2, clusters = cl,
                se_type = this_type)
    )
    reduced <- lm_robust(y ~ x1, data = dup2, clusters = cl,
                         se_type = this_type)
    kept <- !is.na(coef(full))
    expect_equal(sum(is.na(coef(full))), 2L,
                 info = paste("dropped count,", this_type))
    expect_equal(unname(full$std.error[kept]), unname(reduced$std.error),
                 tolerance = 1e-10, info = paste("standard errors,", this_type))
  }

  # Fitted values are unique whichever columns the pivot keeps, so they are
  # the one thing that can be held against lm() without pinning B14.
  full <- suppressWarnings(lm_robust(y ~ x1 + x2 + x3, data = dup2))
  expect_equal(unname(fitted(full)), unname(fitted(ref_lm)), tolerance = 1e-10)
})

# A deficiency of two built from two different causes, so the tossed columns
# are not adjacent in the original ordering.
test_that("a constant column beside a duplicate is dropped as two", {
  mixed <- dat
  mixed$x2 <- 1
  mixed$x3 <- mixed$x1
  fit <- suppressWarnings(lm_robust(y ~ x1 + x2 + x3, data = mixed))
  expect_equal(sum(is.na(coef(fit))), 2L)
  expect_equal(sum(is.na(coef(fit))),
               sum(is.na(coef(lm(y ~ x1 + x2 + x3, data = mixed)))))
  expect_equal(unname(fitted(fit)),
               unname(fitted(lm(y ~ x1 + x2 + x3, data = mixed))),
               tolerance = 1e-10)
})

# The rank decision across the whole approach to singularity, rather than at
# one design. Every other rank test here is either exactly deficient or
# comfortably full rank; the interesting region is between them, and it is
# where a retuned threshold would first show up. The two paths and lm() must
# agree about where rank is lost at every step, which is the property that
# makes try_cholesky safe to expose: the argument selects the arithmetic and
# never the answer.
#
# Condition indices are computed on the column-scaled design, as Belsley, Kuh
# and Welsch do, because that is the quantity the normalization in front of
# both decompositions makes relevant. The raw condition number of a design in
# mixed units is large for a reason that does not affect the fit.
test_that("both paths track lm's rank decision as collinearity approaches", {
  set.seed(99)
  m <- 400
  for (eps in 10^-(1:12)) {
    a <- rnorm(m)
    d <- data.frame(x1 = a, x2 = rnorm(m), x3 = a + eps * rnorm(m))
    d$y <- rnorm(m)

    ref <- lm(y ~ x1 + x2 + x3, data = d)
    qr_fit <- suppressWarnings(
      lm_robust(y ~ x1 + x2 + x3, data = d, try_cholesky = FALSE)
    )
    ch_fit <- suppressWarnings(
      lm_robust(y ~ x1 + x2 + x3, data = d, try_cholesky = TRUE)
    )

    lab <- paste("eps =", format(eps))
    expect_equal(sum(is.na(coef(qr_fit))), sum(is.na(coef(ref))),
                 info = paste("QR path against lm at", lab))
    expect_equal(sum(is.na(coef(ch_fit))), sum(is.na(coef(ref))),
                 info = paste("Cholesky path against lm at", lab))

    # Well inside the safe zone the two paths must agree to far more digits
    # than anything reportable. Measured on this design, the worst relative
    # gap over eps >= 1e-3 is 4.2e-10, at a scaled condition index of 1,800,
    # so 1e-8 keeps about 24x of headroom for the platforms where the linear
    # algebra differs. The band covers every design this package is built
    # for by a wide margin: a blocked trial with covariates measures about
    # 38. Do not widen it to eps = 1e-4 without re-measuring, since the gap
    # there is 6.2e-8 and the assertion would be tighter than the arithmetic.
    if (eps >= 1e-3) {
      expect_equal(coef(ch_fit), coef(qr_fit), tolerance = 1e-8,
                   info = paste("coefficients at", lab))
      expect_equal(ch_fit$std.error, qr_fit$std.error, tolerance = 1e-8,
                   info = paste("standard errors at", lab))
    }
  }
})
test_that("#351: a constant regressor is detected as collinear, as in lm()", {
  d <- data.frame(y = rnorm(500), x = 1)
  m <- suppressWarnings(lm_robust(y ~ x, data = d))
  expect_true(is.na(m$coefficients[["x"]]))
  expect_equal(unname(is.na(coef(lm(y ~ x, data = d)))), unname(is.na(m$coefficients)))
})

# ---- CR2 with a fixed-effects design short of full rank by two or more ----

test_that("absorbed CR2 matches the dummy expansion when two FE columns drop", {
  # getMeatXtX() compacted the design by removing tossed columns in QR pivot
  # order, which is only correct in descending order: the first left shift
  # renumbers every column after it, so the second removal took the wrong one.
  # One redundant column is exact either way, which is why the nested and
  # disconnected two-factor probes all agreed and this stayed hidden. B3 below
  # is a coarsening of A, so the FE design is short by two.
  skip_if_not_installed("clubSandwich")
  set.seed(3); n <- 400
  d <- data.frame(A = sample(1:12, n, TRUE), C = sample(1:6, n, TRUE))
  d$B3 <- ((d$A - 1) %/% 3) + 1
  d$cl <- sample(1:25, n, TRUE)
  d$x <- rnorm(n)
  d$y <- 0.5 * d$x + d$A * 0.1 + d$C * 0.2 + rnorm(n)

  absorbed <- lm_robust(y ~ x, fixed_effects = ~ A + B3 + C, data = d,
                        clusters = cl, se_type = "CR2")
  dummies <- suppressWarnings(
    lm_robust(y ~ x + factor(A) + factor(B3) + factor(C), data = d,
              clusters = cl, se_type = "CR2")
  )
  # three columns are dropped, so the bug had something to reorder
  expect_gte(sum(is.na(dummies$coefficients)), 2L)

  cs <- clubSandwich::vcovCR(
    lm(y ~ x + factor(A) + factor(B3) + factor(C), data = d),
    cluster = d$cl, type = "CR2"
  )
  # tight, not testthat's default 1.5e-8: these are three routes to one number
  # computed in one session, and the gap the bug left was 3.1%. 1e-9 rather
  # than tighter because this is set on macOS and runs on the CI matrix; the
  # measured gap here is 4.5e-11.
  expect_equal(absorbed$std.error[["x"]], dummies$std.error[["x"]], tolerance = 1e-9)
  expect_equal(absorbed$std.error[["x"]], sqrt(cs["x", "x"]), tolerance = 1e-9)
  expect_equal(absorbed$df[["x"]], dummies$df[["x"]], tolerance = 1e-9)
})

# ---- leverage at or near 1 (estimatr #395) ----

test_that("#395: NaN standard errors from leverage-1 points are explained", {
  set.seed(7)
  N <- 50
  d <- data.frame(x = sample(1:40, N, TRUE), Z = sample(0:1, N, TRUE))
  d$Y <- 0.1 * d$Z + d$x + rnorm(N)
  # This design is rank deficient AND near-saturated, so several warnings fire
  # together: collinearity, leverage, and on some platforms a negative variance
  # diagonal. Collect them instead of nesting expect_message(), which pins the
  # count as well as the content and so breaks whenever another one is added --
  # as it did on all five CI platforms and on none locally.
  ws <- character(0)
  ms <- character(0)
  withCallingHandlers(
    lm_lin(Y ~ Z, covariates = ~ as.factor(x), data = d),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      ms <<- c(ms, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("leverage", ws)))
  expect_true(any(grepl("collinear", ms)))
  expect_false(any(grepl("NaNs produced", ws, fixed = TRUE)))
  # classical SEs do not use leverage, so they stay finite
  m <- suppressWarnings(lm_lin(Y ~ Z, covariates = ~ as.factor(x), data = d,
                               se_type = "classical"))
  expect_false(is.nan(m$std.error[["Z"]]))
})

# The tests below pin what actually goes wrong at a high-leverage point,
# because the #395 test above pins only that a warning fires and the NEWS entry
# for it described a different failure than the one that occurs.
#
# A hat value is a projection diagonal and cannot exceed 1. Leverage of exactly
# 1 costs nothing in the answer: that observation has residual exactly 0, its
# meat contribution is a 0/0 the code resolves to 0, and HC2 returns a finite
# standard error (first test). The trouble is leverage computed marginally ABOVE
# 1, where 1 - h is a small negative number. HC2 then divides by it, half_meat
# takes the square root of the negative result, and every standard error in the
# fit is NaN however small the offending term. HC3 squares the denominator,
# which cancels the sign, so it returned a finite number carrying a spurious
# positive term and said nothing -- the worse of the two failures, because it
# looks like an answer.
#
# lm_variance() discards an observation from the variance at
# h > 1 - sqrt(eps), sandwich's criterion on the same quantity: its denominator
# is set to 0, which sends it through the isfinite trap that leverage of exactly
# 1 already used. The same set is counted as `n_leverage_near_one`, stored on
# the fit, and is the set over which each coefficient's share of its classical
# variance is taken. A coefficient whose share exceeds sqrt(eps) is identified
# by the discarded rows alone and its standard error is NA; the fit warns if and
# only if some standard error is NA for that reason, and otherwise reports the
# count as a message. The tolerance rather than the sign of 1 - h is what keeps
# the rule off a single ulp: on an exactly saturated design the solver used
# here returns 1 + 2.2e-16 where qr() returns exactly 1, and an observation
# just below 1 would otherwise stay in the meat with its term inflated by about
# 1e8. The first test below pins the exactly saturated design.

test_that("#395: leverage of exactly 1 answers finitely, and says that it did", {
  # The single "c" observation is alone in its cell, so it is fitted exactly:
  # leverage is exactly 1 and the residual is exactly 0, and its contribution to
  # the meat is a 0/0 that is correctly resolved to 0 rather than to NaN. The
  # standard error is therefore built from 8 rows where the fit used 9, which is
  # what the warning reports. sandwich warns on this design too and on the same
  # grounds, returning NaN where estimatr drops the row and answers.
  d <- data.frame(
    g = factor(c("a", "a", "a", "a", "b", "b", "b", "b", "c")),
    Z = c(0, 1, 0, 1, 0, 1, 0, 1, 1),
    Y = c(1.0, 2.0, 1.5, 2.5, 3.0, 4.0, 3.5, 4.5, 9.0)
  )
  X <- model.matrix(Y ~ Z + g, d)
  qrx <- qr(X)
  h <- rowSums(qr.Q(qrx)^2)
  e <- as.vector(d$Y - X %*% qr.coef(qrx, d$Y))
  expect_equal(max(h), 1)          # exactly, not approximately
  expect_equal(min(1 - h), 0)
  expect_equal(e[9], 0)

  # The fit's own solver puts that same hat value at 1 + 2.2e-16 rather than at
  # the exact 1 qr() returns above, so this design is the one that decides
  # whether the warning is tolerant or is left to an ulp. Both halves are
  # pinned: the warning fires and names one observation, and the standard error
  # does not depend on which side of 1 the rounding landed.
  expect_warning(
    m <- lm_robust(Y ~ Z + g, data = d, se_type = "HC2"),
    "1 observation has a computed leverage at or near 1"
  )
  expect_false(is.nan(m$std.error[["Z"]]))
  expect_true(is.finite(m$std.error[["Z"]]))
  # The singleton's own coefficient is what observation 9 alone identifies, so
  # it is the one standard error that is NA, and the count is on the fit.
  expect_true(is.na(m$std.error[["gc"]]))
  expect_equal(sum(is.na(m$std.error)), 1L)
  expect_equal(m$n_leverage_near_one, 1L)

  # Computed here rather than recorded. With observation 9 contributing 0 the
  # meat is the other 8 rows, and the HC2 standard error follows in closed form
  # from a bread and a hat vector that never go near estimatr's solver.
  M <- summary(lm(Y ~ Z + g, data = d))$cov.unscaled
  denom <- 1 - rowSums((X %*% M) * X)
  omega <- ifelse(denom <= 0, 0, e^2 / denom)
  se_hand <- sqrt(diag(M %*% (t(X) %*% (X * omega)) %*% M))
  expect_equal(m$std.error[["Z"]], se_hand[["Z"]])
})

test_that("#395: the leverage guard discards exactly the h > 1 - sqrt(eps) observations", {
  # Whether a real fit puts a hat value above 1 is a rounding accident and
  # differs by platform, so the guard itself is pinned at the level of the
  # function that implements it, where the leverage is chosen rather than
  # observed. XtX_inv = 0.3 makes h = 0.3 * x^2, so the fourth observation sits
  # at 1.2 and the first three at 0.3.
  X <- matrix(c(1, 1, 1, 2), ncol = 1)
  M <- matrix(0.3, 1, 1)
  ei <- matrix(rep(1, 4), ncol = 1)
  h <- 0.3 * as.vector(X)^2
  expect_equal(h, c(0.3, 0.3, 0.3, 1.2))

  z_variance <- function(se_type) {
    estimatr:::lm_variance(
      X = X, Xunweighted = NULL, XtX_inv = M, ei = ei, weight_mean = 1,
      cluster = NULL, J = 0L, ci = TRUE, se_type = se_type,
      fe_rank = 0L, fe_leverage = NULL, n_eff = -1L
    )
  }

  # The guarded answers are the three well-behaved rows and nothing else.
  hc2 <- z_variance("HC2")
  hc3 <- z_variance("HC3")
  expect_equal(hc2[["n_leverage_near_one"]], 1L)
  expect_equal(hc3[["n_leverage_near_one"]], 1L)
  expect_equal(sqrt(hc2[["Vcov_hat"]][1, 1]), sqrt(0.09 * 3 / 0.7))
  expect_equal(sqrt(hc3[["Vcov_hat"]][1, 1]), sqrt(0.09 * 3 / 0.49))

  # What the same inputs gave before the guard, computed here rather than
  # recorded: HC2 was NaN throughout, and HC3 was finite, silent, and four times
  # too large, the offending row supplying 94% of the variance.
  expect_true(suppressWarnings(is.nan(sqrt(sum(0.09 * as.vector(X)^2 / (1 - h))))))
  expect_equal(sqrt(sum(0.09 * as.vector(X)^2 / (1 - h)^2)), 3.0904725, tolerance = 1e-7)
  expect_gt(3.0904725 / sqrt(hc3[["Vcov_hat"]][1, 1]), 4)

  # se_types that never read leverage are untouched and report no count.
  for (ty in c("HC0", "HC1", "classical")) {
    expect_equal(z_variance(ty)[["n_leverage_near_one"]], 0L,
                 label = paste(ty, "leverage count"))
  }

  # An observation just below 1 is in the same set. At h = 1 - 5e-9 a clamp on
  # the sign of 1 - h would keep the row and its term, inflated by 2e8, would
  # dominate the meat while the count and the NA rule, both tolerant, said the
  # row was gone. One set: the row is discarded, counted, and the variance is
  # the three-row answer to the digit.
  x4 <- sqrt((1 - 5e-9) / 0.3)
  X_near <- matrix(c(1, 1, 1, x4), ncol = 1)
  h_near <- 0.3 * as.vector(X_near)^2
  expect_lt(h_near[4], 1)
  expect_gt(h_near[4], 1 - sqrt(.Machine$double.eps))
  for (ty in c("HC2", "HC3")) {
    v <- estimatr:::lm_variance(
      X = X_near, Xunweighted = NULL, XtX_inv = M, ei = ei, weight_mean = 1,
      cluster = NULL, J = 0L, ci = TRUE, se_type = ty,
      fe_rank = 0L, fe_leverage = NULL, n_eff = -1L
    )
    expect_equal(v[["n_leverage_near_one"]], 1L, label = paste(ty, "near-1 count"))
    expect_equal(sqrt(v[["Vcov_hat"]][1, 1]),
                 sqrt(0.09 * 3 / if (ty == "HC2") 0.7 else 0.49),
                 label = paste(ty, "near-1 variance"))
    expect_gt(v[["var_not_estimable"]][1], sqrt(.Machine$double.eps))
  }
})

# These designs are rank deficient, so a collinearity message fires on every fit
# regardless of se_type. Only the leverage warning is of interest here, so fits
# are run through this rather than through expect_silent().
fit_warnings <- function(expr) {
  ws <- character(0)
  ms <- character(0)
  val <- withCallingHandlers(
    expr,
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      ms <<- c(ms, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(fit = val, leverage_warning = any(grepl("leverage", ws, fixed = TRUE)))
}

# Leverage above 1 is a floating-point outcome, so it is asserted rather than
# assumed: if a platform's solver returns max(h) <= 1 for this design, the
# condition under test is absent and the guard has nothing to do.
lev_above_one <- function(fml, data) {
  X <- model.matrix(fml, data)
  fit <- estimatr:::lm_solver(X, matrix(data[[all.vars(fml)[1]]], ncol = 1), TRUE)
  keep <- !is.na(fit$beta_hat)
  Xk <- X[, keep, drop = FALSE]
  h <- rowSums((Xk %*% fit$XtX_inv) * Xk)
  list(any = any(1 - h < 0), max = max(h), h = h)
}

test_that("#395: HC2 and HC3 both warn, and neither returns NaN, above leverage 1", {
  set.seed(7)
  N <- 50
  d <- data.frame(x = sample(1:40, N, TRUE), Z = sample(0:1, N, TRUE))
  d$Y <- 0.1 * d$Z + d$x + rnorm(N)
  fml <- Y ~ Z * as.factor(x)

  lev <- lev_above_one(fml, d)
  skip_if_not(lev$any, "this platform's solver does not put any leverage above 1")
  expect_gt(lev$max, 1)

  # Before the guard HC2 was NaN here and HC3 was finite and silent. The
  # asymmetry between them was the defect; both now warn and both answer.
  for (ty in c("HC2", "HC3")) {
    m <- fit_warnings(lm_robust(fml, data = d, se_type = ty))
    expect_true(m$leverage_warning, label = paste(ty, "leverage warning"))
    expect_false(is.nan(m$fit$std.error[["Z"]]), label = paste(ty, "std.error is NaN"))
  }

  # The se_types that never touch leverage neither warn nor change.
  for (ty in c("HC0", "HC1", "classical")) {
    mm <- fit_warnings(lm_robust(fml, data = d, se_type = ty))
    expect_false(mm$leverage_warning, label = paste(ty, "leverage warning"))
  }
})

test_that("#395: the leverage warning counts the observations it dropped", {
  set.seed(7)
  N <- 50
  d <- data.frame(x = sample(1:40, N, TRUE), Z = sample(0:1, N, TRUE))
  d$Y <- 0.1 * d$Z + d$x + rnorm(N)
  fml <- Y ~ Z * as.factor(x)
  skip_if_not(lev_above_one(fml, d)$any, "no leverage above 1 on this platform")

  # Nesting expect_message() would pin the number of warnings as well as their
  # content, which is what broke the first #395 test on all five CI platforms
  # and on none locally. Collect them and read the leverage one out.
  ws <- character(0)
  ms <- character(0)
  fit <- withCallingHandlers(
    lm_robust(fml, data = d, se_type = "HC2"),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      ms <<- c(ms, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("collinear", ms)))
  lev <- grep("computed leverage at or near 1", ws, value = TRUE)
  expect_length(lev, 1)

  # The number in the message is the count the C++ made, and the reference is
  # the same criterion applied to a hat vector computed outside it. This design
  # has more than one such observation, so the plural branch of the message is
  # exercised here and the singular branch in the exactly saturated test above.
  expect_match(lev, "^[0-9]+ observations have ")
  n_ref <- sum(lev_above_one(fml, d)$h > 1 - sqrt(.Machine$double.eps))
  expect_equal(as.integer(sub(" .*$", "", lev)), n_ref)
  expect_equal(fit$n_leverage_near_one, n_ref)
  # It is a warning, not a message, because some coefficient is NA for it.
  expect_true(any(is.na(fit$std.error) & !is.na(fit$coefficients)))
})

test_that("#395: CR2 has no analogous hole -- degeneracy goes through its clamp", {
  # CR2 never forms 1 - h_ii. It eigendecomposes
  # (I - H) - H' + Xo MUWTWUM Xo' per cluster and keeps 1/sqrt(eigenvalue) only
  # above 1e-12, so a degenerate cluster contributes 0 rather than a negative or
  # a sign-flipped term. Cluster 11 below is a singleton carrying its own factor
  # level, which is fitted exactly.
  set.seed(11)
  d <- data.frame(g = factor(c(rep("a", 10), rep("b", 10), "c")),
                  Z = c(rep(0:1, 5), rep(0:1, 5), 1))
  d$Y <- rnorm(21) + as.numeric(d$g)
  d$cl <- c(rep(1:5, 2), rep(6:10, 2), 11)

  X <- model.matrix(Y ~ Z + g, d)
  M <- solve(crossprod(X))
  MUWTWUM <- M %*% crossprod(X) %*% M
  block_eigen <- function(cl) {
    ix <- which(d$cl == cl)
    Xb <- X[ix, , drop = FALSE]
    H <- Xb %*% M %*% t(Xb)
    A <- (diag(length(ix)) - H) - t(H) + Xb %*% MUWTWUM %*% t(Xb)
    min(eigen(A, symmetric = TRUE)$values)
  }
  expect_lte(block_eigen(11), 1e-12)     # the clamp fires
  expect_gt(min(vapply(1:10, block_eigen, numeric(1))), 1e-12)

  m <- lm_robust(Y ~ Z + g, data = d, clusters = cl, se_type = "CR2")
  expect_true(is.finite(m$std.error[["Z"]]))
  expect_gt(m$std.error[["Z"]], 0)
})

test_that("a NaN standard error never arrives without a reason attached", {
  # Every NaN source in the variance code is trapped: the leverage set goes
  # through the isfinite trap, and CR2's eigenvalue clamp contributes 0 rather
  # than a negative term. The one way a NaN standard error still arrives is a
  # negative variance diagonal on a design close enough to singular for the
  # sandwich to lose a difference to rounding, and lm_robust_fit() warns for
  # that with its own diagnosis. A search over roughly 1,600 designs --
  # ill-conditioned to 1e-14, columns spanning 1e12 in scale, weights spanning
  # 1e16, 3 to 10 clusters, weighted and not -- produced no NaN by any other
  # route. What is asserted, on the design that gets closest, is that a NaN
  # never comes back as R's bare "NaNs produced", which names neither the fit
  # nor the reason, and that when one does come back the negative-variance
  # warning is the one attached to it.
  set.seed(7)
  N <- 50
  dn <- data.frame(x = sample(1:40, N, TRUE), Z = sample(0:1, N, TRUE))
  dn$Y <- 0.1 * dn$Z + dn$x + rnorm(N)
  for (st in c("HC2", "HC3")) {
    ws <- character(0)
    fit <- withCallingHandlers(
      suppressMessages(lm_lin(Y ~ Z, covariates = ~ as.factor(x), data = dn, se_type = st)),
      warning = function(w) {
        ws <<- c(ws, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_false(any(grepl("NaNs produced", ws, fixed = TRUE)),
                 label = paste(st, "bare NaN warning"))
    if (any(is.nan(fit$std.error))) {
      expect_true(any(grepl("came out negative", ws)),
                  label = paste(st, "NaN is explained"))
    }
  }
})

test_that("absorbed group effects survive a dropped regressor", {
  # Named on its own rather than left to the surface walk, so a failure says
  # which field. `absorbed_group_effects()` formed each group effect as the
  # fitted value minus the row's regressors times the coefficient vector, and
  # that vector carries an NA wherever a column went, so every group came back
  # NA on any rank-deficient fit while the coefficients themselves were right.
  # Present in the released 2.0.0, and unlike the F statistic it does not
  # depend on where the dropped column sits.
  reduced <- lm_robust(y ~ x1 + x2, data = d, fixed_effects = ~ g, se_type = "HC1")
  for (pos in list(y ~ x1 + g_level + x2, y ~ x1 + x2 + g_level)) {
    expect_message(full <- lm_robust(pos, data = d, fixed_effects = ~ g,
                                     se_type = "HC1"),
                   "returned as NA: g_level")
    expect_false(anyNA(full$fixed_effects))
    expect_equal(full$fixed_effects, reduced$fixed_effects, tolerance = DEG_TOL)
  }
})

test_that("#395: a singleton dummy's own standard error is NA, and only its own", {
  # The other half of the #395 clamp. Zeroing a leverage-1 observation's meat
  # term is free for every coefficient that observation carries no information
  # about, and Frisch-Waugh-Lovell says a singleton dummy's neighbours are
  # exactly that. Its own coefficient is the exception: its whole row and
  # column of the meat is zeroed, so 2.0.0 assembled that variance out of rows
  # that say nothing about it and returned a third of the classical standard
  # error, with a p-value and an interval, on a real fit in the reproduction
  # corpus. `sandwich` returns NaN for the entire fit here and 1.0.6 did too,
  # so the number was new in 2.0.0 and wrong; the eighteen it made estimable
  # alongside it were right.
  set.seed(343)
  n <- 60
  d <- data.frame(
    y = rnorm(n),
    x = rnorm(n),
    g = c("solo", sample(c("a", "b", "c"), n - 1, replace = TRUE))
  )

  expect_warning(fit <- lm_robust(y ~ x + g, data = d), "NA for gsolo")

  # The singleton alone loses its standard error, and keeps its estimate.
  expect_true(is.na(fit$std.error[["gsolo"]]))
  expect_true(is.na(fit$p.value[["gsolo"]]))
  expect_true(is.na(fit$conf.low[["gsolo"]]))
  expect_false(is.na(fit$coefficients[["gsolo"]]))
  expect_equal(sum(is.na(fit$std.error)), 1)

  # Every other standard error is the one the design without the singleton
  # gives, which is the property that makes dropping the observation correct.
  reduced <- lm_robust(y ~ x + g, data = d[-1, ])
  shared <- c("(Intercept)", "x", "gb", "gc")
  expect_equal(fit$std.error[shared], reduced$std.error[shared], tolerance = DEG_TOL)
  expect_equal(fit$coefficients[shared], reduced$coefficients[shared], tolerance = DEG_TOL)

  # HC3 reaches the clamp by the same route and must answer the same way.
  expect_warning(fit3 <- lm_robust(y ~ x + g, data = d, se_type = "HC3"),
                 "NA for gsolo")
  expect_true(is.na(fit3$std.error[["gsolo"]]))
  expect_equal(sum(is.na(fit3$std.error)), 1)

  # A design with no singleton is untouched: the guard must not fire on the
  # ordinary case it sits in front of.
  expect_silent(clean <- lm_robust(y ~ x + g, data = d[-1, ]))
  expect_false(anyNA(clean$std.error))
})

test_that("#395: the singleton rule holds under weights", {
  # Weights change both the leverage and the meat, and the clamp is applied to
  # the weighted design, so the rule that the singleton alone loses its
  # standard error has to be shown here rather than inferred from the
  # unweighted fit above.
  set.seed(343)
  n <- 60
  d <- data.frame(
    y = rnorm(n),
    x = rnorm(n),
    w = runif(n, 0.5, 2),
    g = c("solo", sample(c("a", "b", "c"), n - 1, replace = TRUE))
  )
  d_reduced <- d[-1, ]

  expect_warning(fit <- lm_robust(y ~ x + g, data = d, weights = w),
                 "NA for gsolo")
  expect_true(is.na(fit$std.error[["gsolo"]]))
  expect_false(is.na(fit$coefficients[["gsolo"]]))
  expect_equal(sum(is.na(fit$std.error)), 1)

  # The neighbours keep the weighted design's standard errors without the
  # singleton row, which is the property that makes discarding it correct.
  reduced <- lm_robust(y ~ x + g, data = d_reduced, weights = w)
  shared <- c("(Intercept)", "x", "gb", "gc")
  expect_equal(fit$std.error[shared], reduced$std.error[shared], tolerance = DEG_TOL)
  expect_equal(fit$coefficients[shared], reduced$coefficients[shared], tolerance = DEG_TOL)

  expect_warning(
    fit3 <- lm_robust(y ~ x + g, data = d, weights = w, se_type = "HC3"),
    "NA for gsolo"
  )
  expect_true(is.na(fit3$std.error[["gsolo"]]))
  expect_equal(sum(is.na(fit3$std.error)), 1)
})

test_that("#395: a multivariate fit carries the rule into every outcome block", {
  # The design is shared across outcomes, so lm_variance computes the
  # non-estimable set once and copies it into each of the ny coefficient
  # blocks. The copy is a loop over m * r + j in the C++ that nothing read
  # until this test, and a fit with two outcomes is the only thing that does.
  set.seed(343)
  n <- 60
  d <- data.frame(
    y = rnorm(n),
    y2 = rnorm(n),
    x = rnorm(n),
    g = c("solo", sample(c("a", "b", "c"), n - 1, replace = TRUE))
  )

  expect_warning(fit <- lm_robust(cbind(y, y2) ~ x + g, data = d),
                 "NA for gsolo")
  expect_equal(dim(fit$std.error), c(5L, 2L))
  expect_true(all(is.na(fit$std.error["gsolo", ])))
  expect_equal(sum(is.na(fit$std.error)), 2)
  expect_false(anyNA(fit$coefficients))

  # Each outcome's column is the univariate fit, NA included.
  expect_warning(fy <- lm_robust(y ~ x + g, data = d), "NA for gsolo")
  expect_warning(fy2 <- lm_robust(y2 ~ x + g, data = d), "NA for gsolo")
  expect_equal(unname(fit$std.error[, "y"]), unname(fy$std.error),
               tolerance = DEG_TOL)
  expect_equal(unname(fit$std.error[, "y2"]), unname(fy2$std.error),
               tolerance = DEG_TOL)

  # The warning names the coefficient once rather than once per outcome, which
  # is what the collinear-drop message already does.
  msg <- tryCatch(lm_robust(cbind(y, y2) ~ x + g, data = d),
                  warning = conditionMessage)
  expect_false(grepl("gsolo, gsolo", msg, fixed = TRUE))
})

test_that("#395: lm_lin's centring makes the intercept non-estimable too", {
  # Which coefficients a full-leverage observation alone identifies is a claim
  # about coefficients as written, so it moves with the parametrisation.
  # lm_lin centres its covariates at the grand mean, and the singleton moves
  # that mean, so the intercept joins the singleton's own centred dummy. The
  # treatment effect, which is what the estimator is for, is untouched.
  set.seed(343)
  n <- 60
  d <- data.frame(
    y = rnorm(n),
    x = rnorm(n),
    z = rbinom(n, 1, 0.5),
    g = c("solo", sample(c("a", "b", "c"), n - 1, replace = TRUE))
  )

  expect_warning(
    expect_message(fit <- lm_lin(y ~ z, covariates = ~ x + g, data = d),
                   "collinear"),
    "NA for \\(Intercept\\), gsolo_c"
  )
  expect_true(is.na(fit$std.error[["(Intercept)"]]))
  expect_true(is.na(fit$std.error[["gsolo_c"]]))
  expect_false(is.na(fit$std.error[["z"]]))

  # The singleton sits in one treatment arm, so its interaction is collinear
  # and the column is dropped. That third NA is the collinear rule's, not this
  # one's, and it is the only NA coefficient.
  expect_true(is.na(fit$coefficients[["z:gsolo_c"]]))
  expect_equal(sum(is.na(fit$coefficients)), 1)
  expect_equal(sum(is.na(fit$std.error)), 3)

  # Every coefficient the singleton carries no information about keeps its
  # standard error. The criterion is a share of the classical variance, and on
  # this design it separates 8e-3 and 9e-1 from 1e-31 and below.
  finite <- c("z", "x_c", "gb_c", "gc_c", "z:x_c", "z:gb_c", "z:gc_c")
  expect_false(anyNA(fit$std.error[finite]))
})

test_that("a rank-deficient fit is reported once, at the fit, by name", {
  # The fit names the dropped column. tidy() and summary() used to message the
  # count again, so a fit inside a tidy() pipeline announced one event twice;
  # stats::lm() says it once, in the printed summary, and so does this package
  # now. The printed count is pinned in test_methods.R.
  expect_message(
    one <- lm_robust(mpg ~ hp + I(hp * 2), data = mtcars),
    "collinear with other regressors and were dropped, and are returned as NA: I\\(hp \\* 2\\)"
  )
  expect_true(is.na(coef(one)[["I(hp * 2)"]]))
  expect_no_message(tidy(one))
  expect_no_message(summary(one))
  expect_no_message(tidy(suppressMessages(
    lm_robust(mpg ~ hp + I(hp * 2) + cyl + I(cyl * 3), data = mtcars)
  )))
})
