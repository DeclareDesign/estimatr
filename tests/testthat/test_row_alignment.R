library(estimatr)

# Everything that carries one value per unit has to lose the same rows as the
# data when rows are dropped, and move with them when they are reordered.
#
# Two relations check that without a reference implementation. A fit on data
# with missing outcomes equals the fit on the same data with those rows removed
# beforehand and every per-unit input cut to match. A fit on shuffled data,
# with every per-unit input shuffled the same way, equals the unshuffled fit.
# Each case passes its per-unit inputs from outside `data`, through `E`, since
# a column of `data` is aligned by construction and an outside vector is not.
#
# Three defects of this kind preceded this file: the declaration path paired
# units with other units' probabilities when the variables came from the
# calling environment; a one-column matrix in the model frame lost its shape
# when rows were dropped (#430); and the matrix, data frame, and vector forms
# of `condition_prs` were never subset at all (#431). The model-frame
# estimators passed every case here on their first run, because the model
# frame does the alignment. `condition_prs` is the one per-unit input that does
# not go through it.

skip_if_not_installed("randomizr")
skip_if_not_installed("sandwich")

set.seed(343)
n <- 48
d <- data.frame(
  x = rnorm(n), x2 = rnorm(n), zz = rnorm(n),
  w = runif(n, 0.5, 2),
  cl = rep(1:12, each = 4),
  bl = rep(1:4, each = 12),
  fe = sample(letters[1:5], n, TRUE)
)
d$z <- rep(c(0, 1), length.out = n)
d$z3 <- rep(c(0, 1, 2), length.out = n)
d$zc <- rep(c(0, 1), each = 4, length.out = n)
d$xi <- d$x + d$zz
d$y <- d$x + d$z + rnorm(n)

p1 <- seq(0.3, 0.7, length.out = n)
E <- list(
  w = d$w, cl = d$cl, bl = d$bl, fe = d$fe, keep = d$x > -1.5, p = p1,
  pmat = cbind(`0` = 1 - p1, `1` = p1),
  pmv = cbind(`0` = 0.2 + 0.3 * (d$x > 0), `1` = 0.5 - 0.1 * (d$x > 0))
)
E$pdf <- as.data.frame(E$pmat)

sub_E <- function(E, i) {
  lapply(E, function(v) if (is.null(dim(v))) v[i] else v[i, , drop = FALSE])
}

dropped <- c(3, 17, 22, 40)
dn <- d
dn$y[dropped] <- NA
kept <- setdiff(seq_len(n), dropped)
perm <- sample(n)

cases <- list(
  lmr_data_columns = function(dat, E) lm_robust(y ~ x, data = dat, weights = w, clusters = cl, se_type = "CR2"),
  lmr_weights_clusters = function(dat, E) lm_robust(y ~ x, data = dat, weights = E$w, clusters = E$cl, se_type = "CR2"),
  lmr_weights_HC2 = function(dat, E) lm_robust(y ~ x, data = dat, weights = E$w),
  lmr_fe = function(dat, E) lm_robust(y ~ x, data = dat, fixed_effects = ~ fe, clusters = E$cl, se_type = "CR2"),
  lmr_fe_vector = function(dat, E) suppressWarnings(lm_robust(y ~ x, data = dat, fixed_effects = E$fe)),
  lmr_poly = function(dat, E) lm_robust(y ~ poly(x, 2, raw = TRUE), data = dat),
  lmr_one_column_matrix = function(dat, E) lm_robust(y ~ as.matrix(x) + x2, data = dat),
  lmr_no_data = function(dat, E) with(dat, lm_robust(y ~ x, weights = E$w, clusters = E$cl)),
  lmr_subset = function(dat, E) lm_robust(y ~ x, data = dat, subset = E$keep, weights = E$w),
  lin_data_columns = function(dat, E) lm_lin(y ~ z, covariates = ~ x + x2, data = dat, clusters = cl),
  lin_weights_clusters = function(dat, E) lm_lin(y ~ z, covariates = ~ x, data = dat, weights = E$w, clusters = E$cl),
  lin_subset = function(dat, E) lm_lin(y ~ z, covariates = ~ x, data = dat, subset = E$keep),
  iv_data_columns = function(dat, E) iv_robust(y ~ xi | zz, data = dat, weights = w, clusters = cl),
  iv_weights_clusters = function(dat, E) iv_robust(y ~ xi | zz, data = dat, weights = E$w, clusters = E$cl),
  iv_fe = function(dat, E) iv_robust(y ~ xi | zz, data = dat, fixed_effects = ~ fe, weights = E$w),
  iv_diagnostics = function(dat, E) iv_robust(y ~ xi | zz, data = dat, weights = E$w, diagnostics = TRUE),
  dim_blocks = function(dat, E) difference_in_means(y ~ z, data = dat, blocks = E$bl),
  dim_clusters = function(dat, E) difference_in_means(y ~ zc, data = dat, clusters = E$cl),
  dim_weights = function(dat, E) difference_in_means(y ~ z, data = dat, weights = E$w),
  dim_subset = function(dat, E) difference_in_means(y ~ z, data = dat, subset = E$keep),
  dim_three_arms = function(dat, E) difference_in_means(y ~ z3, data = dat, weights = E$w, condition1 = 0, condition2 = 2),
  ht_named = function(dat, E) horvitz_thompson(y ~ z, data = dat, condition_prs = c(`0` = 0.5, `1` = 0.5)),
  ht_vector = function(dat, E) horvitz_thompson(y ~ z, data = dat, condition_prs = E$p),
  ht_matrix = function(dat, E) horvitz_thompson(y ~ z, data = dat, condition_prs = E$pmat),
  ht_data_frame = function(dat, E) horvitz_thompson(y ~ z, data = dat, condition_prs = E$pdf),
  ht_matrix_no_data = function(dat, E) with(dat, horvitz_thompson(y ~ z, condition_prs = E$pmat)),
  ht_three_arms = function(dat, E) horvitz_thompson(y ~ z3, data = dat, condition_prs = E$pmv, condition1 = 0, condition2 = 1),
  ht_data_column = function(dat, E) horvitz_thompson(y ~ z, data = transform(dat, pcol = E$p), condition_prs = pcol)
)

# A declaration re-made on fewer rows is a different design, so these are
# checked for reordering only.
declaration_cases <- list(
  ht_declaration_simple = function(dat, E) horvitz_thompson(y ~ z, data = dat, condition_prs = randomizr::declare_ra(N = nrow(dat), prob = 0.5, simple = TRUE)),
  ht_declaration_blocked = function(dat, E) horvitz_thompson(y ~ z, data = dat, condition_prs = randomizr::declare_ra(blocks = E$bl)),
  ht_declaration_clustered = function(dat, E) horvitz_thompson(y ~ zc, data = dat, condition_prs = randomizr::declare_ra(clusters = E$cl))
)

inference <- function(fit) {
  c(unname(fit$coefficients), unname(fit$std.error), fit$nobs)
}

# The per-row outputs of the regression fits, in the order of the rows fitted.
# estimatr's methods are called by name: clubSandwich registers its own
# model.frame() and residuals() for these classes, and an earlier test file
# loads it.
rows_of <- function(fit) {
  if (!inherits(fit, "lm_robust")) return(NULL)
  list(
    fitted = unname(as.matrix(fit$fitted.values))[, 1],
    residuals = unname(as.matrix(fit$residuals))[, 1],
    hatvalues = unname(hatvalues(fit)),
    estfun = unname(sandwich::estfun(fit))[, 1],
    model_frame = unname(as.matrix(estimatr:::model.frame.lm_robust(fit)[[2]]))[, 1],
    weights = unname(weights(fit))
  )
}

expect_same_rows <- function(fit, ref, label, idx = NULL) {
  got <- rows_of(fit)
  want <- rows_of(ref)
  for (k in names(got)) {
    w <- want[[k]]
    if (!is.null(idx)) w <- w[idx]
    expect_equal(got[[k]], w, tolerance = 1e-9, label = paste(label, k))
  }
}

test_that("dropping rows for missing values drops the same rows of every per-unit input", {
  for (nm in names(cases)) {
    fit <- suppressWarnings(cases[[nm]](dn, E))
    ref <- suppressWarnings(cases[[nm]](d[kept, ], sub_E(E, kept)))
    expect_equal(inference(fit), inference(ref), tolerance = 1e-9, label = nm)
    expect_same_rows(fit, ref, nm)
  }
})

test_that("reordering the rows with every per-unit input changes nothing", {
  for (nm in c(names(cases), names(declaration_cases))) {
    f <- c(cases, declaration_cases)[[nm]]
    base <- suppressWarnings(f(dn, E))
    fit <- suppressWarnings(f(dn[perm, ], sub_E(E, perm)))
    expect_equal(inference(fit), inference(base), tolerance = 1e-9, label = nm)
    fitted_rows <- if (grepl("subset", nm)) intersect(kept, which(E$keep)) else kept
    expect_same_rows(fit, base, nm, match(perm[perm %in% fitted_rows], fitted_rows))
  }
})

test_that("a three-arm difference in means equals the fit on the two arms' rows", {
  arms <- intersect(which(d$z3 %in% c(0, 2)), kept)
  expect_equal(
    inference(cases$dim_three_arms(dn, E)),
    inference(cases$dim_three_arms(d[arms, ], sub_E(E, arms))),
    tolerance = 1e-9
  )
})
