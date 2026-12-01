# A fit stores no model frame: model.frame(), model.matrix(), hatvalues(), and
# the sandwich methods rebuild it from the call. If the data the call names has
# been edited since, the rebuild is another model's data, and before the guard
# in rebuild_model_data() sandwich::vcovHC() returned its variance without a
# word. Every edit that changes what a generic would return must be refused,
# and an edit to a variable the fit never read must not be.

stale_data <- function() {
  set.seed(343)
  d <- data.frame(
    y = rnorm(60), x = rnorm(60), z = rbinom(60, 1, 0.5), v = rnorm(60),
    g = factor(rep(1:6, 10)), w = runif(60), unused = rnorm(60)
  )
  d$y[3] <- NA
  d$w[7] <- 0
  d$d <- d$z + rnorm(60)
  d
}

stale_fits <- list(
  lm = quote(lm_robust(y ~ x + z, d)),
  weighted = quote(lm_robust(y ~ x, d, weights = w)),
  clustered = quote(lm_robust(y ~ x * z, d, clusters = g)),
  fe = quote(lm_robust(y ~ x, d, fixed_effects = ~g, weights = w)),
  fe_two_way = quote(lm_robust(y ~ x, d, fixed_effects = ~ g + z)),
  lin = quote(lm_lin(y ~ z, ~x, d)),
  iv = quote(iv_robust(y ~ d + x | v + z + x, d, weights = w)),
  iv_fe = quote(iv_robust(y ~ d | z + v, d, fixed_effects = ~g)),
  lh = quote(lh_robust(y ~ x + z, data = d, linear_hypothesis = "x = z"))
)

stale_generics <- list(
  model.frame = function(f) model.frame(f),
  model.matrix = function(f) model.matrix(f),
  hatvalues = function(f) hatvalues(f),
  estfun = function(f) sandwich::estfun(f),
  bread = function(f) sandwich::bread(f),
  vcovHC = function(f) sandwich::vcovHC(f)
)

# Each edit names the fits whose data it changes; on the others it touches a
# variable the fit did not read, and the generics must still answer.
stale_edits <- list(
  regressor_rescaled = list(
    edit = function(d) { d$x <- d$x * 10; d$d <- d$d * 10; d },
    fits = names(stale_fits), says = "regressors"
  ),
  outcome_changed = list(
    edit = function(d) { d$y[10] <- d$y[10] + 1; d },
    fits = names(stale_fits), says = "outcome"
  ),
  rows_removed = list(
    edit = function(d) d[1:40, ],
    fits = names(stale_fits), says = "39 rows where the fit used 59"
  ),
  rows_reordered = list(
    edit = function(d) d[rev(seq_len(nrow(d))), ],
    fits = names(stale_fits), says = "outcome"
  ),
  weights_changed = list(
    edit = function(d) { d$w <- d$w * 2; d },
    fits = c("weighted", "fe", "iv"), says = "weights"
  ),
  fixed_effect_changed = list(
    edit = function(d) { d$g <- factor(rep(1:10, 6)); d },
    fits = c("fe", "fe_two_way", "iv_fe"), says = "fixed effects"
  ),
  instrument_changed = list(
    edit = function(d) { d$v <- rev(d$v); d },
    fits = c("iv", "iv_fe"), says = "instruments"
  ),
  unused_changed = list(
    edit = function(d) { d$unused <- 0; d },
    fits = character(0), says = NA
  )
)

test_that("the generics answer while the data is what the fit used", {
  for (fit_name in names(stale_fits)) {
    d <- stale_data()
    fit <- suppressMessages(eval(stale_fits[[fit_name]]))
    for (generic in names(stale_generics)) {
      expect_error(stale_generics[[generic]](fit), NA, label = paste(fit_name, generic))
    }
  }
})

test_that("the generics refuse once the data the call names has been edited", {
  for (edit_name in names(stale_edits)) {
    case <- stale_edits[[edit_name]]
    for (fit_name in names(stale_fits)) {
      d <- stale_data()
      fit <- suppressMessages(eval(stale_fits[[fit_name]]))
      d <- case$edit(d)
      for (generic in names(stale_generics)) {
        label <- paste(edit_name, fit_name, generic)
        if (fit_name %in% case$fits) {
          expect_error(stale_generics[[generic]](fit), "has changed since the fit", label = label)
          expect_error(stale_generics[[generic]](fit), case$says, fixed = TRUE, label = label)
        } else {
          expect_error(stale_generics[[generic]](fit), NA, label = label)
        }
      }
    }
  }
})

test_that("a stale design no longer gives sandwich a different model's variance", {
  d <- stale_data()
  fit <- lm_robust(y ~ x, data = d, se_type = "HC2")
  expect_equal(sandwich::vcovHC(fit, type = "HC2"), vcov(fit), ignore_attr = TRUE)
  d$x <- d$x * 10
  expect_error(sandwich::vcovHC(fit, type = "HC2"), "`d` now gives different regressors")
  # The fit's own numbers never depended on the data still being there.
  expect_equal(nobs(fit), 59)
  expect_error(predict(fit, newdata = data.frame(x = 1)), NA)
})

test_that("a fit made inside a function is checked against that function's data", {
  make <- function() {
    d <- stale_data()
    lm_robust(y ~ x, data = d)
  }
  d <- stale_data()[1:10, ]
  expect_equal(nrow(model.frame(make())), 59)
})
