library(estimatr)

skip_if_not_installed("randomizr")

dat <- ref_data_ht()
N <- nrow(dat)

# ---- helpers ----

# Compare our HT to the recorded estimatr 1.0.6 answer for designs estimatr
# supports (all 2-arm designs). The assignment vector comes out of the fixture
# rather than being redrawn, so the comparison does not depend on how much RNG
# the rest of this file has consumed before reaching a given test.
ht_check <- function(key, decl, dat, ...) {
  me <- ref(key)
  dat$Z <- me$Z
  mz <- horvitz_thompson(y ~ Z, data = dat, condition_prs = decl, ...)
  list(mz = mz, me = me)
}

# ---- estimate identity across all supported designs ----

test_that("HT simple: estimate and SE identical to estimatr", {
  decl <- randomizr::declare_ra(N = N, prob = 0.4, simple = TRUE)
  r <- ht_check("ht_simple", decl, dat)
  expect_equal(r$mz$coefficients[[1]], r$me$coefficients[[1]], tolerance = REF_TOL)
  expect_equal(r$mz$std.error[[1]],    r$me$std.error[[1]],    tolerance = REF_TOL)
})

test_that("HT complete: estimate and SE identical to estimatr", {
  decl <- randomizr::declare_ra(N = N, m = 16)
  r <- ht_check("ht_complete", decl, dat)
  expect_equal(r$mz$coefficients[[1]], r$me$coefficients[[1]], tolerance = REF_TOL)
  expect_equal(r$mz$std.error[[1]],    r$me$std.error[[1]],    tolerance = REF_TOL)
})

test_that("HT blocked: estimate and SE identical to estimatr", {
  dat$bl <- rep(1:4, each = 10)
  decl <- randomizr::declare_ra(N = N, blocks = dat$bl)
  r <- ht_check("ht_blocked", decl, dat)
  expect_equal(r$mz$coefficients[[1]], r$me$coefficients[[1]], tolerance = REF_TOL)
  expect_equal(r$mz$std.error[[1]],    r$me$std.error[[1]],    tolerance = REF_TOL)
})

test_that("HT blocked non-integer k2_b: SE identical to estimatr", {
  # 5 clusters per block (K_b=5, pi=0.5 → non-integer m=2.5)
  dat$bl2 <- rep(1:2, each = 20)
  dat$cl2 <- rep(1:10, each = 4)
  decl <- randomizr::declare_ra(N = N, blocks = dat$bl2, clusters = dat$cl2)
  r <- ht_check("ht_blocked_noninteger", decl, dat)
  expect_equal(r$mz$coefficients[[1]], r$me$coefficients[[1]], tolerance = REF_TOL)
  expect_equal(r$mz$std.error[[1]],    r$me$std.error[[1]],    tolerance = REF_TOL)
})

test_that("HT clustered complete: estimate and SE identical to estimatr", {
  dat$cl <- rep(1:8, each = 5)
  decl <- randomizr::declare_ra(N = N, clusters = dat$cl)
  r <- ht_check("ht_cl_complete", decl, dat)
  expect_equal(r$mz$coefficients[[1]], r$me$coefficients[[1]], tolerance = REF_TOL)
  expect_equal(r$mz$std.error[[1]],    r$me$std.error[[1]],    tolerance = REF_TOL)
})

test_that("HT clustered simple: estimate and SE identical to estimatr", {
  dat$cl <- rep(1:8, each = 5)
  decl <- randomizr::declare_ra(N = N, clusters = dat$cl, simple = TRUE)
  r <- ht_check("ht_cl_simple", decl, dat)
  expect_equal(r$mz$coefficients[[1]], r$me$coefficients[[1]], tolerance = REF_TOL)
  expect_equal(r$mz$std.error[[1]],    r$me$std.error[[1]],    tolerance = REF_TOL)
})

test_that("HT custom permutation: estimate identical to estimatr, SE deliberately larger", {
  # KNOWN DIVERGENCE, asserted from both sides.
  #
  # The point estimate is bit-identical to 1.0.6. The standard error is not,
  # and is not meant to be. This design has 62 pairs of units that can never
  # both be treated and 5 that can never be split across the two conditions.
  # Those pairs contribute terms no design of this shape can identify, and
  # 1.0.6 simply left them out. Dropping them is anti-conservative rather than
  # merely different: enumerating a 5-cluster, m = 2 design gives a mean
  # estimated variance BELOW the true sampling variance on two of four outcome
  # draws (ratios 0.75 and 0.59), where the bounded version is at or above 1
  # every time. 2.0 bounds them by Young's inequality instead, which is why the
  # number here is larger.
  me <- ref("ht_perm")
  decl <- randomizr::declare_ra(permutation_matrix = me$permutation_matrix)
  dat$Z <- me$Z
  mz <- horvitz_thompson(y ~ Z, data = dat, condition_prs = decl)
  expect_equal(mz$coefficients[[1]], me$coefficients[[1]], tolerance = REF_TOL)
  expect_gt(mz$std.error[[1]], me$std.error[[1]])
  expect_equal(me$std.error[[1]], 0.494371, tolerance = 1e-5)
  expect_equal(mz$std.error[[1]] / me$std.error[[1]], 1.132, tolerance = 1e-3)
})

# ---- named scalar probability vector ----

test_that("HT named vector: SE matches estimatr conservative formula", {
  me <- ref("ht_named")
  dat2 <- me$data
  mz <- horvitz_thompson(y ~ Z, data = dat2, condition_prs = c("0" = 0.5, "1" = 0.5))
  expect_equal(mz$coefficients[[1]], me$coefficients[[1]], tolerance = REF_TOL)
  expect_equal(mz$std.error[[1]],    me$std.error[[1]],    tolerance = REF_TOL)
})

# ---- multi-arm (estimatr doesn't support ra_declaration with >2 arms) ----

# Every assignment of 6 units to three arms of two, as a permutation matrix.
# 6!/(2!2!2!) = 90 columns, each equally likely, so this design is exactly
# three-arm complete randomization written out longhand.
three_arm_perms <- function() {
  units <- 1:6
  out <- list()
  for (a in asplit(utils::combn(units, 2), 2)) {
    rest <- setdiff(units, a)
    for (b in asplit(utils::combn(rest, 2), 2)) {
      z <- rep("C", 6L)
      z[a] <- "A"; z[b] <- "B"
      out[[length(out) + 1L]] <- z
    }
  }
  matrix(unlist(out), nrow = 6L)
}

test_that("HT multi-arm: runs and returns class", {
  dat3 <- data.frame(y = rnorm(30))
  decl3 <- randomizr::declare_ra(N = 30, num_arms = 3)
  dat3$Z <- randomizr::conduct_ra(decl3)
  m <- horvitz_thompson(y ~ Z, data = dat3, condition_prs = decl3,
                        condition1 = "T1", condition2 = "T2")
  expect_s3_class(m, "horvitz_thompson")
  expect_false(is.na(m$std.error[[1]]))
  expect_false(is.na(m$coefficients[[1]]))
})

test_that("HT multi-arm: estimate is unbiased over every assignment", {
  # Averaging over all 90 equally likely assignments must recover the true
  # ATE exactly. Dividing by the two-arm count rather than N inflates this
  # by K/2 = 1.5.
  perm <- three_arm_perms()
  set.seed(7)
  po <- data.frame(A = rnorm(6), B = rnorm(6) + 0.8, C = rnorm(6) - 0.3)
  decl <- randomizr::declare_ra(N = 6, conditions = c("A", "B", "C"))

  ests <- vapply(seq_len(ncol(perm)), function(j) {
    z <- perm[, j]
    d <- data.frame(y = po[cbind(seq_len(6), match(z, names(po)))], Z = z)
    horvitz_thompson(y ~ Z, data = d, condition_prs = decl,
                     condition1 = "A", condition2 = "B",
                     ci = FALSE, se_type = "none")$coefficients[[1]]
  }, numeric(1))

  expect_equal(mean(ests), mean(po$B) - mean(po$A), tolerance = 1e-12)
})

test_that("HT multi-arm: analytic variance equals brute-force joint probabilities", {
  # The permutation matrix enumerates the same design, so the O(n^2) custom
  # pathway computes the Young's bound from exact joint probabilities. The
  # closed-form multi-arm coefficients must reproduce it.
  perm <- three_arm_perms()
  decl_complete <- randomizr::declare_ra(N = 6, conditions = c("A", "B", "C"))
  decl_custom <- randomizr::declare_ra(permutation_matrix = perm)

  set.seed(8)
  for (j in c(1L, 17L, 45L, 90L)) {
    d <- data.frame(y = rnorm(6), Z = perm[, j])
    m_analytic <- horvitz_thompson(y ~ Z, data = d, condition_prs = decl_complete,
                                    condition1 = "A", condition2 = "B")
    m_brute <- horvitz_thompson(y ~ Z, data = d, condition_prs = decl_custom,
                                 condition1 = "A", condition2 = "B")
    expect_equal(m_analytic$coefficients[[1]], m_brute$coefficients[[1]],
                 tolerance = 1e-12)
    expect_equal(m_analytic$std.error[[1]], m_brute$std.error[[1]],
                 tolerance = 1e-12)
  }
})

test_that("HT multi-arm blocked: analytic variance equals brute force", {
  # Two blocks of 6, three arms of two within each block. Enumerating the
  # block design means the Cartesian product of the two within-block
  # enumerations, so instead check the defining property: the blocked
  # variance is the sum of the within-block contributions, each of which the
  # previous test has already matched to exact joint probabilities.
  perm <- three_arm_perms()
  bl <- rep(1:2, each = 6)
  decl_blk <- randomizr::declare_ra(blocks = bl, conditions = c("A", "B", "C"))
  set.seed(9)
  z <- c(perm[, 3L], perm[, 40L])
  d <- data.frame(y = rnorm(12), Z = z, bl = bl)
  m_blk <- horvitz_thompson(y ~ Z, data = d, condition_prs = decl_blk,
                             condition1 = "A", condition2 = "B")

  decl_1 <- randomizr::declare_ra(N = 6, conditions = c("A", "B", "C"))
  var_within <- vapply(1:2, function(b) {
    db <- d[d$bl == b, ]
    m <- horvitz_thompson(y ~ Z, data = db, condition_prs = decl_1,
                          condition1 = "A", condition2 = "B")
    m$std.error[[1]]^2 * 6^2      # undo the per-block 1/N^2
  }, numeric(1))

  expect_equal(m_blk$std.error[[1]]^2, sum(var_within) / 12^2, tolerance = 1e-12)
})

test_that("HT multi-arm clustered: runs and uses cluster-level probabilities", {
  cl <- rep(1:6, each = 3)
  decl <- randomizr::declare_ra(clusters = cl, conditions = c("A", "B", "C"))
  set.seed(10)
  d <- data.frame(y = rnorm(18), Z = randomizr::conduct_ra(decl))
  m <- horvitz_thompson(y ~ Z, data = d, condition_prs = decl,
                        condition1 = "A", condition2 = "B")
  expect_false(is.na(m$std.error[[1]]))
  expect_equal(m$nobs, 18)
})

test_that("HT errors when the declaration does not cover the data rows", {
  decl <- randomizr::declare_ra(N = N, m = 16)
  dat$Z <- randomizr::conduct_ra(decl)
  expect_error(
    horvitz_thompson(y ~ Z, data = dat[1:20, ], condition_prs = decl),
    "declares 40 units but the data has 20 rows"
  )
})

# ---- return object structure ----

test_that("HT return object has expected fields", {
  decl <- randomizr::declare_ra(N = N, m = 16)
  dat$Z <- randomizr::conduct_ra(decl)
  m <- horvitz_thompson(y ~ Z, data = dat, condition_prs = decl)
  expect_s3_class(m, "horvitz_thompson")
  for (f in c("coefficients", "std.error", "p.value", "conf.low", "conf.high",
              "df", "nobs", "vcov", "se_type", "condition1", "condition2",
              "outcome", "term")) {
    expect_true(!is.null(m[[f]]), label = paste("field", f, "exists"))
  }
  expect_equal(m$nobs, N)
  expect_equal(m$se_type, "youngs")
})

test_that("HT se_type = 'none' gives NA standard error", {
  decl <- randomizr::declare_ra(N = N, m = 16)
  dat$Z <- randomizr::conduct_ra(decl)
  m <- horvitz_thompson(y ~ Z, data = dat, condition_prs = decl, se_type = "none")
  expect_true(is.na(m$std.error[[1]]))
})

test_that("HT ci = FALSE gives NA p-value and CIs", {
  decl <- randomizr::declare_ra(N = N, m = 16)
  dat$Z <- randomizr::conduct_ra(decl)
  m <- horvitz_thompson(y ~ Z, data = dat, condition_prs = decl, ci = FALSE)
  expect_true(is.na(m$p.value[[1]]))
  expect_true(is.na(m$conf.low[[1]]))
  expect_true(is.na(m$conf.high[[1]]))
})

test_that("HT tidy returns a tibble with expected columns", {
  decl <- randomizr::declare_ra(N = N, m = 16)
  dat$Z <- randomizr::conduct_ra(decl)
  m  <- horvitz_thompson(y ~ Z, data = dat, condition_prs = decl)
  td <- tidy(m)
  expect_s3_class(td, "tbl_df")
  expect_true(all(c("term", "estimate", "std.error", "p.value") %in% names(td)))
})

test_that("HT print shows the estimator", {
  # expect_output() rather than a bare print(), which wrote the table into the
  # middle of every test run's output (review C11).
  set.seed(5)
  decl <- randomizr::declare_ra(N = N, m = 16)
  dat$Z <- randomizr::conduct_ra(decl)
  m <- horvitz_thompson(y ~ Z, data = dat, condition_prs = decl)
  expect_output(print(m), "Horvitz-Thompson estimator")
})

# ---- condition1/condition2 defaults ----

test_that("HT condition defaults to first and second sorted condition", {
  decl <- randomizr::declare_ra(N = N, m = 16)
  dat$Z <- randomizr::conduct_ra(decl)
  m_default <- horvitz_thompson(y ~ Z, data = dat, condition_prs = decl)
  m_explicit <- horvitz_thompson(y ~ Z, data = dat, condition_prs = decl,
                                  condition1 = "0", condition2 = "1")
  expect_equal(m_default$coefficients[[1]], m_explicit$coefficients[[1]])
})

# ---- missing data ----

test_that("HT missing Y: estimate uses the surviving rows only", {
  decl <- randomizr::declare_ra(N = N, m = 16)
  dat$Z <- randomizr::conduct_ra(decl)
  dat_miss <- dat; dat_miss$y[5] <- NA
  m_miss <- horvitz_thompson(y ~ Z, data = dat_miss, condition_prs = decl)

  kept <- setdiff(seq_len(N), 5L)
  pm <- decl$probabilities_matrix
  z_k <- as.character(dat$Z[kept]); y_k <- dat$y[kept]
  t2 <- which(z_k == "1"); t1 <- which(z_k == "0")
  Y2 <- y_k[t2] / pm[kept, 2][t2]
  Y1 <- y_k[t1] / pm[kept, 1][t1]
  expect_equal(m_miss$coefficients[[1]],
               (sum(Y2) - sum(Y1)) / length(kept), tolerance = 1e-12)
  expect_equal(m_miss$nobs, length(kept))
})

test_that("HT missing Y: non-uniform pi uses correct row probabilities", {
  # Blocked design with unequal treatment proportions per block → varying pi.
  # Row 2 (in block 1, pi2=0.3) is dropped; we verify the estimate uses
  # pi=0.3 for block-1 units and pi=0.6 for block-2 units (not shifted rows).
  N2 <- 30
  dat2 <- data.frame(y = rnorm(N2), bl = c(rep(1, 10), rep(2, 20)))
  decl2 <- randomizr::declare_ra(N = N2, blocks = dat2$bl, block_m = c(3, 12))
  dat2$Z <- randomizr::conduct_ra(decl2)
  dat2_miss <- dat2; dat2_miss$y[2] <- NA
  m_miss <- horvitz_thompson(y ~ Z, data = dat2_miss, condition_prs = decl2)
  # Manually compute: use probabilities for rows 1,3,...,30 (skipping row 2)
  pm   <- decl2$probabilities_matrix
  kept <- c(1L, 3:30)
  pi2_k <- pm[kept, 2]; pi1_k <- pm[kept, 1]
  y_k   <- dat2$y[kept]
  z_k   <- as.character(dat2$Z[kept])        # coerce to character for safe comparison
  conds <- sort(unique(z_k))
  t2_k  <- which(z_k == conds[2]); t1_k <- which(z_k == conds[1])
  Y2_k  <- y_k[t2_k] / pi2_k[t2_k]; Y1_k <- y_k[t1_k] / pi1_k[t1_k]
  est_manual <- (sum(Y2_k) - sum(Y1_k)) / length(z_k)
  expect_equal(m_miss$coefficients[[1]], est_manual, tolerance = 1e-10)
})
test_that("a covariate-balanced declaration warns that HT ignores the constraint", {
  # formula, prob_unit and ra_type = "balanced" all arrive in randomizr 2.0.1.
  # A presence guard is not enough: 1.0.1 is installed and has none of them.
  skip_if_not_installed("randomizr", "2.0.1")
  set.seed(451)
  N <- 40L
  x <- rnorm(N)
  p <- rep(0.5, N)

  # Cube-on-X: the design constrains the treated total of x. HT has no joint
  # inclusion probabilities for it and falls back to complete randomization.
  d_form <- randomizr::declare_ra(prob_unit = p, formula = ~ x)
  Z <- randomizr::conduct_ra(d_form)
  Y <- x + rnorm(N)
  expect_warning(
    horvitz_thompson(Y ~ Z, data = data.frame(Y = Y, Z = Z), condition_prs = d_form),
    "balances covariates"
  )

  # Counts only, no formula, one probability: complete randomization, no warning.
  d_flat <- randomizr::declare_ra(prob_unit = p, ra_type = "balanced")
  Z2 <- randomizr::conduct_ra(d_flat)
  expect_silent(
    horvitz_thompson(Y ~ Z, data = data.frame(Y = Y, Z = Z2), condition_prs = d_flat)
  )

  # And the estimate itself is untouched: only the variance uses joint
  # probabilities, so the warning is about the interval, not the point.
  ht <- suppressWarnings(
    horvitz_thompson(Y ~ Z, data = data.frame(Y = Y, Z = Z), condition_prs = d_form)
  )
  manual <- sum(Z * Y / p) / N - sum((1 - Z) * Y / (1 - p)) / N
  expect_equal(unname(ht$coefficients[[1L]]), manual, tolerance = 1e-8)
})


test_that("A6: the declaration is indexed by original row with or without `data`", {
  # surv_idx fell back to post-na.omit positions whenever the variables came
  # from the calling environment, so each surviving unit was paired with
  # another unit's assignment probabilities. Both the estimate and its standard
  # error moved.
  set.seed(9); N_a6 <- 40
  bl_a6 <- rep(1:4, each = 10)
  decl <- randomizr::declare_ra(blocks = bl_a6, block_m = c(2, 4, 6, 8))
  Z_a6 <- randomizr::conduct_ra(decl)
  Y_a6 <- rnorm(N_a6) + Z_a6
  Y_a6[3] <- NA
  dat_a6 <- data.frame(Y_a6 = Y_a6, Z_a6 = Z_a6)

  with_data <- horvitz_thompson(Y_a6 ~ Z_a6, data = dat_a6, condition_prs = decl)
  from_env  <- horvitz_thompson(Y_a6 ~ Z_a6, condition_prs = decl)
  expect_equal(with_data$coefficients, from_env$coefficients)
  expect_equal(with_data$std.error, from_env$std.error)
  expect_equal(with_data$nobs, N_a6 - 1L)

  # the size check applies to the environment route too
  short <- randomizr::declare_ra(N = 30, m = 15)
  expect_error(horvitz_thompson(Y_a6 ~ Z_a6, condition_prs = short),
               "declares 30 units but the data has 40 rows")
})


# ---- ra_custom variance (review B2, C5) ----

test_that("B2: a permutation-matrix design gets a finite, conservative variance", {
  # ht_var_custom() built its coefficients as 1 - pi_i*pi_j/p_ij over the
  # observed pairs only. A pair that can never appear together has p_ij = 0,
  # so the coefficient was -Inf and the whole variance came back NA, silently,
  # on every draw. Those terms are unidentifiable, not missing: they are now
  # bounded by Young's inequality (Aronow and Samii 2013) and estimated from
  # the draws in which each member is the one that appears.
  #
  # The design is small enough to enumerate, so the bound is checked against
  # the true sampling variance rather than against another estimatr code path.
  set.seed(4)
  K <- 5; per <- 2; N_b2 <- K * per
  cl_b2 <- rep(1:K, each = per)
  combos <- utils::combn(K, 2)
  perm <- sapply(seq_len(ncol(combos)),
                 function(j) as.integer(cl_b2 %in% combos[, j]))
  y0 <- rnorm(N_b2); y1 <- y0 + 1 + rnorm(N_b2, sd = 0.5)
  truth <- mean(y1) - mean(y0)

  decl <- randomizr::declare_ra(permutation_matrix = perm)
  est <- se <- numeric(ncol(perm))
  for (j in seq_len(ncol(perm))) {
    Z_b2 <- perm[, j]
    Y_b2 <- ifelse(Z_b2 == 1, y1, y0)
    m <- horvitz_thompson(Y_b2 ~ Z_b2, condition_prs = decl)
    est[j] <- unname(m$coefficients)
    se[j] <- unname(m$std.error)
  }

  expect_true(all(is.finite(se)))          # every one of these was NA
  expect_equal(mean(est), truth)           # every draw is equally likely
  expect_gte(mean(se^2), mean((est - truth)^2))

  # The closed-form clustered declaration knows the structure the permutation
  # matrix only implies, so it is the tighter of the two, never the looser.
  decl_cl <- randomizr::declare_ra(clusters = cl_b2, m = 2)
  for (j in 1:4) {
    Z_b2 <- perm[, j]
    Y_b2 <- ifelse(Z_b2 == 1, y1, y0)
    expect_gte(
      horvitz_thompson(Y_b2 ~ Z_b2, condition_prs = decl)$std.error,
      horvitz_thompson(Y_b2 ~ Z_b2, condition_prs = decl_cl)$std.error
    )
  }
})

test_that("B2: m = 1 leaves every treated pair unobservable and still answers", {
  # With one treated unit no two treated units are ever seen together, so every
  # within-condition-2 pair has p_ij = 0 and the old arithmetic had nothing
  # left to divide by.
  set.seed(21)
  N_m1 <- 6
  perm <- sapply(seq_len(N_m1), function(j) as.integer(seq_len(N_m1) == j))
  y0 <- rnorm(N_m1); y1 <- y0 + 1 + rnorm(N_m1, sd = 0.5)
  decl <- randomizr::declare_ra(permutation_matrix = perm)
  truth <- mean(y1) - mean(y0)

  est <- se <- numeric(N_m1)
  for (j in seq_len(N_m1)) {
    Z_m1 <- perm[, j]
    Y_m1 <- ifelse(Z_m1 == 1, y1, y0)
    m <- horvitz_thompson(Y_m1 ~ Z_m1, condition_prs = decl)
    est[j] <- unname(m$coefficients); se[j] <- unname(m$std.error)
  }
  expect_true(all(is.finite(se)))
  expect_equal(mean(est), truth)
  expect_gte(mean(se^2), mean((est - truth)^2))
})

test_that("C5: the Bernoulli variance equals Young's bound written out by hand", {
  # The multi-arm tests compare two estimatr code paths to each other. This one
  # writes the formula out: for simple randomization at a constant p the bound
  # is (sum(Z y^2/p^2) + sum((1-Z) y^2/(1-p)^2)) / N^2.
  set.seed(5)
  N_c5 <- 40; p <- 0.4
  Z_c5 <- rbinom(N_c5, 1, p)
  Y_c5 <- rnorm(N_c5) + Z_c5
  m <- horvitz_thompson(Y_c5 ~ Z_c5, condition_prs = c(`0` = 1 - p, `1` = p))
  hand <- (sum(Z_c5 * Y_c5^2 / p^2) + sum((1 - Z_c5) * Y_c5^2 / (1 - p)^2)) / N_c5^2
  expect_equal(unname(m$std.error), sqrt(hand))
  expect_equal(unname(m$coefficients),
               (sum(Z_c5 * Y_c5 / p) - sum((1 - Z_c5) * Y_c5 / (1 - p))) / N_c5)
})


test_that("B12: a per-unit probability vector is not read as condition labels", {
  # ht_prs() took any named numeric of length <= 10 for a named scalar vector,
  # so in a study of ten units or fewer a per-unit probability vector was
  # looked up by condition label, every lookup missed, and the call errored --
  # or, with unit names that happened to include the labels, silently gave
  # every unit the wrong probability. What makes it a scalar vector is that its
  # names ARE the condition labels.
  set.seed(3); N_b12 <- 8
  Z_b12 <- rbinom(N_b12, 1, 0.5)
  Y_b12 <- rnorm(N_b12) + Z_b12
  pu <- setNames(seq(0.3, 0.7, length.out = N_b12), paste0("u", seq_len(N_b12)))

  m <- horvitz_thompson(Y_b12 ~ Z_b12, condition_prs = pu)
  hand <- (sum(Z_b12 * Y_b12^2 / pu^2) +
             sum((1 - Z_b12) * Y_b12^2 / (1 - pu)^2)) / N_b12^2
  expect_equal(unname(m$std.error), sqrt(hand))
  expect_equal(unname(m$coefficients),
               (sum(Z_b12 * Y_b12 / pu) -
                  sum((1 - Z_b12) * Y_b12 / (1 - pu))) / N_b12)

  # the named scalar form is unaffected
  ms <- horvitz_thompson(Y_b12 ~ Z_b12, condition_prs = c(`0` = 0.5, `1` = 0.5))
  expect_true(is.finite(ms$std.error))
})

test_that("a factor `clusters` gets the same variance as any other coding", {
  # A 2.0.0 regression, and a silent one. The cluster-level aggregation is
  # tapply(), which groups by a factor's LEVELS rather than by the values
  # present, so every cluster absent from an arm (that is, every control
  # cluster) summed to NA and the whole variance came back NA. The estimate was
  # right, the standard error was NA, and the warning told the user the fault
  # was in their design. A factor `clusters` column is ordinary input.
  set.seed(343)
  N <- 40
  cl_chr <- rep(letters[1:10], each = 4)
  decl_fct <- randomizr::declare_ra(clusters = factor(cl_chr))
  decl_chr <- randomizr::declare_ra(clusters = cl_chr)

  set.seed(11)
  z <- randomizr::conduct_ra(decl_fct)
  d <- data.frame(y = rnorm(N), z = z)

  fct <- horvitz_thompson(y ~ z, data = d, condition_prs = decl_fct)
  chr <- horvitz_thompson(y ~ z, data = d, condition_prs = decl_chr)

  expect_false(is.na(fct$std.error))
  expect_equal(fct$std.error, chr$std.error)
  expect_equal(fct$coefficients, chr$coefficients)

  # Second channel: estimatr 1.0.6 answers this design and never had the bug,
  # so the fix is pinned against it rather than only against the other coding.
  # Both are 1.0.6's answer to fifteen digits.
  expect_equal(unname(fct$coefficients), -0.412037374921812)
  expect_equal(unname(fct$std.error), 0.203241475460181)

  # The same for a blocked-and-clustered declaration, which aggregates to
  # cluster level inside each block and had the same key.
  bl <- rep(1:2, each = 20)
  bdecl_fct <- randomizr::declare_ra(blocks = bl, clusters = factor(cl_chr))
  bdecl_chr <- randomizr::declare_ra(blocks = bl, clusters = cl_chr)
  set.seed(12)
  db <- data.frame(y = rnorm(N), z = randomizr::conduct_ra(bdecl_fct))

  bfct <- horvitz_thompson(y ~ z, data = db, condition_prs = bdecl_fct)
  bchr <- horvitz_thompson(y ~ z, data = db, condition_prs = bdecl_chr)
  expect_false(is.na(bfct$std.error))
  expect_equal(bfct$std.error, bchr$std.error)
})

test_that("C13: a block with no observed units is skipped rather than summed", {
  # block_info is built from the whole declaration and the outcomes come from
  # the rows that survived, so a block whose every unit is missing its outcome
  # reaches the variance loop with nothing in either arm. Both the blocked and
  # the blocked-and-clustered loops have their own skip, and neither had run.
  set.seed(343)
  N <- 60
  bl <- rep(1:6, each = 10)
  decl <- randomizr::declare_ra(blocks = bl)
  set.seed(5)
  d <- data.frame(y = rnorm(N), z = randomizr::conduct_ra(decl), bl = bl)
  d$y[d$bl == 3] <- NA

  m <- horvitz_thompson(y ~ z, data = d, condition_prs = decl)
  expect_equal(m$nobs, 50)
  expect_true(is.finite(m$std.error))

  # The empty block contributes nothing, so the answer is the one the five
  # surviving blocks give on their own. N is still the full 60, since the
  # estimator divides by the design's size rather than the observed count, so
  # the comparison is against the same declaration with the block's rows
  # carried through as missing rather than against a five-block design.
  cl <- rep(1:30, each = 2)
  bdecl <- randomizr::declare_ra(blocks = bl, clusters = cl)
  set.seed(6)
  dc <- data.frame(y = rnorm(N), z = randomizr::conduct_ra(bdecl), bl = bl, cl = cl)
  dc$y[dc$bl == 3] <- NA

  mc <- horvitz_thompson(y ~ z, data = dc, condition_prs = bdecl)
  expect_equal(mc$nobs, 50)
  expect_true(is.finite(mc$std.error))
})

test_that("C13: a permutation-matrix declaration with no condition names uses the probability columns", {
  # randomizr leaves `conditions` empty on an ra_custom built from a bare
  # permutation matrix, so the condition lookup falls back to the names of the
  # probability columns. Without the fallback there is nothing to match against
  # and every such declaration was refused.
  set.seed(343)
  n <- 30
  perm <- replicate(50, sample(rep(0:1, n / 2)))
  decl <- randomizr::declare_ra(permutation_matrix = perm)
  expect_length(decl$conditions, 0L)

  d <- data.frame(y = rnorm(n), z = perm[, 1])
  m <- horvitz_thompson(y ~ z, data = d, condition_prs = decl)

  expect_true(is.finite(m$std.error))
  expect_equal(m$nobs, n)
})

test_that("C13: conditions the declaration does not name are refused by name", {
  # The data codes its treatment 0/1 and the declaration's conditions are "a"
  # and "b". The row counts agree, so the check that catches a declaration of
  # the wrong length passes, and this is the one that reports the mismatch.
  set.seed(343)
  n <- 30
  perm <- replicate(40, sample(rep(c("a", "b"), n / 2)))
  decl <- randomizr::declare_ra(permutation_matrix = perm)

  d <- data.frame(y = rnorm(n), z = as.integer(perm[, 1] == "b"))

  expect_error(
    horvitz_thompson(y ~ z, data = d, condition_prs = decl),
    "not found in ra_declaration conditions: a, b"
  )
})

test_that("#414: a one-sided alternative takes one tail of the normal", {
  set.seed(343)
  dat <- data.frame(z = rep(0:1, 25), y = rnorm(50))
  dat$y <- dat$y + 0.4 * dat$z
  prs <- rep(0.5, 50)

  two_sided <- horvitz_thompson(y ~ z, data = dat, condition_prs = prs)
  greater <- horvitz_thompson(y ~ z, data = dat, condition_prs = prs, alternative = "greater")
  less <- horvitz_thompson(y ~ z, data = dat, condition_prs = prs, alternative = "less")

  expect_equal(two_sided$alternative, "two.sided")
  expect_equal(unname(greater$p.value), pnorm(unname(two_sided$statistic), lower.tail = FALSE))
  expect_equal(unname(less$p.value), pnorm(unname(two_sided$statistic)))
  expect_equal(unname(greater$conf.low), unname(two_sided$coefficients - qnorm(0.95) * two_sided$std.error))
  expect_equal(unname(greater$conf.high), Inf)
  expect_equal(unname(less$conf.low), -Inf)
  expect_equal(unname(confint(greater, level = 0.9)[1, ]),
               unname(c(two_sided$coefficients - qnorm(0.9) * two_sided$std.error, Inf)))
  expect_equal(colnames(summary(less)$coefficients)[4], "Pr(<z)")
})

test_that("an arm the design leaves empty contributes zero, so the estimator is unbiased", {
  skip_if_not_installed("randomizr", "2.0.1.9000")
  y <- c(1, 1, 1, 2, 2, 5)
  designs <- list(
    randomizr::declare_ra(N = 5, conditions = LETTERS[1:4],
                          prob_each = c(.13, .14, .35, .38)),
    randomizr::declare_ra(N = 5, conditions = c("A", "B"), prob = .3, simple = TRUE),
    randomizr::declare_ra(blocks = c(1, 1, 1, 2, 2, 2), conditions = LETTERS[1:4],
                          prob_each = c(.13, .14, .35, .38)),
    randomizr::declare_ra(clusters = c(1, 1, 2, 3, 4, 5), conditions = LETTERS[1:4],
                          prob_each = c(.13, .14, .35, .38))
  )
  for (d in designs) {
    m <- randomizr::obtain_permutation_matrix(d)
    w <- randomizr::obtain_permutation_probabilities(d)
    expect_true(any(colSums(m == "A") == 0))
    dat <- data.frame(y0 = y[seq_len(nrow(m))])
    b <- apply(m, 2, function(z) {
      dat$z <- z
      dat$y <- dat$y0 + 3 * (z == "B")
      unname(coef(horvitz_thompson(y ~ z, dat, condition_prs = d, condition1 = "A",
                                   condition2 = "B", se_type = "none")))
    })
    expect_equal(sum(w * b), 3, tolerance = 1e-10)
  }
})

test_that("an empty arm leaves the standard error unavailable, with a warning", {
  skip_if_not_installed("randomizr")
  d <- randomizr::declare_ra(N = 4, prob = .5, simple = TRUE)
  dat <- data.frame(y = 1:4, z = 1)
  expect_warning(
    fit <- horvitz_thompson(y ~ z, dat, condition_prs = d, condition1 = 0, condition2 = 1),
    "standard error is NA"
  )
  expect_equal(unname(coef(fit)), 5)
  expect_true(all(is.na(c(fit$std.error, fit$p.value, fit$conf.low, fit$conf.high))))
})

test_that("an arm empty for a reason other than the design is refused", {
  skip_if_not_installed("randomizr")
  d <- randomizr::declare_ra(N = 6, conditions = c("A", "B"))
  ht <- function(dat, prs = d) {
    horvitz_thompson(y ~ z, dat, condition_prs = prs, condition1 = "A",
                     condition2 = "B", se_type = "none")
  }
  expect_error(ht(data.frame(y = 1:6, z = rep(c("a", "b"), 3))),
               "\\(a, b\\) not found in ra_declaration conditions: A, B")
  expect_error(ht(data.frame(y = 1:6, z = rep(c("A", "b"), 3))),
               "\\(b\\) not found in ra_declaration conditions: A, B")
  expect_error(ht(data.frame(y = c(1:3, NA, NA, NA), z = rep(c("A", "B"), each = 3))),
               "No units observed")
  expect_error(ht(data.frame(y = 1:6, z = "A"), c(A = .5, B = .5)), "No units observed")
})

test_that("the default contrast comes from the declaration, not the arms observed", {
  skip_if_not_installed("randomizr")
  d3 <- randomizr::declare_ra(N = 6, conditions = c("A", "B", "C"))
  dat <- data.frame(y = 1:6, z = rep(c("A", "B", "C"), 2))
  expect_error(horvitz_thompson(y ~ z, dat, condition_prs = d3), "3 conditions \\(A, B, C\\)")
  expect_error(horvitz_thompson(y ~ z, dat, condition_prs = d3, condition1 = "A"),
               "Name the two to compare")

  # Declared out of order, so the default is still the sorted one.
  d2 <- randomizr::declare_ra(N = 4, conditions = c("B", "A"), simple = TRUE)
  contrast <- function(z) {
    fit <- horvitz_thompson(y ~ z, data.frame(y = 1:4, z), condition_prs = d2, se_type = "none")
    as.character(c(fit$condition1, fit$condition2))
  }
  assignments <- list(c("A", "B", "A", "B"), rep("A", 4), rep("B", 4))
  for (z in assignments) {
    expect_identical(contrast(z), c("A", "B"))
    expect_identical(contrast(factor(z)), c("A", "B"))
    expect_identical(contrast(factor(z, levels = c("B", "A"))), c("B", "A"))
  }

  d01 <- randomizr::declare_ra(N = 4, prob = 0.5, simple = TRUE)
  fit <- horvitz_thompson(y ~ z, data.frame(y = 1:4, z = 1), condition_prs = d01, se_type = "none")
  expect_equal(unname(coef(fit)), 5)
})

test_that("an empty arm is accepted exactly when the design can produce one", {
  skip_if_not_installed("randomizr", "2.0.1.9000")
  abcd <- LETTERS[1:4]
  uneven <- c(.13, .14, .35, .38)
  complete <- randomizr::declare_ra(N = 5, conditions = abcd, prob_each = uneven)
  enumerated <- list(
    complete,
    randomizr::declare_ra(N = 1, prob = .3),
    randomizr::declare_ra(N = 2, prob = .3),
    randomizr::declare_ra(N = 2, prob = .95),
    randomizr::declare_ra(N = 6, prob = .5),
    randomizr::declare_ra(N = 6, m_each = c(0, 2, 4), conditions = abcd[1:3]),
    randomizr::declare_ra(N = 3, num_arms = 4),
    randomizr::declare_ra(N = 2, num_arms = 4),
    randomizr::declare_ra(N = 5, prob = .2),
    randomizr::declare_ra(N = 3, prob = .4, simple = TRUE),
    randomizr::declare_ra(N = 3, conditions = abcd[1:3], simple = TRUE),
    randomizr::declare_ra(blocks = c(1, 1, 1, 2, 2, 2), conditions = abcd, prob_each = uneven),
    randomizr::declare_ra(blocks = c(1, 1, 2, 2, 2, 2), prob = .3),
    randomizr::declare_ra(blocks = c(1, 1, 2, 2), prob = .3),
    randomizr::declare_ra(clusters = c(1, 1, 1, 2, 2, 3), conditions = abcd, prob_each = uneven),
    randomizr::declare_ra(clusters = c(1, 1, 1, 2, 2, 2), prob = .5),
    randomizr::declare_ra(blocks = c(1, 1, 1, 1, 2, 2), clusters = c(1, 1, 2, 2, 3, 4), prob = .3),
    randomizr::declare_ra(permutation_matrix = cbind(c("A", "A", "C"), c("A", "B", "C")))
  )
  verdicts <- c()
  for (d in enumerated) {
    conditions <- as.character(ht_declared_conditions(d))
    m <- as.matrix(randomizr::obtain_permutation_matrix(d))
    sets <- c(as.list(seq_along(conditions)),
              if (length(conditions) > 2) combn(length(conditions), 2, simplify = FALSE))
    for (empty in sets) {
      possible <- any(colSums(matrix(m %in% conditions[empty], nrow(m))) == 0)
      expect_identical(ht_can_be_empty(d, empty), possible)
      verdicts <- c(verdicts, possible)
    }
  }
  expect_true(any(verdicts) && !all(verdicts))

  # Balanced assignment has no enumeration, and randomizr's lists assignments
  # that simple designs with a certain unit or with clusters do not have, or
  # omits ones they do. Compare these with draws.
  x <- c(1, 4, 2, 8, 5, 7)
  p <- c(.1, .1, .2, .1, .2, .2)
  sampled <- list(
    randomizr::declare_ra(N = 3, prob_unit = c(.4, 1, .5), simple = TRUE),
    randomizr::declare_ra(N = 3, prob_unit = c(.4, .9, .5), simple = TRUE),
    randomizr::declare_ra(clusters = c(1, 1, 2, 2), prob = .5, simple = TRUE),
    randomizr::declare_ra(prob_unit = p, ra_type = "balanced"),
    randomizr::declare_ra(prob_unit = 2 * p, ra_type = "balanced"),
    randomizr::declare_ra(prob_unit = 2 * p, blocks = c(1, 1, 1, 2, 2, 2), ra_type = "balanced"),
    randomizr::declare_ra(prob_unit = p, blocks = c(1, 1, 1, 2, 2, 2), ra_type = "balanced"),
    randomizr::declare_ra(prob_unit = 2 * p, formula = ~ x, ra_type = "balanced")
  )
  set.seed(343)
  drawn <- vapply(sampled, function(d) any(replicate(2000, sum(randomizr::conduct_ra(d)) == 0)),
                  logical(1))
  expect_identical(vapply(sampled, ht_can_be_empty, logical(1), empty = 2L), drawn)
  # Without the intercept nothing holds the count, so an empty arm is allowed.
  expect_true(ht_can_be_empty(
    randomizr::declare_ra(prob_unit = p, formula = ~ 0 + x, ra_type = "balanced"), 2L
  ))

  ht <- function(z, d) {
    horvitz_thompson(y ~ z, data.frame(y = seq_along(z), z), condition_prs = d,
                     condition1 = "A", condition2 = "B", se_type = "none")
  }
  fixed <- randomizr::declare_ra(N = 6, conditions = c("A", "B"))
  expect_error(ht(rep("A", 6), fixed), "condition B, but the declared design always assigns")
  expect_error(ht(c("C", "C", "C", "D", "D"), complete), "condition A or B, but the declared design")
  expect_no_error(ht(c("A", "C", "C", "D", "D"), complete))
})

test_that("simple assignment preserves rare empty arms", {
  skip_if_not_installed("randomizr")
  d <- randomizr::declare_ra(N = 2, simple = TRUE, prob_unit = c(1 - 1e-9, .5))
  fit <- horvitz_thompson(y ~ z, data.frame(y = 1:2, z = c(0, 0)),
                          condition_prs = d, se_type = "none")
  expect_equal(unname(coef(fit)), -(1 / (1 - (1 - 1e-9)) + 4) / 2)
})

test_that("a balanced declaration uses its blocks and clusters in the variance", {
  skip_if_not_installed("randomizr", "2.0.1")
  balanced <- function(...) randomizr::declare_ra(..., ra_type = "balanced")
  set.seed(343)
  b <- rep(1:3, each = 8)
  g <- rep(1:12, each = 2)
  p <- rep(c(0.25, 0.5, 0.75), each = 8)
  fit <- function(d, z, y) {
    horvitz_thompson(y ~ z, data.frame(y, z), condition_prs = d)$std.error
  }
  y <- rnorm(24, 3)
  pairs <- list(
    list(balanced(blocks = b, prob_unit = p),
         randomizr::declare_ra(blocks = b, block_prob = c(0.25, 0.5, 0.75))),
    list(balanced(clusters = g, prob_unit = rep(0.5, 24)),
         randomizr::declare_ra(clusters = g, prob = 0.5)),
    list(balanced(clusters = g, blocks = b, prob_unit = rep(0.5, 24)),
         randomizr::declare_ra(clusters = g, blocks = b, prob = 0.5))
  )
  for (d in pairs) {
    z <- randomizr::conduct_ra(d[[2]])
    expect_equal(fit(d[[1]], z, y), fit(d[[2]], z, y))
  }
})

test_that("blocks with units left over use the joint probabilities of the draws", {
  skip_if_not_installed("randomizr", "2.0.1")
  set.seed(343)
  for (sizes in list(c(3, 3, 3, 3), c(3, 4, 5), c(5, 7))) {
    b <- rep(seq_along(sizes), sizes)
    d <- randomizr::declare_ra(blocks = b, prob_unit = rep(0.5, 12), ra_type = "balanced")
    between <- ht_prs_declaration(d, rep(0.5, 12), rep(0.5, 12), 1:12, 1, 2, 0, 1)$between
    Z <- replicate(20000, randomizr::conduct_ra(d))
    seen <- tcrossprod(Z) / 20000
    apart <- outer(b, b, `!=`)
    expect_lt(max(abs(seen - between$p22[b, b])[apart]), 0.02)
    expect_lt(abs(mean(seen[apart]) - mean(between$p22[b, b][apart])), 0.004)
  }
})

test_that("a rare pair of treated units is not taken for one that never occurs", {
  skip_if_not_installed("randomizr")
  # One unit is treated, or two with probability 1e-7
  n <- 1000
  extra <- 1e-7
  p <- (1 + extra) / n
  dat <- data.frame(z = rep(1:0, c(1, n - 1)), y = 5 + sin(1:n))
  fit <- horvitz_thompson(y ~ z, dat, condition_prs = randomizr::declare_ra(N = n, prob = p))

  # Chances that two given units are both control, and that one is treated and
  # the other is not
  one_treated <- c(n - 2, 1) / n
  two_treated <- c((n - 2) * (n - 3), 2 * (n - 2)) / (n * (n - 1))
  joint <- (1 - extra) * one_treated + extra * two_treated
  treated <- dat$y[1] / p
  control <- dat$y[-1] / (1 - p)
  by_hand <- treated^2 + sum(control^2) +
    (1 - (1 - p)^2 / joint[1]) * (sum(control)^2 - sum(control^2)) -
    2 * (1 - p * (1 - p) / joint[2]) * treated * sum(control)
  expect_equal(unname(fit$std.error)^2, by_hand / n^2, tolerance = 1e-6)

  # The same for units of two blocks: only their own squares and the pair's
  # coefficient, with nothing added for a pair never seen
  between <- list(p22 = matrix(1e-13, 2, 2), p11 = matrix(1, 2, 2), p21 = matrix(1, 2, 2),
                  units = c(1, 1))
  expect_equal(
    ht_between_contrib(c(2, 3), c(4, 9), c(0, 0), c(0, 0), c(1e-6, 1e-6), c(1, 1), between),
    2 * (1 - 1e-12 / 1e-13) * 2 * 3
  )
})

test_that("a pair that never occurs has a joint probability of exactly zero", {
  for (n in 2:500) {
    one <- 1 - (n - 1) / n
    expect_identical(ht_joint_prs(one, 1 - one, n, 0)$p22, 0)
    expect_identical(ht_joint_prs(1 - one, one, n, 0)$p11, 0)
  }
  # Three blocks of one unit, exactly one of them in control
  p11 <- ht_between_blocks(c(0.55, 0.65, 0.8), c(1, 1, 1))$p11
  expect_identical(p11[upper.tri(p11)], c(0, 0, 0))
})

test_that("a balanced design with no known joint probabilities gives NA and says why", {
  skip_if_not_installed("randomizr", "2.0.1")
  set.seed(343)
  p <- seq(0.2, 0.8, length.out = 20)
  d <- randomizr::declare_ra(prob_unit = p, ra_type = "balanced")
  dat <- data.frame(Z = randomizr::conduct_ra(d), Y = rnorm(20))
  expect_warning(
    fit <- horvitz_thompson(Y ~ Z, dat, condition_prs = d), "no formula"
  )
  expect_true(is.na(fit$std.error))
  expect_equal(
    unname(fit$coefficients),
    with(dat, sum(Z * Y / p) - sum((1 - Z) * Y / (1 - p))) / 20
  )
})

test_that("the term is named as difference_in_means() names it", {
  set.seed(343)
  d <- data.frame(y = rnorm(12), z = rep(0:1, 6))
  d$chr <- ifelse(d$z == 1, "trt", "ctl")
  d$fct <- factor(d$chr, levels = c("trt", "ctl"))
  d$lgl <- d$z == 1
  d$one_two <- d$z + 1
  expected <- c(z = "z", chr = "chrtrt", fct = "fctctl", lgl = "lgl", one_two = "one_two2")
  for (v in names(expected)) {
    f <- reformulate(v, "y")
    conditions <- if (is.factor(d[[v]])) levels(d[[v]]) else sort(unique(d[[v]]))
    fit <- horvitz_thompson(f, data = d, condition_prs = setNames(c(0.5, 0.5), conditions))
    expect_equal(fit$term, expected[[v]])
    expect_equal(fit$term, difference_in_means(f, data = d)$term)
    expect_equal(names(coef(fit)), fit$term)
    expect_equal(dimnames(vcov(fit)), list(fit$term, fit$term))
    expect_equal(tidy(fit)$term, fit$term)
  }

  reversed <- horvitz_thompson(y ~ z, data = d, condition_prs = c("0" = 0.5, "1" = 0.5),
                               condition1 = 1, condition2 = 0)
  expect_equal(reversed$term, "z0")
})
