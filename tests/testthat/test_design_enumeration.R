# Every assignment of small designs. Each estimator is unbiased, and its mean
# reported variance exceeds the true one by exactly the amount theory gives,
# under effects that differ across units. A variance that is merely too large
# fails here as surely as one that is too small.

# Outcomes away from zero: an error in how often two units appear together
# cancels when outcomes average zero.
potential_outcomes <- function(n) {
  y0 <- rnorm(n) + 3
  list(y0 = y0, y1 = y0 + 1 + rnorm(n))
}

# ---- difference_in_means() ----

expect_dim_design <- function(y0, y1, Z, fit, gap, label, estimand = mean(y1 - y0), ...) {
  e <- enumerate_design(y0, y1, Z, fit, ...)
  expect_equal(e$estimate, estimand, label = paste(label, "estimate"))
  expect_equal(e$reported - e$truth, gap, label = paste(label, "variance gap"))
}

test_that("difference_in_means(): complete and Bernoulli assignment", {
  set.seed(343)
  fit <- function(d) difference_in_means(y ~ z, data = d)
  for (m in 2:5) {
    p <- potential_outcomes(7)
    expect_dim_design(p$y0, p$y1, complete_assignments(7, m), fit, var(p$y1 - p$y0) / 7, paste("m =", m))
    expect_dim_design(p$y0, p$y0 + 1, complete_assignments(7, m), fit, 0, paste("constant effect, m =", m))
  }
  # Bernoulli assignment, given that both arms have the two units a variance needs.
  p <- potential_outcomes(6)
  Z <- t(as.matrix(expand.grid(rep(list(0:1), 6))))
  Z <- Z[, colSums(Z) %in% 2:4]
  expect_dim_design(p$y0, p$y1, Z, fit, var(p$y1 - p$y0) / 6, "Bernoulli")
})

test_that("difference_in_means(): two of three arms", {
  set.seed(343)
  Z <- apply(combn(7, 2), 2, function(a) {
    rest <- setdiff(1:7, a)
    apply(combn(rest, 2), 2, function(b) replace(replace(rep("c", 7), a, "a"), b, "b"))
  }, simplify = FALSE)
  p <- potential_outcomes(7)
  fit <- function(d) difference_in_means(y ~ z, data = d, condition1 = "a", condition2 = "b")
  expect_dim_design(p$y0, p$y1, do.call(cbind, Z), fit, var(p$y1 - p$y0) / 7, "three arms",
                    conditions = c("a", "b"))
})

test_that("difference_in_means(): blocks, with and without a singleton arm", {
  set.seed(343)
  blocked <- function(sizes, treated) {
    Z <- Reduce(cross_assignments, Map(complete_assignments, sizes, treated))
    b <- rep(seq_along(sizes), sizes)
    p <- potential_outcomes(sum(sizes))
    tau <- p$y1 - p$y0
    list(Z = Z, b = b, p = p, tau_b = tapply(tau, b, mean), s2_b = tapply(tau, b, var))
  }
  check <- function(d, gap, design, label) {
    fit <- function(x) difference_in_means(y ~ z, data = cbind(x, b = d$b), blocks = b)
    expect_equal(fit(data.frame(y = d$p$y0, z = d$Z[, 1]))$design, design)
    expect_dim_design(d$p$y0, d$p$y1, d$Z, fit, gap, label)
  }

  d <- blocked(c(4, 5), c(2, 3))
  check(d, sum(c(4, 5)^2 * d$s2_b / c(4, 5)) / 9^2, "Blocked", "big blocks")

  # Across-block variation stands in for the variance, and takes the variation
  # in the blocks' average effects with it.
  d <- blocked(rep(2, 4), rep(1, 4))
  check(d, var(d$tau_b) / 4, "Matched-pair", "pairs")
  d <- blocked(rep(3, 3), c(1, 2, 1))
  check(d, var(d$tau_b) / 3, "Small blocks", "blocks of three")

  size <- c(2, 3, 3, 2)
  d <- blocked(size, c(1, 1, 2, 1))
  w <- size^2 / (10 - 2 * size)
  check(d, sum(w * (d$tau_b - mean(d$p$y1 - d$p$y0))^2) / (10 + sum(w)), "Small blocks", "blocks of two and three")

  d <- blocked(c(4, 2, 2, 2), c(2, 1, 1, 1))
  check(d, (4 * d$s2_b[[1]] + 6^2 * var(d$tau_b[2:4]) / 3) / 10^2, "Hybrid blocked", "hybrid")
})

test_that("difference_in_means(): clusters of equal size, alone, in blocks, and in pairs", {
  set.seed(343)
  # Clusters of unequal size carry no such guarantee: the estimator is then a
  # ratio, and its variance is CR2.
  clustered <- function(n_clusters) {
    g <- rep(seq_len(n_clusters), each = 2)
    p <- potential_outcomes(length(g))
    list(g = g, p = p, tau_g = tapply(p$y1 - p$y0, g, mean))
  }
  d <- clustered(6)
  Z <- complete_assignments(6, 2)
  expect_dim_design(d$p$y0, d$p$y1, Z[d$g, ],
                    function(x) difference_in_means(y ~ z, data = cbind(x, g = d$g), clusters = g),
                    var(d$tau_g) / 6, "clusters")

  d <- clustered(9)
  b <- rep(1:2, c(4, 5))
  Z <- cross_assignments(complete_assignments(4, 2), complete_assignments(5, 2))
  fit <- function(x) {
    difference_in_means(y ~ z, data = cbind(x, g = d$g, b = b[d$g]), clusters = g, blocks = b)
  }
  expect_dim_design(d$p$y0, d$p$y1, Z[d$g, ], fit, sum(c(4, 5) * tapply(d$tau_g, b, var)) / 9^2,
                    "blocked clusters")

  d <- clustered(8)
  b <- rep(1:4, each = 2)
  Z <- Reduce(cross_assignments, rep(list(complete_assignments(2, 1)), 4))
  expect_dim_design(d$p$y0, d$p$y1, Z[d$g, ], fit, var(tapply(d$tau_g, b, mean)) / 4, "paired clusters")
})

# ---- horvitz_thompson() ----

# `design` is an ra_declaration of complete assignment, with or without blocks
# and clusters, the clusters in block order.
expect_ht_design <- function(design, label, conditions = c("T1", "T2")) {
  pm <- design$probabilities_matrix
  N <- nrow(pm)
  unit <- if (is.null(design$clusters)) seq_len(N) else match(design$clusters, unique(design$clusters))
  if (inherits(design, "ra_custom")) {
    Z <- design$permutation_matrix
    prob <- rep(1 / ncol(Z), ncol(Z))
  } else {
    arms <- if (is.numeric(design$conditions)) as.numeric(design$conditions) else as.character(design$conditions)
    first <- which(!duplicated(unit))
    block <- if (is.null(design$blocks)) rep(1, N) else design$blocks
    by_block <- lapply(split(first, block[first]), function(i) list_assignments(length(i), pm[i[1], ], arms))
    Z <- Reduce(cross_assignments, lapply(by_block, `[[`, "Z"))[unit, ]
    prob <- Reduce(function(a, b) as.vector(outer(a, b)), lapply(by_block, `[[`, "prob"))
    drawn <- replicate(200, paste(randomizr::conduct_ra(design), collapse = " "))
    expect_true(all(drawn %in% apply(Z, 2, paste, collapse = " ")), label = paste(label, "draws are listed"))
    # randomizr's own list had the wrong assignments through 2.0.1.
    if (utils::packageVersion("randomizr") > "2.0.1") {
      key <- function(Z) apply(Z, 2, paste, collapse = " ")
      own <- tapply(randomizr::obtain_permutation_probabilities(design),
                    key(randomizr::obtain_permutation_matrix(design, maximum_permutations = Inf)), sum)
      expect_equal(c(own), c(tapply(prob, key(Z), sum)), label = paste(label, "randomizr's list"))
    }
  }
  for (k in conditions) {
    expect_equal(as.vector((Z == k) %*% prob), unname(pm[, paste0("prob_", k)]),
                 label = paste(label, "probability of", k))
  }

  p <- potential_outcomes(N)
  e <- enumerate_design(p$y0, p$y1, Z, function(d) {
    suppressWarnings(ht_fit(design, conditions)(d))
  }, conditions, prob)
  # The bound holds on average and can be negative in one assignment, which is
  # reported as NA. Its average includes those.
  negative <- which(is.na(e$draws[2, ]))
  e$draws[2, negative] <- vapply(negative, function(j) {
    z <- Z[, j]
    shown <- which(z %in% conditions)
    t2 <- which(z[shown] == conditions[2])
    t1 <- which(z[shown] == conditions[1])
    prs <- ht_prs(design, conditions[1], conditions[2], shown, N, sort(unique(z)), seq_len(N))
    ht_youngs(p$y1[shown][t2] / prs$pi2[t2], p$y0[shown][t1] / prs$pi1[t1], N, prs, t2, t1)
  }, numeric(1))
  expect_true(all(e$draws[2, negative] < 0), label = paste(label, "NA only where negative"))
  e$reported <- sum(prob * e$draws[2, ])
  gap <- young_gap(rowsum(p$y0, unit)[, 1], rowsum(p$y1, unit)[, 1], Z[!duplicated(unit), ], conditions, prob, N)
  expect_equal(e$estimate, mean(p$y1 - p$y0), label = paste(label, "estimate"))
  expect_equal(e$reported - e$truth, gap, label = paste(label, "variance gap"))
}

test_that("horvitz_thompson(): two arms", {
  skip_if_not_installed("randomizr")
  set.seed(343)
  two <- function(...) expect_ht_design(randomizr::declare_ra(...), deparse1(substitute(list(...))), 0:1)
  two(N = 6, m = 3)
  two(N = 6, m = 1)
  two(N = 6, m = 5)
  two(N = 2, m = 1)
  two(N = 7, prob = 0.5)
  two(N = 5, prob = 0.3)
  two(blocks = rep(1:2, c(4, 5)), block_m = c(2, 1))
  two(blocks = rep(1:2, c(3, 5)), prob = 0.5)
  two(blocks = rep(1:4, each = 2), block_m = rep(1, 4))
  two(clusters = rep(1:5, 1:5), m = 2)
  two(clusters = rep(1:5, 1:5), prob = 0.5)
  two(clusters = rep(1:4, 1:4), m = 1)
  two(blocks = rep(1:2, c(6, 9)), clusters = rep(1:7, c(1, 2, 3, 1, 3, 3, 2)), block_m = c(1, 2))
  two(blocks = rep(1:3, c(3, 5, 4)), clusters = rep(1:6, c(1, 2, 1, 4, 2, 2)), block_m = rep(1, 3))
})

test_that("horvitz_thompson(): three and four arms, whole and fractional arm sizes", {
  skip_if_not_installed("randomizr")
  set.seed(343)
  arms <- function(...) expect_ht_design(randomizr::declare_ra(...), deparse1(substitute(list(...))))
  arms(N = 6, num_arms = 3)
  arms(N = 6, m_each = c(1, 2, 3))
  arms(N = 4, num_arms = 3)
  arms(N = 5, num_arms = 3)
  arms(N = 7, num_arms = 3)
  arms(N = 5, num_arms = 4)
  arms(N = 6, num_arms = 4)
  arms(N = 5, prob_each = c(0.5, 0.3, 0.2))
  # Two or more units left over, with unequal chances of one. With three arms
  # the chances settle how often two arms both get one; with four or five they
  # do not.
  arms(N = 6, prob_each = c(0.45, 0.3, 0.25))
  arms(N = 6, prob_each = c(0.4, 0.25, 0.2, 0.15))
  arms(N = 5, prob_each = c(0.38, 0.3, 0.12, 0.1, 0.1))
  arms(blocks = rep(1:2, c(3, 4)), num_arms = 3)
  arms(blocks = rep(1:2, c(4, 5)), num_arms = 3)
  arms(blocks = rep(1:2, c(3, 4)), prob_each = c(0.5, 0.3, 0.2))
  arms(clusters = rep(1:5, 1:5), num_arms = 3)
  arms(clusters = rep(1:6, c(1, 2, 1, 2, 1, 2)), prob_each = c(0.45, 0.3, 0.25))
  arms(blocks = rep(1:2, c(6, 8)), clusters = rep(1:7, c(1, 2, 3, 1, 3, 3, 1)), num_arms = 3)
})

test_that("horvitz_thompson(): a permutation matrix", {
  skip_if_not_installed("randomizr")
  set.seed(343)
  # Alternate units are never treated together.
  Z <- complete_assignments(6, 2)
  Z <- Z[, colSums(Z[c(1, 3, 5), ]) == 1]
  expect_ht_design(randomizr::declare_ra(permutation_matrix = Z), "one of each kind", 0:1)
  expect_ht_design(randomizr::declare_ra(permutation_matrix = complete_assignments(6, 3)), "complete", 0:1)
})

test_that("horvitz_thompson(): Bernoulli assignment", {
  skip_if_not_installed("randomizr")
  set.seed(343)
  # The two assignments that leave an arm empty are refused, and the estimator
  # is unbiased only with them, so they are written out.
  bernoulli <- function(unit, pr, label) {
    n <- max(unit)
    N <- length(unit)
    design <- if (n == N) {
      randomizr::declare_ra(N = N, prob = pr, simple = TRUE)
    } else {
      randomizr::declare_ra(clusters = unit, prob = pr, simple = TRUE)
    }
    Z <- t(as.matrix(expand.grid(rep(list(0:1), n))))
    prob <- pr^colSums(Z) * (1 - pr)^(n - colSums(Z))
    p <- potential_outcomes(N)
    total0 <- rowsum(p$y0, unit)[, 1]
    total1 <- rowsum(p$y1, unit)[, 1]
    mixed <- colSums(Z) %in% seq_len(n - 1)
    draws <- matrix(NA_real_, 2, ncol(Z))
    draws[, mixed] <- enumerate_design(p$y0, p$y1, Z[unit, mixed], ht_fit(design))$draws
    draws[, colSums(Z) == 0] <- c(-sum(total0), sum(total0^2) / N / (1 - pr)) / (1 - pr) / N
    draws[, colSums(Z) == n] <- c(sum(total1), sum(total1^2) / N / pr) / pr / N
    estimate <- sum(prob * draws[1, ])
    expect_equal(estimate, mean(p$y1 - p$y0), label = paste(label, "estimate"))
    expect_equal(sum(prob * draws[2, ]) - sum(prob * (draws[1, ] - estimate)^2),
                 sum((total1 - total0)^2) / N^2, label = paste(label, "variance gap"))
  }
  bernoulli(1:6, 0.4, "units")
  bernoulli(rep(1:5, 1:5), 0.4, "clusters")
})
