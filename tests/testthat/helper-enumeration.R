# Every assignment of a design, for checking an estimator against its whole
# randomization distribution instead of a simulated one.

# `Z` has one column per assignment and `prob` its probability. The result holds
# the estimates and reported variances by assignment, with the mean estimate,
# the true variance, and the mean reported variance.
enumerate_design <- function(y0, y1, Z, fit, conditions = 0:1, prob = rep(1 / ncol(Z), ncol(Z))) {
  draws <- apply(Z, 2, function(z) {
    m <- fit(data.frame(y = ifelse(z == conditions[2], y1, y0), z = z))
    c(unname(coef(m)), unname(m$std.error)^2)
  })
  estimate <- sum(prob * draws[1, ])
  list(
    draws = draws,
    estimate = estimate,
    truth = sum(prob * (draws[1, ] - estimate)^2),
    reported = sum(prob * draws[2, ])
  )
}

complete_assignments <- function(n, m) {
  combn(n, m, function(treated) as.integer(seq_len(n) %in% treated))
}

# One column for each choice of a column of `a` and a column of `b`, for two
# blocks assigned independently.
cross_assignments <- function(a, b) {
  rbind(
    a[, rep(seq_len(ncol(a)), ncol(b)), drop = FALSE],
    b[, rep(seq_len(ncol(b)), each = ncol(a)), drop = FALSE]
  )
}

# Every assignment of `n` units to arms with probabilities `prs`, and the
# probability of each. An arm gets floor(n * prs) units, and the arms that get
# one more are drawn without replacement. randomizr's own list draws them with
# replacement, so it holds assignments that conduct_ra() never makes.
list_assignments <- function(n, prs, arms) {
  arrange <- function(size) {
    k <- which(size > 0)
    if (length(k) == 1L) return(matrix(arms[k], sum(size), 1))
    m <- size[k[1]]
    rest <- arrange(replace(size, k[1], 0))
    do.call(cbind, apply(combn(sum(size), m), 2, function(a) {
      out <- matrix(arms[k[1]], sum(size), ncol(rest))
      out[-a, ] <- rest
      out
    }, simplify = FALSE))
  }
  whole <- floor(n * prs + 1e-8)
  extra <- pmax(round(n * prs - whole, 8), 0)
  sizes <- list()
  top_up <- function(size, open, left, p) {
    if (left == 0) {
      key <- paste(size, collapse = "-")
      sizes[[key]] <<- list(size = size, p = p + if (is.null(sizes[[key]])) 0 else sizes[[key]]$p)
    } else {
      for (a in which(open > 0)) {
        top_up(replace(size, a, size[a] + 1), replace(open, a, 0), left - 1, p * open[a] / sum(open))
      }
    }
  }
  top_up(whole, extra, n - sum(whole), 1)
  Z <- lapply(sizes, function(s) arrange(s$size))
  list(
    Z = do.call(cbind, unname(Z)),
    prob = unlist(Map(function(s, z) rep(s$p / ncol(z), ncol(z)), sizes, Z), use.names = FALSE)
  )
}

ht_fit <- function(design, conditions = 0:1) {
  force(design)
  force(conditions)
  function(d) {
    horvitz_thompson(y ~ z, data = d, condition_prs = design,
                     condition1 = conditions[1], condition2 = conditions[2])
  }
}

# How far Young's bound exceeds the true variance of the Horvitz-Thompson
# estimator, in expectation. `Z` has one row per unit of assignment, and y0 and
# y1 are that unit's outcomes, totalled over a cluster. Each unit's unseen pair
# of outcomes costs its squared effect. Each pair of units that never appears
# in a given pair of conditions costs what bounding its product costs.
young_gap <- function(y0, y1, Z, conditions, prob, N) {
  in1 <- (Z == conditions[1]) * 1
  in2 <- (Z == conditions[2]) * 1
  never <- function(a, b) {
    out <- a %*% (prob * t(b)) < 1e-12
    diag(out) <- FALSE
    out
  }
  same_arm <- function(y, zero) sum(outer(y, y, `+`)[zero]^2) / 2
  (sum((y1 - y0)^2) + same_arm(y1, never(in2, in2)) + same_arm(y0, never(in1, in1)) +
     sum(outer(y1, y0, `-`)[never(in2, in1)]^2)) / N^2
}
