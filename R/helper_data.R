#' @importFrom rlang f_rhs %||% quo_is_missing eval_tidy sym as_label
#' @importFrom stats terms model.matrix model.response model.extract
clean_model_data <- function(data, datargs, estimator = "") {

  data <- if (quo_is_missing(data)) NULL else eval_tidy(data)

  mfargs <- Filter(Negate(quo_is_missing), datargs)

  m_formula <- eval_tidy(mfargs[["formula"]])
  m_formula_env <- environment(m_formula)

  stopifnot("`formula` argument must be a formula" = inherits(m_formula, "formula"))

  if (estimator == "iv") m_formula <- iv_two_part_formula(m_formula)

  mfargs <- as.list(mfargs)

  args_ignored <- c("se_type", "fixed_effects")
  to_process <- setdiff(
    names(mfargs),
    c(
      setdiff(names(formals(stats::model.frame.default)), "subset"),
      args_ignored
    )
  )

  # The hidden names only have to be unlikely to collide with a user's own
  # variables, and a counter does that as well as a random draw. `sample.int()`
  # advanced the RNG on every fit, which matters because this package spends
  # most of its life inside DeclareDesign simulation loops, where a call that
  # silently moves the seed changes what the next draw is.
  hidden_name <- local({
    i <- 0L
    function(prefix) {
      i <<- i + 1L
      sprintf(".__%s%%estimatr%d__", prefix, i)
    }
  })

  for (da in to_process) {
    name <- hidden_name(da)
    m_formula_env[[name]] <- eval_tidy(mfargs[[da]], data = data)
    mfargs[[da]] <- sym(name)
  }

  # fixed_effects: evaluate and store as factor matrix in formula env so
  # model.frame can attach it as an ancillary variable
  if ("fixed_effects" %in% names(mfargs)) {
    name <- hidden_name("fixed_effects")
    fe_formula <- eval_tidy(mfargs[["fixed_effects"]], data = data)
    # 1.x also accepted a bare column name or an already-evaluated grouping
    # vector. estimatr issue #304 asked for the formula to be enforced; a
    # warning that names the argument and the expected form does that without
    # breaking working code, so the vector is still accepted. `RCT` on CRAN
    # passes one. Anything that is neither a formula nor a grouping vector is
    # still an error.
    if (!inherits(fe_formula, "formula")) {
      if (!(is.atomic(fe_formula) || is.factor(fe_formula)) ||
          is.matrix(fe_formula) || is.null(fe_formula)) {
        stop(
          "`fixed_effects` must be a one-sided formula, such as `~ blockID` or ",
          "`~ block + year`. You passed an object of class ",
          paste(class(fe_formula), collapse = "/"), "."
        )
      }
      # The term name has to come from the unevaluated expression, since the
      # value is a bare vector with no name of its own. 1.0.6 named it by
      # deparsing the same expression, so `felevels` and the absorbed
      # `fixed_effects` keep the names they had.
      fe_name <- as_label(mfargs[["fixed_effects"]])
      warning(
        "Passing `fixed_effects` a bare grouping vector is deprecated and will ",
        "be removed in a future version. Use a one-sided formula instead:\n",
        "  fixed_effects = ~ ", fe_name,
        call. = FALSE
      )
      fe_mf <- stats::setNames(
        data.frame(as.factor(fe_formula), stringsAsFactors = TRUE),
        fe_name
      )
      fe_formula <- stats::as.formula(paste("~", fe_name), env = m_formula_env)
    } else {
      fe_mf <- stats::model.frame.default(fe_formula, data = data, na.action = NULL)
    }
    # The fixed effects travel as an INTEGER CODE matrix, with the level names
    # carried alongside. An earlier version put a character matrix here, which
    # every consumer then coerced back to factors: a round trip that cost
    # around 4 ms per fit at n = 100,000, doubled the memory the model frame
    # had to carry through NA handling, and re-derived the levels by string
    # sort, so a factor with levels 1..30 came back ordered 1, 10, 11. Codes
    # keep the order the data had, so nothing has to be corrected afterwards.
    fe_fac <- lapply(fe_mf, function(x) if (is.factor(x)) x else as.factor(x))
    fe_level_names <- lapply(fe_fac, levels)
    m_formula_env[[name]] <- sapply(fe_fac, as.integer)
    mfargs[["fixed_effects"]] <- sym(name)
  } else {
    fe_level_names <- NULL
    fe_formula <- NULL
  }

  # IV needs Formula (for the | separator); everything else uses plain formula
  # and avoids the ~80µs overhead of Formula::as.Formula + model.frame.Formula
  if (estimator == "iv") {
    mfargs[["formula"]] <- Formula::as.Formula(m_formula)
  } else {
    mfargs[["formula"]] <- m_formula
  }

  mf <- eval_tidy(rlang::quo((stats::model.frame)(
    !!!mfargs,
    data = data,
    na.action = na_omit_detailed,
    drop.unused.levels = TRUE
  )))

  local({
    na.action <- attr(mf, "na.action")
    why_omit <- attr(na.action, "why_omit")

    missing_warning <- c(
      "Some observations have missingness in the %s variable(s) but not in ",
      "the outcome or covariates. These observations have been dropped."
    )

    to_check_if_missing <- c("cluster", "block", "weights", "fixed_effects")

    for (x in to_check_if_missing) {
      if (!is.null(why_omit[[sprintf("(%s)", x)]])) {
        warning(sprintf(missing_warning, x))
      }
    }
  })

  # With nothing left, the fit went ahead on an empty design and came back
  # with every coefficient NA under a warning that called them collinear, in
  # 1.0.6 as well; lm() refuses the same data.
  if (nrow(mf) == 0L) {
    stop(
      "No observations are left to fit once rows with missing values, and ",
      "any excluded by `subset`, are dropped.",
      call. = FALSE
    )
  }

  if (!is.null(attr(terms(mf), "Formula_without_dot"))) {
    formula <- attr(terms(mf), "Formula_without_dot")
  } else {
    formula <- eval_tidy(mfargs[["formula"]])
  }

  # For IV, select only the regressor RHS (rhs=1) from the Formula object.
  # For non-IV, use terms(mf) which already has '.' expanded against the data.
  design_terms <- if (estimator == "iv") terms(formula, rhs = 1) else terms(mf)
  # The row names are carried once, here, and put back on `fitted.values` in
  # lm_return(). `model.frame()` turns a data frame's compact automatic row
  # names into a character vector as long as the data, and from here every
  # object derived from the design matrix inherits it: the fitted values from
  # `X %*% beta`, the residuals formed from those, the row subset the cluster
  # sort takes, and the `drop()` that turns each n-by-1 matrix into a vector.
  # Only `fitted.values` keeps them in the returned object. Stripping them
  # costs one copy of the design matrix here and saves every copy downstream;
  # at n = 100,000 that trade is worth two thirds of a plain fit. The model
  # frame's row names are integer and `model.matrix()` is what turns them into
  # strings, but building the strings is not the cost, and measures near zero.
  # Carrying 100,000 of them through each intermediate is.
  y_resp <- stats::model.response(mf, type = "numeric")

  # `offset()` in the formula was parsed and then never read, so the fit came
  # back as though the term were absent: a silently different model, not a
  # refused one. Refusing it names the rewrite, which is exact rather than
  # approximate, and costs the caller one line.
  if (!is.null(stats::model.offset(mf))) {
    stop(
      "`offset()` terms are not supported.\nSubtract the offset from the ",
      "outcome instead: `y - <offset> ~ x` fits the same model, and its ",
      "coefficients and standard errors are the ones `offset()` would give."
    )
  }

  dm <- stats::model.matrix(design_terms, data = mf)
  obs_names <- rownames(dm)
  dimnames(dm) <- list(NULL, colnames(dm))
  if (is.matrix(y_resp)) rownames(y_resp) <- NULL else names(y_resp) <- NULL

  ret <- list(
    outcome = y_resp,
    design_matrix = dm,
    formula = formula,
    obs_names = obs_names,
    model_frame = mf
  )

  if (estimator == "iv") {
    if (length(formula)[2] != 2) {
      stop(
        "Must specify a `formula` with both regressors and instruments. For ",
        "example, `formula = y ~ x1 + x2 | x1 + z2`, or equivalently ",
        "`formula = y ~ x1 | x2 | z2`.\n\nSee ?iv_robust."
      )
    }
    im <- stats::model.matrix(terms(formula, rhs = 2), data = mf)
    dimnames(im) <- list(NULL, colnames(im))
    ret[["instrument_matrix"]] <- im
    ret[["terms_regressors"]] <- terms(formula, rhs = 1)
  } else if (estimator == "dim") {
    ret[["original_treatment"]] <- mf[, colnames(mf) == all.vars(terms(mf)[[3]])[1]]
  }

  ret[["weights"]] <- stats::model.extract(mf, "weights")
  if (any(ret[["weights"]] < 0)) {
    stop("`weights` must not be negative")
  }
  # Missing weights have been dropped by now, so anything non-finite here is
  # infinite. An infinite weight, and a set of weights that are all zero, both
  # went on to a fit whose every coefficient was NA under a warning calling the
  # regressors collinear, in 1.0.6 as well; lm() refuses the first.
  if (!is.null(ret[["weights"]])) {
    if (!all(is.finite(ret[["weights"]]))) {
      stop("`weights` must be finite.", call. = FALSE)
    }
    if (length(ret[["weights"]]) && all(ret[["weights"]] == 0)) {
      stop("Every weight is zero, so no observation contributes to the fit.",
           call. = FALSE)
    }
  }

  ret[["cluster"]] <- stats::model.extract(mf, "cluster")
  if (!is.null(ret[["cluster"]]) &&
      !is.factor(ret[["cluster"]]) &&
      !is.integer(ret[["cluster"]])) {
    ret[["cluster"]] <- as.factor(ret[["cluster"]])
  }

  ret[["block"]] <- stats::model.extract(mf, "block")

  ret[["fixed_effects"]] <- stats::model.extract(mf, "fixed_effects")
  if (!is.null(ret[["fixed_effects"]])) {
    ret[["fixed_effects"]] <- as.matrix(ret[["fixed_effects"]])
    # With a single fixed-effects factor, dropping any row for missingness
    # degrades the model frame's one-column code matrix to a vector, and
    # `as.matrix()` rebuilds it without a column name. Everything that names a
    # fixed effect then loses the term: `fe_factors()` hands `model.matrix()` a
    # data frame with no names and CR2 dies on `~ 0 + .`, the absorbed effects
    # come back as "1", "2", "3" instead of "g1", "g2", "g3", and `predict()`
    # rejects its own newdata. `fe_level_names` is captured before the model
    # frame and keeps its names, so take them from there and the two cannot
    # disagree. 1.0.6 lost the name here too and fell back to "V1".
    # Guarded: assigning the attribute duplicates the whole code matrix, and
    # in the ordinary case the names are already right.
    if (!identical(colnames(ret[["fixed_effects"]]), names(fe_level_names))) {
      colnames(ret[["fixed_effects"]]) <- names(fe_level_names)
    }
    # A level can disappear between capture and here, either because every one
    # of its rows was dropped for missingness or because the factor arrived
    # carrying levels it never used. Downstream code sizes a rank correction
    # off the number of levels, so an absent level must not be counted, and
    # fe_leverage() indexes by code and needs them contiguous. Renumber only
    # the columns that actually have a gap.
    #
    # The codes are positive and run to at most their own maximum, so a gap is
    # a zero count in `tabulate()`, which reads the column once into a bin
    # vector the size of the factor. `sort(unique(col))` answered the same
    # question by hashing all n observations: 5x the time and 1.4 MB per
    # column at n = 100,000.
    for (k in seq_len(ncol(ret[["fixed_effects"]]))) {
      col <- ret[["fixed_effects"]][, k]
      counts <- tabulate(col)
      if (any(counts == 0L)) {
        u <- which(counts > 0L)
        ret[["fixed_effects"]][, k] <- match(col, u)
        fe_level_names[[k]] <- fe_level_names[[k]][u]
      }
    }
  }
  ret[["fe_level_names"]] <- fe_level_names
  ret[["fe_formula"]] <- fe_formula

  ret[["terms"]] <- attr(mf, "terms")
  dcs <- attr(ret[["terms"]], "dataClasses")
  drop_vars <- c("(block)", "(cluster)", "(fixed_effects)")
  attr(ret[["terms"]], "dataClasses") <- dcs[setdiff(names(dcs), drop_vars)]
  ret[["xlevels"]] <- .getXlevels(ret[["terms"]], mf)

  # lm's na.action(): the rows dropped for a missing value, in any variable the
  # fit used, as class "omit". The detail of which variable dropped each row
  # served the warnings above and is not part of it.
  na_act <- attr(mf, "na.action")
  if (!is.null(na_act)) {
    attr(na_act, "why_omit") <- NULL
    class(na_act) <- "omit"
  }
  ret[["na.action"]] <- na_act

  return(ret)
}

# The fixed effects as a data frame of factors, rebuilt from the integer codes
# and the level names. Only `model.matrix()` needs factors, so this is on the
# CR2 path and the instrument-demeaning path and nowhere else; everything on
# the ordinary path works from the codes directly.
#' @noRd
fe_factors <- function(model_data) {
  codes <- model_data[["fixed_effects"]]
  lv <- model_data[["fe_level_names"]]
  out <- lapply(seq_len(ncol(codes)), function(k) {
    factor(codes[, k], levels = seq_along(lv[[k]]), labels = lv[[k]])
  })
  stats::setNames(as.data.frame(out, stringsAsFactors = FALSE), colnames(codes))
}

# A column the fixed effects absorb entirely should demean to zero, and under a
# single factor it does. Under several, alternating projections leave rounding
# residue whose size depends on the order the factors are swept: a regressor
# constant within the levels of `b` comes back exactly zero when `b` is swept
# first and as ~1e-9 noise when `a` is (#434). The rank test then normalizes
# that noise to unit length and keeps it as a predictor, and under CR2 the
# Satterthwaite degrees of freedom collapse. stats::lm() with explicit dummies
# compares each column's residual against its OWN norm before projection
# (LINPACK dqrdc2, tol 1e-7), so the same test is applied here: a column whose
# demeaned norm falls below 1e-7 of its original is set to exactly zero, and the
# rank test downstream drops it as collinear. Norms are in the weighted metric
# the fit uses.
#' @noRd
zero_absorbed_columns <- function(X_dm, X_orig, w, tol = 1e-7) {
  if (!ncol(X_dm)) return(X_dm)
  sw <- if (length(w)) sqrt(w) else 1
  before <- sqrt(colSums((sw * X_orig)^2))
  after <- sqrt(colSums((sw * X_dm)^2))
  absorbed <- after <= tol * before
  if (any(absorbed)) X_dm[, absorbed] <- 0
  X_dm
}

# Demean outcome and design matrix by fixed effects (Frisch-Waugh-Lovell).
# FE demeaning via alternating projections in C++ (demean_cpp in lm_robust_helper.cpp).
# One-way FE converges in exactly 1 iteration; multi-way iterates to eps = 1e-8.
# Returns model_data with demeaned outcome and design matrix (intercept absorbed).
#' @importFrom stats ave
#' @noRd
demean_fes <- function(model_data) {
  codes     <- model_data[["fixed_effects"]]
  fe_codes  <- lapply(seq_len(ncol(codes)), function(k) codes[, k])
  fe_levels <- vapply(model_data[["fe_level_names"]], length, 0L)
  # At this point model_data[["weights"]] is the RAW weight vector (not yet
  # sqrt-transformed: that happens in lm_robust_fit / prep_lm_data).
  # WLS group means use raw weights as the metric.
  w       <- model_data[["weights"]] %||% numeric(0L)
  has_int <- attr(model_data$terms, "intercept")

  y_dm <- demean_cpp(as.matrix(model_data[["outcome"]]), fe_codes, w)
  converged <- attr(y_dm, "converged")
  iters <- attr(y_dm, "iterations")
  attributes(y_dm) <- attributes(y_dm)[c("dim")]
  colnames(y_dm) <- colnames(model_data[["outcome"]])
  model_data[["outcome"]] <- y_dm

  X         <- model_data[["design_matrix"]]
  keep_cols <- if (has_int) colnames(X) != "(Intercept)" else rep(TRUE, ncol(X))
  X_sub     <- if (all(keep_cols)) X else X[, keep_cols, drop = FALSE]
  # Kept so lm_robust can recover the absorbed group effects, which predict()
  # needs and which are otherwise unrecoverable once X is demeaned.
  model_data[["Xoriginal"]] <- X_sub
  model_data[["design_matrix"]] <- if (ncol(X_sub) > 0L) {
    X_dm <- demean_cpp(X_sub, fe_codes, w)
    converged <- converged && attr(X_dm, "converged")
    iters <- max(iters, attr(X_dm, "iterations"))
    attributes(X_dm) <- attributes(X_dm)[c("dim")]
    colnames(X_dm) <- colnames(X_sub)
    zero_absorbed_columns(X_dm, X_sub, w)
  } else {
    X_sub
  }

  # Alternating projections are exact in one sweep for a single factor and
  # converge geometrically for several, at a rate set by how well connected the
  # factors are. A weakly connected design can still be moving when the sweeps
  # run out, and the coefficients are then wrong rather than approximate: on a
  # 300-worker by 30-firm design the absorbed coefficient came back 1.451460
  # against 1.450478 from `lm()` and from `fixest`, with no signal at all.
  if (!converged) {
    warning(
      "The fixed-effects demeaning did not converge in ", iters, " sweeps, so ",
      "the coefficients and standard errors below are not the absorbed fit's ",
      "answers. This happens when the fixed-effect factors are weakly ",
      "connected. Replace `fixed_effects` with explicit factor terms in the ",
      "formula to fit the same model without the iteration."
    )
  }

  model_data[["fe_levels"]] <- fe_levels
  # `fe_level_names` needs no repair here any more. It is captured in the order
  # the data had and renumbered alongside the codes in clean_model_data(), so
  # by this point its order and its membership are both already right.
  # `fe_codes` and the raw weights are what fe_leverage() needs, and it is
  # called only when the requested se_type wants it.
  model_data[["fe_codes"]] <- fe_codes
  model_data
}

# Per-observation leverage contributed by the absorbed fixed effects, exactly:
# the diagonal of P_D, the projection onto the span of the FE dummies.
#
# The hat values of the full design decompose as
#
#   P_[X | D] = P_D + P_{M_D X}
#
# so h_ii = (this vector) + the hat value of the DEMEANED X, which the fitter
# already computes. That is what makes HC2 and HC3 available under
# `fixed_effects` without ever materialising the n-by-g dummy matrix.
#
# For ONE factor P_D is diagonal and this is just w_i / sum(w in group i).
#
# For TWO OR MORE it is not, but it is still cheap. Write D with the factor
# that has the MOST levels in full dummies and the rest contrast-coded; then
# A = D'WD has a diagonal leading block, and block inversion needs only the
# Schur complement S, which is `sum_{k>1}(g_k - 1)` square -- as small as the
# design allows. `col(D)`, and so P_D, does not depend on that choice.
#
# S is inverted through its eigendecomposition rather than a solve, so a
# DISCONNECTED design (where D is rank deficient) gives the pseudo-inverse and
# the right projection anyway.
#
# An earlier version of this file recorded that no such decomposition existed
# beyond one factor. What had been tested was the sum of each factor's own
# within-group share, which ignores the cross terms and is wrong in the third
# decimal place. The identity above is exact; see test_fe_leverage.R.
# Returns a list with `rank`, the exact rank of the FE design, and `leverage`,
# `diag(P_D)` -- or NULL for the leverage when `leverage = FALSE`, since only
# HC2 and HC3 need the vector while every se_type needs the rank, and the
# vector's per-observation gathers are the expensive part.
#' @noRd
fe_leverage <- function(fe_codes, w = NULL, leverage = TRUE) {
  n <- length(fe_codes[[1L]])
  # An unweighted fit does not need the weight vector materialised at all on
  # the one-way path, which is the common one: the group sums are counts, and
  # `w / A11[a]` is `1 / A11[a]`. The `rep(1, n)` is deferred to the multi-way
  # branch below, which does index into it.
  unweighted <- is.null(w) || length(w) == 0L
  g <- vapply(fe_codes, max, 0L)

  ord <- order(g, decreasing = TRUE)
  fe_codes <- fe_codes[ord]
  g <- g[ord]

  a <- fe_codes[[1L]]
  g1 <- unname(g[1L])
  # The codes are contiguous 1..g1, so unweighted group sums are exactly
  # `tabulate()`. `rowsum()` hashes all n observations to rediscover the
  # groups: 0.67 ms and 2.2 MB against 0.03 ms at n = 100,000.
  A11 <- if (unweighted) {
    as.double(tabulate(a, nbins = g1))
  } else {
    as.vector(rowsum(w, a, reorder = TRUE))
  }
  # A group whose every weight is 0 is not in the fit: it contributes a zero
  # row and column to A, so it adds nothing to the rank, and its leverage is 0.
  # Dividing by its zero group sum gave NaN, which the multi-way eigen
  # decomposition below refused ("infinite or missing values in 'x'") and the
  # one-way rank counted as a level. Every code has at least one row, so
  # unweighted the sums are all positive.
  A11_pos <- A11 > 0
  A11_inv <- ifelse(A11_pos, 1 / A11, 0)
  g1_rank <- sum(A11_pos)

  K <- length(g)
  offs <- if (K > 1L) cumsum(c(0L, g[-1L] - 1L)) else 0L
  p <- offs[K]

  # `p` is the number of contrast columns the factors after the first
  # contribute. A factor with a single level contributes none: it is an
  # intercept, and the first factor's full dummies already span it. When every
  # later factor is like that -- and when there is only one factor at all --
  # the design reduces to the one-way case, where P_D is diagonal.
  if (p == 0L) {
    return(list(rank = g1_rank,
                leverage = if (!leverage) NULL
                           else if (unweighted) A11_inv[a]
                           else w * A11_inv[a]))
  }
  ck <- lapply(2:K, function(k) fe_codes[[k]])

  # The contrast codes: level 1 of each later factor is the reference and maps
  # to 0, which xtab_cpp() skips. That is the same set of observations the
  # `keep` masks select, without materialising the subsets.
  cc_codes <- lapply(ck, function(z) z - 1L)
  nlev <- g[-1L] - 1L
  # Empty means unweighted, so no unit weight vector is built for the pass.
  wv <- if (unweighted) numeric(0) else w

  A12 <- matrix(0, g1, p)
  for (k in seq_len(K - 1L)) {
    A12[, offs[k] + seq_len(nlev[k])] <-
      xtab_cpp(a, cc_codes[[k]], g1, nlev[k], wv)
  }

  A22 <- matrix(0, p, p)
  for (k in seq_len(K - 1L)) {
    rows_k <- offs[k] + seq_len(nlev[k])
    for (l in k:(K - 1L)) {
      cols_l <- offs[l] + seq_len(nlev[l])
      block <- xtab_cpp(cc_codes[[k]], cc_codes[[l]], nlev[k], nlev[l], wv)
      A22[rows_k, cols_l] <- A22[rows_k, cols_l] + block
      if (l != k) A22[cols_l, rows_k] <- A22[cols_l, rows_k] + t(block)
    }
  }

  C <- A12 * A11_inv
  es <- eigen(A22 - crossprod(A12, C), symmetric = TRUE)
  tol <- max(es$values, 0) * 1e-12
  # rank(D) = g1 + rank(S): the leading block of A is diagonal, so it
  # contributes one per positive group sum, and the Schur complement
  # contributes the rest. The
  # eigenvalues are already here, so the exact rank of a nested or disconnected
  # FE design costs nothing extra. The nominal `sum(levels) - K + 1` overstates
  # it whenever one factor is partly spanned by the others.
  rank_S <- sum(es$values > tol)
  if (!leverage) {
    return(list(rank = g1_rank + rank_S, leverage = NULL))
  }
  # Only the leverage vector reads these, and every se_type except HC2 and HC3
  # returns above without it. They are two n-length vectors per later factor.
  keep <- lapply(ck, function(z) z > 1L)
  colof <- lapply(seq_len(K - 1L), function(k) offs[k] + ck[[k]] - 1L)
  S_inv <- es$vectors %*% (ifelse(es$values > tol, 1 / es$values, 0) * t(es$vectors))
  Tm <- C %*% S_inv
  q <- rowSums(Tm * C)

  cross <- numeric(n)
  quad <- numeric(n)
  for (k in seq_len(K - 1L)) {
    kp <- keep[[k]]
    cross[kp] <- cross[kp] + Tm[cbind(a[kp], colof[[k]][kp])]
    for (l in seq_len(K - 1L)) {
      kl <- kp & keep[[l]]
      if (any(kl)) {
        quad[kl] <- quad[kl] + S_inv[cbind(colof[[k]][kl], colof[[l]][kl])]
      }
    }
  }

  lev <- A11_inv[a] + q[a] - 2 * cross + quad
  list(rank = g1_rank + rank_S,
       leverage = if (unweighted) lev else w * lev)
}

# The rank `se_type = "stata_nested"` counts in K: that of the fixed effects
# left once every factor nested in the cluster variable is set aside, which is
# how Stata's `xtreg, fe` and `reghdfe` and fixest's `fixef.K = "nested"` count
# them. Nesting is a property of a whole factor, as in fixest: a factor is set
# aside only when every one of its levels sits inside a single cluster, so a
# factor with some levels inside one cluster and some spread across several
# keeps all of them. The absorbed intercept is always counted, so a fit whose
# every factor is nested has K = rank(X) + 1, which is what `xtreg` and fixest
# both report. On the #337 data, two-way effects of 97 countries and 25 years
# clustered by country, this is 25 against `fe_rank`'s 121, and the standard
# error moves from 0.0136232 to Stata's 0.0133478.
#' @noRd
fe_rank_unnested <- function(fe_codes, cluster, w = NULL, fe_rank) {
  # A zero-weight row is not an observation, so it cannot break a nesting.
  rows <- if (is.null(w)) seq_along(cluster) else which(w > 0)
  cl <- match(cluster[rows], unique(cluster[rows]))
  nested <- vapply(fe_codes, function(f) {
    f <- f[rows]
    # Nested exactly when no level pairs with more than one cluster.
    length(unique(f + max(f) * (cl - 1))) == length(unique(f))
  }, logical(1))
  if (!any(nested)) return(fe_rank)
  if (all(nested)) return(1L)
  fe_leverage(fe_codes[!nested], w, leverage = FALSE)[["rank"]]
}

# HC2, HC3 and CR2 are built from the hat values of the full [X | FE dummies]
# design. Under a single factor those decompose into `fe_leverage` (see
# demean_fes) and no dummy matrix is needed, but under two or more factors, and
# for CR2 under any number, there is no such shortcut: the dummies have to be
# materialised, exactly as estimatr 1.0.6 did. That costs roughly O(g^3) in the
# number of levels, so it is built only when the requested `se_type` actually
# needs it and never to satisfy a default.
#' @importFrom stats model.matrix
#' @noRd
fe_dummy_matrix <- function(model_data) {
  fe_df     <- fe_factors(model_data)
  fe_levels <- vapply(fe_df, nlevels, 0L)

  # A factor with one level contributes an intercept, not a set of contrasts,
  # and model.matrix() would return a zero-column matrix for it. Alongside
  # other factors its span is already inside theirs, so it is dropped; on its
  # own the intercept column is the whole design. fe_leverage() takes the same
  # view, so every se_type answers the same question.
  if (any(fe_levels == 1L)) {
    if (all(fe_levels == 1L)) {
      return(matrix(
        1,
        nrow  = nrow(fe_df),
        ncol  = 1L,
        dimnames = list(rownames(fe_df),
                        paste0(names(fe_df)[1L], levels(fe_df[[1L]])))
      ))
    }
    fe_df <- fe_df[, fe_levels > 1L, drop = FALSE]
  }

  model.matrix(~ 0 + ., data = fe_df)
}

# Whether a fit needs the dummy matrix above. `se_type` here is the value the
# user asked for, before check_se_type() fills in a default: a default must
# never trigger the expansion, which is what keeps absorption fast.
#' @noRd
needs_fe_dummies <- function(se_type, df_type = NULL, clustered = FALSE) {
  # HC2 and HC3 come from fe_leverage() for any number of factors. CR2 needs
  # the whole per-cluster block of the hat matrix, not just its diagonal, and
  # has no such decomposition, so it is the only case left that expands. HC2's
  # Satterthwaite degrees of freedom are computed as CR2's, so they expand too;
  # `se_type` may still be NULL here, which is HC2 without clusters.
  isTRUE(se_type %in% c("CR2", "CR3")) ||
    (identical(df_type, "satterthwaite") && !clustered &&
       (is.null(se_type) || identical(se_type, "HC2")))
}

# Whether the fit wants the leverage vector. It is asked before check_se_type()
# has resolved a NULL `se_type`, so the default has to be worked out here too:
# HC2 without clusters, CR0 with them. Answering TRUE for a clustered fit built
# a whole leverage vector that nothing then read.
#' @noRd
needs_fe_leverage <- function(se_type, clustered = FALSE) {
  if (is.null(se_type)) return(!clustered)
  se_type %in% c("HC2", "HC3")
}

# The model frame's row names are carried once, in `model_data[["obs_names"]]`,
# and attached once, to `fitted.values`. Nothing between the two carries them:
# an n-length character vector on every derived object was two thirds of a
# plain fit at n = 100,000. The fixed-effects paths rebuild `fitted.values`
# after lm_return() has already done this, so they have to do it again, and
# this is the one place that knows how.
#' @noRd
attach_obs_names <- function(x, model_data) {
  nms <- model_data[["obs_names"]]
  if (is.null(nms)) return(x)
  if (is.matrix(x)) rownames(x) <- nms else names(x) <- nms
  x
}

# Demean an arbitrary matrix by the same FE structure as model_data.
# Used in iv_robust to demean the instrument matrix.
demean_matrix_by_fes <- function(mat, model_data) {
  codes    <- model_data[["fixed_effects"]]
  fe_codes <- lapply(seq_len(ncol(codes)), function(k) codes[, k])
  w        <- model_data[["weights"]] %||% numeric(0L)
  has_int  <- !is.null(colnames(mat)) && "(Intercept)" %in% colnames(mat)

  orig_colnames <- colnames(mat)
  mat_orig <- mat
  mat <- demean_cpp(mat, fe_codes, w)
  # demean_fes() has already warned about a failure to converge on the same
  # codes and weights, so this one only strips the bookkeeping.
  attributes(mat) <- attributes(mat)[c("dim")]
  colnames(mat) <- orig_colnames
  mat <- zero_absorbed_columns(mat, mat_orig, w)
  if (has_int) mat <- mat[, colnames(mat) != "(Intercept)", drop = FALSE]
  mat
}

# The three-part IV formula `y ~ ex | en | in`, ivreg's syntax since 0.6,
# names the exogenous regressors once. fixest's `y ~ ex | en ~ in` is not
# accepted. Everything downstream reads
# the two-part form, so it is rewritten here as `y ~ en + ex | in + ex`, the
# order ivreg rewrites it in, so that the coefficients come out in ivreg's (and
# fixest's and Stata's) order, endogenous first. One- and two-part formulas
# pass through untouched.
iv_two_part_formula <- function(formula) {
  f <- Formula::as.Formula(formula)
  n_rhs <- length(f)[2L]
  if (n_rhs > 3L) {
    stop(
      "An IV `formula` has at most three parts on the right-hand side, ",
      "`y ~ exogenous | endogenous | instruments`; this one has ", n_rhs, ".",
      call. = FALSE
    )
  }
  if (n_rhs < 3L) return(formula)
  # Pasting the parts, rather than collapsing them with Formula, keeps the
  # result free of the parentheses `x + (z1 + z2)` that `formula(fit)` and the
  # first-stage calls would otherwise print.
  part <- function(i) deparse1(formula(f, lhs = 0L, rhs = i)[[2L]])
  ex <- part(1L)
  stats::as.formula(
    paste(deparse1(formula[[2L]]), "~", part(2L), "+", ex, "|", part(3L), "+", ex),
    env = environment(formula)
  )
}
