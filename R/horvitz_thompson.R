#' Horvitz-Thompson Estimator with Inverse Probability Weighting
#'
#' Estimates treatment effects via inverse probability weighting when
#' treatment assignment probabilities are known. Supports all
#' `randomizr` designs as well as arbitrary designs supplied via a
#' permutation matrix.
#'
#' @details With more than two arms, `condition1` and `condition2`
#'   select the contrast, and the estimand remains the average treatment
#'   effect over all N units the design covers. The estimator therefore
#'   divides by N, not by the number of units landing in the two conditions,
#'   and the variance uses the joint assignment probabilities implied by the
#'   arm sizes. `data` must hold one row per unit of the design, in the
#'   design's order, including units assigned to arms outside the contrast.
#'
#'   Some designs can leave a condition with no units. Given an
#'   `ra_declaration`, an empty condition contributes zero to the point
#'   estimate, as the Horvitz-Thompson estimator requires to be unbiased over
#'   all of the design's assignments. The standard error is then `NA`, with a
#'   warning. An empty condition is an error if the design always assigns units
#'   to it, or if rows were dropped for missing values.
#'
#' @param formula (required) A formula `Y ~ Z`, with one outcome and one
#'   right-hand-side variable, the treatment. Covariates are refused: the
#'   estimator does not adjust for them.
#' @param data (optional) A `data.frame` with one row per unit of the design.
#' @param condition_prs (required) Treatment probability specification. One of:
#'   \itemize{
#'     \item An `ra_declaration` from `randomizr`: \strong{strongly
#'       preferred.}  All standard designs (simple/Bernoulli, complete,
#'       blocked, clustered, blocked-and-clustered, and arbitrary permutation
#'       matrices) are supported, and the variance estimator uses exact
#'       design-aware joint inclusion probabilities. Any design for which
#'       you know the block structure, cluster structure, marginal treatment
#'       probabilities, and whether randomization is simple or complete can
#'       be expressed as `declare_ra(blocks = bl, clusters = cl,
#'       prob = pi, simple = FALSE)`. There is no parametric design that
#'       requires the alternatives below. For fully custom designs, use
#'       `declare_ra(permutation_matrix = perm)`.
#'     \item A named numeric vector of marginal condition probabilities,
#'       e.g. `c("0" = 0.4, "1" = 0.6)`. The variance is
#'       Young's simple-randomization bound, which assumes each unit was
#'       assigned independently of the others (Bernoulli randomization).
#'       The probabilities say nothing about dependence between units, so
#'       under any other design the bound can be too large or too small. It
#'       is far too small when clusters were assigned: use an
#'       `ra_declaration`. A standard error computed this way warns, once
#'       per session. A unit's probabilities across the conditions given may
#'       not exceed 1, and must equal 1 when every condition in the data is
#'       given.
#'     \item A two-column matrix or data frame of per-unit probabilities with
#'       columns named by condition labels. Same variance, and same assumption
#'       of independent assignment, as the named vector above.
#'   }
#' @param condition1 (optional) Label of the control condition (first sorted condition
#'   by default). With an `ra_declaration` the default comes from the declared
#'   conditions, and both labels are required if it has more than two.
#' @param condition2 (optional) Label of the treatment condition (second sorted
#'   condition by default, as for `condition1`).
#' @param se_type (optional) `"youngs"` (default) or `"none"`.
#' @param ci (optional) Logical; whether to compute p-values and confidence intervals.
#' @param alpha (optional) Significance level, 0.05 by default.
#' @param alternative (optional) The alternative hypothesis: `"two.sided"`
#'   (default), `"greater"` (the difference, `condition2` minus `condition1`, exceeds zero), or `"less"`. A one-sided
#'   test puts all of `alpha` in one tail, so its p-value is from that tail and
#'   its confidence interval is unbounded on the other side, as in
#'   [stats::t.test()]. Decide the direction before seeing the data.
#'
#' @return An object of class `"horvitz_thompson"` with fields
#'   `coefficients`, `std.error`, `statistic`,
#'   `p.value`, `conf.low`, `conf.high`, `df`, `alpha`, `alternative`,
#'   `nobs` (the number of units in the design, including any arms
#'   outside the contrast), `vcov`, `se_type`, `condition1`,
#'   `condition2`, `outcome`, and `term`.
#'
#' @examples
#' set.seed(40)
#' dat <- data.frame(y = rnorm(100), z = rep(0:1, 50))
#'
#' # A named vector of condition probabilities gives the variance for
#' # independent (Bernoulli) assignment
#' horvitz_thompson(y ~ z, data = dat, condition_prs = c("0" = 0.5, "1" = 0.5))
#'
#' # Passing the randomization declaration instead is what buys the
#' # design-aware variance, and it is the recommended form
#' if (requireNamespace("randomizr", quietly = TRUE)) {
#'   decl <- randomizr::declare_ra(N = 100, m = 50)
#'   dat$z2 <- randomizr::conduct_ra(decl)
#'   print(horvitz_thompson(y ~ z2, data = dat, condition_prs = decl))
#'
#'   # Blocked and clustered designs need no extra arguments: the declaration
#'   # already carries the structure
#'   bl <- rep(1:4, each = 25)
#'   decl_bl <- randomizr::declare_ra(blocks = bl, prob = 0.4)
#'   dat$z3 <- randomizr::conduct_ra(decl_bl)
#'   print(horvitz_thompson(y ~ z3, data = dat, condition_prs = decl_bl))
#'
#'   # Any two arms of a multi-arm design can be contrasted, with the estimand
#'   # still defined over all N units
#'   decl3 <- randomizr::declare_ra(N = 100, conditions = c("a", "b", "c"))
#'   dat$z4 <- randomizr::conduct_ra(decl3)
#'   print(horvitz_thompson(y ~ z4, data = dat, condition_prs = decl3,
#'                          condition1 = "a", condition2 = "c"))
#' }
#'
#' @export
horvitz_thompson <- function(formula,
                              data,
                              condition_prs = NULL,
                              condition1 = NULL,
                              condition2 = NULL,
                              se_type = "youngs",
                              ci = TRUE,
                              alpha = 0.05,
                              alternative = c("two.sided", "less", "greater")) {

  se_type <- match.arg(se_type, c("youngs", "none"))
  alternative <- match.arg(alternative)

  # ---- parse formula and data ----

  data_q <- rlang::enquo(data)
  data_df <- if (rlang::quo_is_missing(data_q)) NULL else rlang::eval_tidy(data_q)
  # `condition_prs = p` names a column of `data`, as it did in 1.x. Evaluated
  # outside `data`, a column name was "not found", or found a same-named object
  # in the caller's workspace and used it without a word.
  cpr_q <- rlang::enquo(condition_prs)
  cpr <- if (rlang::quo_is_missing(cpr_q)) NULL else rlang::eval_tidy(cpr_q, data = data_df)

  m_formula <- rlang::eval_tidy(rlang::enquo(formula))
  stopifnot("`formula` must be a formula" = inherits(m_formula, "formula"))
  # The estimator read the first right-hand-side variable and fit on it, so
  # `y ~ z + x` was the fit on `z` with `x` dropped without a word.
  if (length(all.vars(rlang::f_rhs(m_formula))) > 1) {
    stop(
      "'formula' must have only one variable on the right-hand side: the ",
      "treatment variable.", call. = FALSE
    )
  }
  mf <- stats::model.frame(m_formula, data = data_df, na.action = stats::na.omit)
  Y  <- stats::model.response(mf)
  # `as.numeric()` on a matrix response flattens it, and the estimator then
  # read the first column and answered as if that were the only outcome.
  if (is.matrix(Y) && ncol(Y) > 1L) {
    stop("`horvitz_thompson()` takes one outcome; `", deparse(m_formula[[2L]]),
         "` has ", ncol(Y), ". Fit one model per outcome.", call. = FALSE)
  }
  Y  <- as.numeric(Y)
  Z  <- mf[[all.vars(m_formula[[3L]])[1L]]]

  # Track which original-data rows survived na.omit so we can index the
  # ra_declaration's probability matrix correctly when rows are dropped. The
  # declaration is indexed by ORIGINAL row, so the count of original rows is
  # what matters, not whether `data` was passed: this used to fall back to
  # post-drop positions whenever the variables came from the calling
  # environment, which silently paired each unit with another unit's
  # probabilities and moved both the estimate and its standard error.
  na_dropped <- attr(mf, "na.action")
  n_original <- if (!is.null(data_df)) {
    nrow(data_df)
  } else {
    nrow(mf) + length(na_dropped)
  }
  surv_idx <- if (is.null(na_dropped)) {
    seq_len(n_original)
  } else {
    setdiff(seq_len(n_original), as.integer(na_dropped))
  }

  if (inherits(cpr, "ra_declaration") &&
      nrow(cpr$probabilities_matrix) != n_original)
    stop("`condition_prs` declares ", nrow(cpr$probabilities_matrix),
         " units but the data has ", n_original, " rows. The declaration ",
         "must cover exactly the rows of the data, in the same order, so ",
         "that each unit is matched to its own assignment probabilities.")

  # The estimand is the average effect over every unit the assignment
  # probabilities refer to, so N is the whole analysis sample and not just
  # the units landing in the two conditions being contrasted. The two
  # coincide when the design has two arms.
  N <- nrow(mf)

  # ---- resolve conditions ----

  declared <- if (inherits(cpr, "ra_declaration")) ht_declared_conditions(cpr)
  undeclared <- if (!is.null(declared)) setdiff(as.character(unique(Z)), as.character(declared))
  if (length(undeclared) > 0L)
    stop("Treatment values (", paste(undeclared, collapse = ", "),
         ") not found in ra_declaration conditions: ",
         paste(declared, collapse = ", "), ".", call. = FALSE)

  # Taken from the arms observed, the default contrast changed with the
  # assignment whenever an arm could be empty.
  if (length(declared) > 2L && (is.null(condition1) || is.null(condition2)))
    stop("The declaration has ", length(declared), " conditions (",
         paste(declared, collapse = ", "), "). Name the two to compare with ",
         "`condition1` and `condition2`.", call. = FALSE)
  conds <- if (is.factor(Z)) levels(Z) else sort(unique(Z))
  if (!is.null(declared))
    conds <- if (all(declared %in% conds)) conds[conds %in% declared] else sort(declared)
  if (is.null(condition1)) condition1 <- conds[1L]
  if (is.null(condition2)) condition2 <- conds[2L]
  if (identical(as.character(condition1), as.character(condition2)))
    stop("`condition1` and `condition2` must be different conditions.")

  in12 <- Z == condition1 | Z == condition2
  Y <- Y[in12]; Z <- Z[in12]
  t2 <- which(Z == condition2); t1 <- which(Z == condition1)
  # An arm the design left empty contributes zero: refusing those assignments
  # averages the estimator over the others, where it is biased. An arm that lost
  # its units to missing values is not one the design left empty.
  empty_arm <- length(t2) == 0L || length(t1) == 0L
  if (empty_arm && (is.null(declared) || length(na_dropped) > 0L))
    stop("No units observed in one of the two conditions.")
  if (empty_arm) {
    empty <- c(condition1, condition2)[c(length(t1), length(t2)) == 0L]
    if (!ht_can_be_empty(cpr, match(as.character(empty), as.character(declared))))
      stop("No units observed in condition ", paste(empty, collapse = " or "),
           ", but the declared design always assigns some there. Check that the ",
           "declaration belongs to these data.", call. = FALSE)
  }

  # Row indices in the original data for the in-study (condition1/2) units
  row_idx <- surv_idx[in12]

  # ---- resolve probabilities and design ----

  prs <- ht_prs(cpr, condition1, condition2, row_idx, n_original, conds, surv_idx)

  # Checked here, after every format has been turned into per-unit
  # probabilities, so one check covers them all. Probabilities outside [0, 1]
  # went straight into the weights and came back as an ordinary-looking
  # estimate; a probability of 0 for a condition a unit was observed in divided
  # by zero and came back as NaN or Inf without a word.
  probabilities <- c(prs$pi1, prs$pi2)
  if (anyNA(probabilities)) {
    stop("`condition_prs` is missing for ", sum(is.na(prs$pi1) | is.na(prs$pi2)),
         " unit(s) in the analysis.", call. = FALSE)
  }
  if (!all(is.finite(probabilities)) || any(probabilities < 0 | probabilities > 1)) {
    stop("`condition_prs` gives assignment probabilities outside [0, 1].", call. = FALSE)
  }
  impossible <- c(sum(prs$pi1[t1] == 0), sum(prs$pi2[t2] == 0))
  if (any(impossible > 0)) {
    which_condition <- c(condition1, condition2)[impossible > 0][1L]
    stop(
      "`condition_prs` gives probability 0 of condition ", which_condition,
      " to ", impossible[impossible > 0][1L], " unit(s) observed in it, so ",
      "their inverse-probability weights are infinite. Check that the ",
      "probabilities belong to these data and this assignment.",
      call. = FALSE
    )
  }

  # The estimand averages both potential outcomes over every unit. A unit that
  # could never have been in one of the conditions has an outcome there that no
  # assignment reveals, so the estimator is biased for that average whatever
  # the unit was observed in.
  unsupported <- colSums(prs$all_units == 0, na.rm = TRUE)
  if (any(unsupported > 0)) {
    first <- which(unsupported > 0)[1L]
    stop(
      "`condition_prs` gives probability 0 of condition ",
      c(condition1, condition2)[first], " to ", unsupported[first],
      " unit(s), so the average effect over all units is not identified. ",
      "Restrict the data, and the design, to units that could have been ",
      "assigned to either condition.",
      call. = FALSE
    )
  }

  # Probabilities name each unit's chance of each condition and nothing about
  # whether units were assigned together, so the variance has to assume they
  # were not. Under complete random assignment of one of two units the
  # declaration gives the true variance of 4 and the same marginals give 2.
  # The point estimate needs only the marginals and is not affected.
  if (se_type == "youngs" && !inherits(cpr, "ra_declaration")) {
    rlang::warn(
      paste0(
        "The standard error from `condition_prs` probabilities assumes each ",
        "unit was assigned independently of the others. Under complete, ",
        "blocked, or clustered assignment it can be too small. Pass ",
        "`randomizr::declare_ra()` for the design actually used, with ",
        "`simple = TRUE` if assignment was independent. ",
        "This warning is shown once per session."
      ),
      .frequency = "once",
      .frequency_id = "estimatr_horvitz_thompson_marginal_variance"
    )
  }

  # ---- IPW outcomes and point estimate ----

  Y2 <- Y[t2] / prs$pi2[t2]
  Y1 <- Y[t1] / prs$pi1[t1]
  estimate <- (sum(Y2) - sum(Y1)) / N

  # ---- variance ----

  std.error <- NA_real_
  if (se_type == "youngs" && empty_arm) {
    warning("No units were assigned to one of the two conditions, which ",
            "contributes zero to the estimate. The standard error is NA.",
            call. = FALSE)
  } else if (se_type == "youngs") {
    var_est <- ht_youngs(Y2, Y1, N, prs, t2, t1)
    if (isTRUE(var_est >= 0)) {
      std.error <- sqrt(var_est)
    } else if (prs$design != "unknown") {
      # A conservative bound that comes out negative is a fact about this
      # realization, not a bug, but returning NA without a word made a design
      # whose variance is never estimable look like one that merely happened
      # to miss.
      warning(
        "The variance bound came out ",
        if (is.na(var_est)) "undefined" else "negative",
        " for this assignment, so the standard error is NA. This happens when ",
        "the design leaves the estimator's cross terms unidentified; a ",
        "declaration with the design's block and cluster structure, rather ",
        "than a bare permutation matrix, gives a variance that is estimable."
      )
    }
  }

  # ---- return ----

  term <- treatment_term(m_formula, condition1, condition2)
  vcov_mat <- matrix(std.error^2, 1L, 1L, dimnames = list(term, term))
  tested <- test_and_ci(estimate, std.error, df = Inf, alpha = alpha,
                        alternative = alternative)

  ret <- list(
    coefficients = setNames(estimate, term),
    std.error    = setNames(std.error, term),
    statistic    = setNames(if (ci) tested$statistic else NA_real_, term),
    p.value      = setNames(if (ci) tested$p.value else NA_real_, term),
    conf.low     = if (ci) tested$conf.low else NA_real_,
    conf.high    = if (ci) tested$conf.high else NA_real_,
    df           = setNames(NA_real_, term),
    alpha        = alpha,
    alternative  = alternative,
    nobs         = N,
    outcome      = deparse(m_formula[[2L]], nlines = 1L),
    term         = term,
    condition1   = condition1,
    condition2   = condition2,
    se_type      = se_type,
    vcov         = vcov_mat,
    call         = match.call()
  )
  class(ret) <- "horvitz_thompson"
  ret
}

# ---- probability resolver ----

# ra_custom may have empty conditions; fall back to prob_mat column names
ht_declared_conditions <- function(declaration) {
  if (length(declaration$conditions) > 0L) return(declaration$conditions)
  sub("^prob_", "", colnames(declaration$probabilities_matrix))
}

# Returns list(pi1, pi2, design, ...) where pi1/pi2 are per-unit vectors
# for the in-study (condition1 or condition2) units, and design carries
# whatever is needed for variance computation.
# all_units holds both probabilities for every analysed unit (all_idx), those in
# arms outside the contrast included, since the estimand averages over them.
# row_idx: integer vector of original-data row indices for the in-study units.
# Using original row indices (not model-frame logical) ensures correct
# probability lookup from pm even when rows were dropped via na.omit.
ht_prs <- function(cpr, condition1, condition2, row_idx, n_original, conditions,
                   all_idx) {

  if (inherits(cpr, "ra_declaration")) {
    pm     <- cpr$probabilities_matrix  # N_total × n_conditions
    cnames <- ht_declared_conditions(cpr)
    c1_col <- match(as.character(condition1), cnames)
    c2_col <- match(as.character(condition2), cnames)
    if (is.na(c1_col) || is.na(c2_col))
      stop("condition1/condition2 (", condition1, ", ", condition2,
           ") not found in ra_declaration conditions: ",
           paste(cnames, collapse = ", "), ".")
    pi1_full <- pm[row_idx, c1_col]
    pi2_full <- pm[row_idx, c2_col]
    prs <- ht_prs_declaration(cpr, pi1_full, pi2_full, row_idx,
                              c1_col, c2_col, condition1, condition2)
    prs$all_units <- pm[all_idx, c(c1_col, c2_col), drop = FALSE]
    return(prs)
  }

  # Every other format becomes a matrix of the two conditions' probabilities
  # with one row per row of the data, subset by `row_idx` in this one place.
  # Each format had been indexed on its own, and the matrix, data frame, and
  # vector formats were not indexed at all: after `na.omit()` or the arm filter
  # each surviving unit was paired with another unit's probabilities (#431).
  pm <- ht_unit_prs(cpr, condition1, condition2, n_original, conditions)
  list(pi1 = pm[row_idx, 1L], pi2 = pm[row_idx, 2L], design = "simple",
       all_units = pm[all_idx, , drop = FALSE])
}

ht_unit_prs <- function(cpr, condition1, condition2, n_original, conditions) {
  pair <- as.character(c(condition1, condition2))

  if (is.null(cpr))
    stop("Must supply `condition_prs`: an ra_declaration, named probability ",
         "vector, or per-unit probability matrix.")

  if (is.numeric(cpr) && is.null(dim(cpr))) {
    # What makes a vector one of condition probabilities is that its names ARE
    # condition labels, not that it is short: a per-unit vector carrying unit
    # names was read as one whenever the study had ten units or fewer, and
    # every unit then got condition 1's probability. Unit names 0 to n - 1
    # include both conditions' labels, so every name has to be a condition.
    if (!is.null(names(cpr)) && all(pair %in% names(cpr)) &&
        all(names(cpr) %in% as.character(conditions))) {
      check_condition_totals(
        matrix(cpr, 1L),
        all(as.character(conditions) %in% names(cpr))
      )
      return(matrix(cpr[pair], n_original, 2L, byrow = TRUE))
    }
    # A named vector of the wrong length is a named probability vector whose
    # names miss a condition, not a format problem.
    if (!is.null(names(cpr)) && length(cpr) != n_original) {
      stop(
        "`condition_prs` is a named probability vector, but its names (",
        paste(names(cpr), collapse = ", "), ") do not include both conditions (",
        condition1, ", ", condition2, ").",
        call. = FALSE
      )
    }
    if (length(cpr) != n_original) {
      stop(
        "`condition_prs` has ", length(cpr), " entries but the data has ",
        n_original, " rows. Per-unit probabilities need one entry for every ",
        "row of the data, in order, including rows dropped for missing values.",
        call. = FALSE
      )
    }
    # One probability per unit describes two conditions. With three, `1 - p`
    # is not the probability of `condition1`, and the estimate was wrong.
    if (length(conditions) > 2L) {
      stop(
        "`condition_prs` is a vector of per-unit treatment probabilities, ",
        "which describes two conditions, but the treatment has ",
        length(conditions), " (", paste(conditions, collapse = ", "), "). Pass a two-column matrix of per-unit ",
        "probabilities with columns named ", condition1, " and ", condition2,
        ", or an `ra_declaration`.",
        call. = FALSE
      )
    }
    return(cbind(1 - cpr, cpr))
  }

  if ((is.matrix(cpr) || is.data.frame(cpr)) && ncol(cpr) == 2L) {
    if (nrow(cpr) != n_original) {
      stop("`condition_prs` has ", nrow(cpr), " rows but the data has ",
           n_original, " rows. Per-unit probabilities need one row for every ",
           "row of the data, in order, including rows dropped for missing ",
           "values.", call. = FALSE)
    }
    cols <- match(pair, colnames(cpr))
    if (anyNA(cols))
      stop("condition1/condition2 not found in condition_prs column names.")
    pm <- as.matrix(cpr)[, cols, drop = FALSE]
    check_condition_totals(pm, length(conditions) == 2L)
    return(pm)
  }

  stop("Unrecognised `condition_prs` format.")
}

# A unit is in exactly one condition, so its probabilities across conditions
# sum to at most 1, and to exactly 1 when the conditions supplied are all the
# conditions there are. c("0" = 0.8, "1" = 0.8) was accepted and returned an
# estimate of 0.625 with a standard error of 1.71 on four units. Only the
# conditions observed in the data are known here, so a design with an arm no
# unit received needs a declaration. Rows with a missing probability are left
# to the missingness check that follows.
check_condition_totals <- function(prob_rows, covers_design) {
  tol <- sqrt(.Machine$double.eps)
  totals <- rowSums(prob_rows)
  over <- which(totals > 1 + tol)
  if (length(over)) {
    stop(
      "`condition_prs` gives ", length(over), " unit(s) a total probability ",
      "of ", format(signif(totals[over[1L]], 4L)), " across conditions. A unit ",
      "is assigned to exactly one condition, so the total cannot exceed 1.",
      call. = FALSE
    )
  }
  under <- which(totals < 1 - tol)
  if (covers_design && length(under)) {
    stop(
      "`condition_prs` gives ", length(under), " unit(s) a total probability ",
      "of ", format(signif(totals[under[1L]], 4L)), " across every condition ",
      "in the data. The probabilities of all conditions must sum to 1. If the ",
      "design has a condition that no unit was assigned to, pass an ",
      "`ra_declaration` instead.",
      call. = FALSE
    )
  }
  invisible()
}

# Whether some assignment of the design leaves every condition in `empty` (column
# positions) without a unit.
ht_can_be_empty <- function(decl, empty) {
  if (inherits(decl, "ra_custom")) {
    labels <- as.character(ht_declared_conditions(decl))[empty]
    in_empty <- matrix(as.character(decl$permutation_matrix) %in% labels,
                       nrow = nrow(decl$permutation_matrix))
    return(any(colSums(in_empty) == 0))
  }

  pm <- unname(decl$probabilities_matrix)
  assigned <- if (is.null(decl$clusters)) rep(TRUE, nrow(pm)) else !duplicated(decl$clusters)
  pm <- pm[assigned, , drop = FALSE]

  # Independent assignment, or a balancing formula without the intercept that
  # holds the counts: only a unit certain to be there rules it out.
  if (isTRUE(decl$simple))
    return(all(rowSums(pm[, -empty, drop = FALSE]) > 0))
  counts_vary <-
    (!is.null(decl$formula) && attr(stats::terms(decl$formula), "intercept") == 0)
  if (counts_vary)
    return(all(rowSums(pm[, empty, drop = FALSE]) < 1 - 1e-8))

  # Otherwise each arm's count, in each block, is its expected count rounded
  # down or up, so the arms left over need room for every unit.
  room_elsewhere <- function(group) {
    expected <- rowsum(pm, group)
    all(floor(expected[, empty] + 1e-8) == 0) &&
      all(rowSums(ceiling(expected[, -empty, drop = FALSE] - 1e-8)) >= tabulate(group))
  }
  block <- if (is.null(decl$blocks)) rep(1L, nrow(pm)) else
    as.integer(droplevels(as.factor(decl$blocks[assigned])))
  # Two-arm balanced assignment also holds the count over all blocks together.
  room_elsewhere(block) &&
    (!inherits(decl, "ra_balanced") || ncol(pm) > 2L || room_elsewhere(rep(1L, nrow(pm))))
}

ht_prs_declaration <- function(decl, pi1, pi2, row_idx,
                               c1_col, c2_col, condition1, condition2) {
  N_total <- nrow(decl$probabilities_matrix)

  if (inherits(decl, "ra_simple")) {
    return(list(pi1 = pi1, pi2 = pi2, design = "simple"))
  }

  if (inherits(decl, "ra_balanced"))
    return(ht_prs_balanced(decl, pi1, pi2, row_idx, c1_col, c2_col))

  if (inherits(decl, "ra_custom")) {
    perm  <- decl$permutation_matrix          # N_total × K of condition labels
    K     <- ncol(perm)
    ind1  <- (perm == condition1) * 1
    ind2  <- (perm == condition2) * 1
    # Full 2N × 2N joint prob matrix (condition1 rows 1:N, condition2 rows N+1:2N)
    full  <- tcrossprod(rbind(ind1, ind2)) / K
    # Subset to the in-study units using original-data row indices
    idx   <- row_idx
    n     <- length(idx)
    sub   <- full[c(idx, N_total + idx), c(idx, N_total + idx)]
    return(list(pi1 = pi1, pi2 = pi2, design = "custom",
                joint_mat = sub, n = n))
  }

  if (inherits(decl, "ra_blocked_and_clustered")) {
    blocks   <- decl$blocks[row_idx]
    # The variance aggregates to cluster level with tapply(), which groups by a
    # factor's LEVELS rather than by the values present. A factor `clusters`
    # therefore returned a sum of NA for every cluster absent from the arm,
    # which is every control cluster, and the whole variance came back NA under
    # a warning telling the user their design was the problem. Character keys
    # group by what is there. The estimate never used them, so only the
    # standard error was affected, and only for a factor.
    clusters <- ht_cluster_key(decl$clusters[row_idx])
    block_info <- ht_block_info(decl, TRUE, c1_col, c2_col)
    return(list(pi1 = pi1, pi2 = pi2, design = "blocked_clustered",
                blocks = blocks, clusters = clusters,
                block_info = block_info))
  }

  if (inherits(decl, "ra_blocked")) {
    blocks <- decl$blocks[row_idx]
    block_info <- ht_block_info(decl, FALSE, c1_col, c2_col)
    return(list(pi1 = pi1, pi2 = pi2, design = "blocked",
                blocks = blocks, block_info = block_info))
  }

  if (inherits(decl, "ra_clustered")) {
    clusters  <- ht_cluster_key(decl$clusters[row_idx])
    is_simple <- isTRUE(decl$simple)
    uniq_cl   <- !duplicated(decl$clusters)
    K         <- sum(uniq_cl)
    # Same for every cluster under complete cluster randomization
    pi2_k     <- decl$probabilities_matrix[uniq_cl, c2_col][1L]
    pi1_k     <- decl$probabilities_matrix[uniq_cl, c1_col][1L]
    return(list(pi1 = pi1, pi2 = pi2, design = "clustered",
                clusters = clusters, K = K,
                pi2_k = pi2_k, pi1_k = pi1_k,
                both_extra = ht_both_extra(decl$probabilities_matrix[1L, ], K, c1_col, c2_col),
                is_simple = is_simple))
  }

  # ra_complete (plain complete randomization)
  list(pi1 = pi1, pi2 = pi2, design = "complete",
       N_total = N_total, pi2_b = pi2[1L], pi1_b = pi1[1L],
       both_extra = ht_both_extra(decl$probabilities_matrix[1L, ], N_total, c1_col, c2_col))
}

# Balanced assignment. The units (or clusters) of a block that share their
# probabilities are exchangeable, so within a block the design is complete
# randomization. With two arms the count is also held over all blocks together,
# which ties the units left over in one block to those left over in another.
# With three or more arms the blocks are independent.
ht_prs_balanced <- function(decl, pi1, pi2, row_idx, c1_col, c2_col) {
  formula <- decl$formula
  N <- nrow(decl$probabilities_matrix)
  # A plain list: assigning into a declaration changes the caller's copy
  decl <- list(
    probabilities_matrix = decl$probabilities_matrix,
    blocks = if (is.null(decl$blocks)) rep(1L, N) else decl$blocks,
    clusters = decl$clusters
  )
  has_clusters <- !is.null(decl$clusters)
  assigned <- if (has_clusters) !duplicated(decl$clusters) else rep(TRUE, N)
  pm <- unname(decl$probabilities_matrix[assigned, , drop = FALSE])
  block <- as.character(decl$blocks[assigned])
  first <- match(names(table(decl$blocks)), block)
  units <- as.vector(table(decl$blocks[assigned]))
  prs <- pm[first, , drop = FALSE]

  same_within_block <- all(abs(pm - prs[match(block, block[first]), ]) < 1e-8)
  # Without an intercept in the balancing formula the counts are not held.
  counts_held <- is.null(formula) ||
    attr(stats::terms(formula), "intercept") == 1
  between <- if (ncol(pm) == 2L) {
    ht_between_blocks(prs[, c2_col], units)
  } else {
    arms_known <- vapply(seq_along(units), function(b) {
      !is.null(ht_pairs_left_over(ht_left_over(prs[b, ] * units[b])))
    }, logical(1))
    if (all(arms_known)) list()
  }

  if (!same_within_block || !counts_held || is.null(between)) {
    warning(
      "The standard error is NA. The variance needs the probability that two ",
      "units are assigned together, and this balanced design has no formula ",
      "for it. Estimate it from draws of the design instead: use ",
      "`condition_prs = randomizr::declare_ra(permutation_matrix = ",
      "replicate(10000, randomizr::conduct_ra(declaration)))`.",
      call. = FALSE
    )
    return(list(pi1 = pi1, pi2 = pi2, design = "unknown"))
  }

  # With a formula, assignment also tracks the formula's columns, which has no
  # closed form. Measured against the true sampling distribution over six fixed
  # populations, ignoring that ran from correct to twice too large, never below.
  if (!is.null(formula)) {
    warning(
      "This declaration balances covariates (", deparse(formula), "). ",
      "Horvitz-Thompson variance is computed as if assignment were complete ",
      "randomization, which ignores that constraint, so the standard error is ",
      "conservative. An exact variance for the cube design is not available; ",
      "see Deville and Tille (2005) for an approximation.",
      call. = FALSE
    )
  }

  out <- list(pi1 = pi1, pi2 = pi2,
              design = if (has_clusters) "blocked_clustered" else "blocked",
              blocks = decl$blocks[row_idx],
              block_info = ht_block_info(decl, has_clusters, c1_col, c2_col),
              between = between)
  if (has_clusters) out$clusters <- ht_cluster_key(decl$clusters[row_idx])
  out
}

# Fractional part of an expected count, ignoring rounding error
ht_left_over <- function(expected) {
  extra <- expected - floor(expected + 1e-8)
  ifelse(extra < 1e-8, 0, extra)
}

# Probability that groups b and c both get one more than the floor of their
# expected counts, when the total is held at the floor or ceiling of its own.
# NULL where that does not determine it.
ht_pairs_left_over <- function(extra) {
  open <- extra > 0
  k <- sum(open)
  total <- sum(extra)
  joint <- matrix(0, length(extra), length(extra))
  if (total <= 1 + 1e-8) return(joint)
  joint[open, open] <- if (total >= k - 1 - 1e-8) {
    outer(extra[open], extra[open], `+`) - 1
  } else if (diff(range(extra[open])) < 1e-8) {
    ht_joint_prs(total / k, 1 - total / k, k, 0)$p22
  } else {
    return(NULL)
  }
  joint
}

# Joint assignment probabilities of units in two different blocks of a two-arm
# balanced design. An empty list when the blocks are independent.
ht_between_blocks <- function(pi2, units) {
  expected <- pi2 * units
  extra <- ht_left_over(expected)
  if (sum(extra > 0) < 2) return(list())
  if (is.null(ht_pairs_left_over(extra))) return(NULL)
  # Expected product of two blocks' counts in one condition, per pair of units.
  # Each condition has its own, since 1 - pi_b - pi_c + p22 leaves rounding
  # error where p11 is zero.
  both_in <- function(expected) {
    extra <- ht_left_over(expected)
    counts <- outer(expected, expected) - outer(extra, extra) + ht_pairs_left_over(extra)
    counts / outer(units, units)
  }
  p22 <- both_in(expected)
  p21 <- outer(pi2, rep(1, length(pi2))) - p22
  list(p22 = p22, p11 = both_in(units - expected), p21 = p21, units = units)
}

# Grouping key for the cluster-level aggregations in the variance. See the
# ra_blocked_and_clustered branch above for what a factor did.
ht_cluster_key <- function(x) if (is.factor(x)) as.character(x) else x

# Build per-block design info from an ra_declaration (full design, not subset).
# Both condition columns are read from the probability matrix rather than
# taking pi1 = 1 - pi2, which only holds when the design has two arms.
ht_block_info <- function(decl, has_clusters, c1_col, c2_col) {
  pm       <- decl$probabilities_matrix     # N_total × n_conditions
  blk_full <- decl$blocks
  blk_tbl  <- table(blk_full)
  block_levels <- names(blk_tbl)

  if (has_clusters) {
    uniq_cl <- !duplicated(decl$clusters)
    cl_blks <- blk_full[uniq_cl]
    cl_pm   <- pm[uniq_cl, , drop = FALSE]
    cl_tbl  <- table(cl_blks)
    info <- lapply(block_levels, function(b) {
      pm_b <- cl_pm[match(b, as.character(cl_blks)), ]
      K_b <- as.integer(cl_tbl[b])
      list(N_b = as.integer(blk_tbl[b]), K_b = K_b,
           pi2_b = pm_b[[c2_col]], pi1_b = pm_b[[c1_col]],
           both_extra = ht_both_extra(pm_b, K_b, c1_col, c2_col))
    })
  } else {
    info <- lapply(block_levels, function(b) {
      pm_b <- pm[match(b, as.character(blk_full)), ]
      N_b <- as.integer(blk_tbl[b])
      list(N_b = N_b, pi2_b = pm_b[[c2_col]], pi1_b = pm_b[[c1_col]],
           both_extra = ht_both_extra(pm_b, N_b, c1_col, c2_col))
    })
  }
  names(info) <- block_levels
  info
}

# ---- joint probability helpers ----

# Probability that conditions `a` and `b` each receive one of the units left
# over when the arm sizes `prs * n` are not whole numbers. randomizr gives every
# arm floor(prs * n) units and gives one more to a set of arms drawn so that each
# arm is in it with probability equal to its fractional part. With unequal parts,
# a set's probability is proportional to the product of its arms' weights
# (conditional Poisson sampling). Through 2.0.1 randomizr drew those arms in
# sequence instead, which misses `prs` itself when the parts are unequal.
ht_both_extra <- function(prs, n, a, b) {
  extra <- prs * n - floor(prs * n + 1e-8)
  extra[extra < 1e-8] <- 0
  left <- round(sum(extra))
  if (left < 2 || extra[a] == 0 || extra[b] == 0) return(0)
  is_open <- extra > 0
  open <- extra[is_open]
  if (max(open) - min(open) < 1e-8) {
    k <- length(open)
    return(left * (left - 1) / (k * (k - 1)))
  }
  w <- ht_extra_weights(open * left / sum(open), left)
  pair <- cumsum(is_open)[c(a, b)]
  prod(w[pair]) * ht_sum_products(w[-pair], left - 2) / ht_sum_products(w, left)
}

# Sum over all sets of `k` elements of `w` of the product of the set.
ht_sum_products <- function(w, k) {
  total <- c(1, numeric(k))
  for (x in w) total <- total + x * c(0, total[-(k + 1)])
  total[k + 1]
}

# Weights under which a set of `left` arms, drawn with probability proportional
# to the product of its weights, holds each arm with probability `target`. The
# square root keeps the update from overshooting, which with two arms cycles
# forever.
ht_extra_weights <- function(target, left) {
  w <- target / (1 - target)
  for (iter in 1:1000) {
    others <- vapply(seq_along(w), function(i) ht_sum_products(w[-i], left - 1), numeric(1))
    p <- w * others / ht_sum_products(w, left)
    if (max(abs(p - target)) < 1e-12) return(w)
    w <- w * sqrt(target / (1 - target) * (1 - p) / p)
  }
  stop("Could not compute the joint assignment probabilities of this design.", call. = FALSE)
}

# Joint assignment probabilities of two distinct units under complete
# randomization of n units: both in condition2, both in condition1, and one in
# each. Arm sizes that are not whole numbers are realized as the floor or one
# more, so the expected counts of pairs average over that draw. Putting the
# expected size into m(m - 1) instead understates the pairs, and with three
# arms of a block of ten it gave standard errors a third too small.
ht_joint_prs <- function(pi2, pi1, n, both_extra) {
  if (n < 2) return(list(p22 = 0, p11 = 0, p21 = 0))
  m2 <- floor(pi2 * n + 1e-8)
  m1 <- floor(pi1 * n + 1e-8)
  # Rounding error in r would give a pair that is never seen a probability
  # above zero
  r2 <- ht_left_over(pi2 * n)
  r1 <- ht_left_over(pi1 * n)
  pairs <- n * (n - 1)
  list(
    p22 = (m2 * (m2 - 1) + 2 * m2 * r2) / pairs,
    p11 = (m1 * (m1 - 1) + 2 * m1 * r1) / pairs,
    p21 = (m2 * m1 + m2 * r1 + m1 * r2 + both_extra) / pairs
  )
}

# Young's bound contribution from one completely randomized group of n units
# (a whole sample, a block, or a set of clusters). Y2_g and Y1_g are the IPW
# outcomes of the group's units in each condition. Returns the numerator; the
# caller divides by N^2 once.
ht_group_contrib <- function(Y2_g, Y1_g, pi2, pi1, n, both_extra) {
  jpr <- ht_joint_prs(pi2, pi1, n, both_extra)
  S2 <- sum(Y2_g); Q2 <- sum(Y2_g^2)
  S1 <- sum(Y1_g); Q1 <- sum(Y1_g^2)
  # Young's coefficient, 1 - pi_i pi_j / pi_ij, for a pair the design can show.
  # A pair it can never show is not identified: Young's inequality bounds it, as
  # in ht_var_custom(), by y_i^2 once per partner, estimated by
  # Z_i y_i^2 / pi_i, which is pi_i * Y_i^2.
  coefficient <- function(a, b, p) if (p > 0) 1 - a * b / p else 0
  hidden <- function(p) if (p > 0) 0 else n - 1
  Q2 + Q1 +
    coefficient(pi2, pi2, jpr$p22) * (S2^2 - Q2) +
    coefficient(pi1, pi1, jpr$p11) * (S1^2 - Q1) -
    2 * coefficient(pi2, pi1, jpr$p21) * S2 * S1 +
    (hidden(jpr$p22) + hidden(jpr$p21)) * pi2 * Q2 +
    (hidden(jpr$p11) + hidden(jpr$p21)) * pi1 * Q1
}

# Young's bound contribution from pairs of units in different blocks, for blocks
# that are not independent. S and Q are each block's sums of the IPW outcomes and
# of their squares. The terms are those of ht_group_contrib().
ht_between_contrib <- function(S2, Q2, S1, Q1, pi2, pi1, between) {
  term <- function(p, a, b, Sa, Sb) {
    coefficient <- ifelse(p > 0, 1 - outer(a, b) / p, 0)
    diag(coefficient) <- 0
    sum(coefficient * outer(Sa, Sb))
  }
  hidden <- function(p) {
    never <- p == 0
    diag(never) <- FALSE
    drop(never %*% between$units)
  }
  term(between$p22, pi2, pi2, S2, S2) + term(between$p11, pi1, pi1, S1, S1) -
    2 * term(between$p21, pi2, pi1, S2, S1) +
    sum((hidden(between$p22) + hidden(between$p21)) * pi2 * Q2) +
    sum((hidden(between$p11) + hidden(t(between$p21))) * pi1 * Q1)
}

# ---- Young's inequality variance ----

ht_youngs <- function(Y2, Y1, N, prs, t2, t1) {
  switch(prs$design,
    unknown          = NA_real_,
    simple           = ht_var_simple(Y2, Y1, N),
    complete         = ht_var_complete(Y2, Y1, N,
                                       prs$N_total, prs$pi2_b, prs$pi1_b,
                                       prs$both_extra),
    blocked          = ht_var_blocked(Y2, Y1, N, t2, t1,
                                      prs$blocks, prs$block_info,
                                      prs$between),
    clustered        = ht_var_clustered(Y2, Y1, N, t2, t1,
                                        prs$clusters, prs$K,
                                        prs$pi2_k, prs$pi1_k, prs$is_simple,
                                        prs$both_extra),
    blocked_clustered = ht_var_blocked_clustered(Y2, Y1, N, t2, t1,
                                                  prs$blocks, prs$clusters,
                                                  prs$block_info, prs$between),
    custom           = ht_var_custom(Y2, Y1, N, prs$joint_mat,
                                     prs$pi2[t2], prs$pi1[t1], t2, t1,
                                     prs$n)
  )
}

# Simple (Bernoulli) bound: no joint probabilities needed.
ht_var_simple <- function(Y2, Y1, N) {
  (sum(Y2^2) + sum(Y1^2)) / N^2
}

# Complete randomization: O(1) scalar formula (no matrix needed).
ht_var_complete <- function(Y2, Y1, N, n_units, pi2, pi1, both_extra) {
  ht_group_contrib(Y2, Y1, pi2, pi1, n_units, both_extra) / N^2
}

# Blocked complete randomization: sum within-block contributions.
ht_var_blocked <- function(Y2, Y1, N, t2, t1, blocks, block_info, between = NULL) {
  b_t2 <- blocks[t2]; b_t1 <- blocks[t1]
  varN2 <- 0
  sums <- matrix(0, length(block_info), 4, dimnames = list(names(block_info), NULL))
  for (b in names(block_info)) {
    bi <- block_info[[b]]
    Y2_b <- Y2[b_t2 == b]; Y1_b <- Y1[b_t1 == b]
    if (length(Y2_b) == 0L && length(Y1_b) == 0L) next
    varN2 <- varN2 + ht_group_contrib(Y2_b, Y1_b, bi$pi2_b, bi$pi1_b, bi$N_b, bi$both_extra)
    sums[b, ] <- c(sum(Y2_b), sum(Y2_b^2), sum(Y1_b), sum(Y1_b^2))
  }
  if (length(between)) varN2 <- varN2 + ht_between_sums(sums, block_info, between)
  varN2 / N^2
}

# Clustered: aggregate to cluster-level IPW sums, then apply complete formula
# at cluster level (or simple formula for simple cluster randomization).
ht_var_clustered <- function(Y2, Y1, N, t2, t1, clusters, K, pi2_k, pi1_k, is_simple,
                             both_extra) {
  cl_t2 <- clusters[t2]; cl_t1 <- clusters[t1]
  Y2_cl <- as.numeric(tapply(Y2, cl_t2, sum))
  Y1_cl <- as.numeric(tapply(Y1, cl_t1, sum))
  if (is_simple)
    return(ht_var_simple(Y2_cl, Y1_cl, N))
  ht_var_complete(Y2_cl, Y1_cl, N, K, pi2_k, pi1_k, both_extra)
}

# Blocked + clustered: aggregate to cluster level within each block,
# sum block contributions.
ht_var_blocked_clustered <- function(Y2, Y1, N, t2, t1,
                                      blocks, clusters, block_info,
                                      between = NULL) {
  b_t2 <- blocks[t2];   cl_t2 <- clusters[t2]
  b_t1 <- blocks[t1];   cl_t1 <- clusters[t1]
  varN2 <- 0
  sums <- matrix(0, length(block_info), 4, dimnames = list(names(block_info), NULL))
  for (b in names(block_info)) {
    bi <- block_info[[b]]
    Y2_b <- Y2[b_t2 == b]; cl_t2_b <- cl_t2[b_t2 == b]
    Y1_b <- Y1[b_t1 == b]; cl_t1_b <- cl_t1[b_t1 == b]
    if (length(Y2_b) == 0L && length(Y1_b) == 0L) next
    Y2_cl <- if (length(Y2_b)) as.numeric(tapply(Y2_b, cl_t2_b, sum)) else numeric(0)
    Y1_cl <- if (length(Y1_b)) as.numeric(tapply(Y1_b, cl_t1_b, sum)) else numeric(0)
    varN2 <- varN2 + ht_group_contrib(Y2_cl, Y1_cl, bi$pi2_b, bi$pi1_b, bi$K_b, bi$both_extra)
    sums[b, ] <- c(sum(Y2_cl), sum(Y2_cl^2), sum(Y1_cl), sum(Y1_cl^2))
  }
  if (length(between)) varN2 <- varN2 + ht_between_sums(sums, block_info, between)
  varN2 / N^2
}

ht_between_sums <- function(sums, block_info, between) {
  ht_between_contrib(
    sums[, 1], sums[, 2], sums[, 3], sums[, 4],
    vapply(block_info, `[[`, numeric(1), "pi2_b"),
    vapply(block_info, `[[`, numeric(1), "pi1_b"),
    between
  )
}

# Custom design: use the joint probability submatrix (from tcrossprod).
# O(n^2) but feasible since ra_custom requires an explicit permutation matrix.
#
# The Young's coefficient for a pair (i,j) is A[i,j] = 1 - pi_i*pi_j / p_ij,
# not (p_ij - pi_i*pi_j). The first form is the correct one, verified against
# the C++ ht_var_partial and ht_covar_partial for complete randomization
# designs.
ht_var_custom <- function(Y2, Y1, N, joint_mat, pi2, pi1, t2, t1, n) {
  # joint_mat is 2n×2n over every in-study unit: rows/cols 1:n are condition1,
  # n+1:2n are condition2. The blocks below are the OBSERVED pairs, which are
  # the only ones the design lets the estimator see.
  i2 <- n + t2
  i1 <- t1
  p22 <- joint_mat[i2, i2, drop = FALSE]
  p11 <- joint_mat[i1, i1, drop = FALSE]
  p21 <- joint_mat[i2, i1, drop = FALSE]

  # Off-diagonal correction matrices: A[i,j] = 1 - pi_i*pi_j / p_ij.
  # Diagonal is zero (self-variance already in sum(Y^2)). The coefficient is
  # unbiased only where p_ij > 0; a pair that can never appear together
  # contributes a term the design cannot identify at any sample size, and left
  # as 1 - x/0 it made the whole variance -Inf and then a silent NA.
  young_ratio <- function(pi_a, pi_b, p) {
    out <- 1 - outer(pi_a, pi_b) / p
    out[p == 0] <- 0
    out
  }
  B22 <- young_ratio(pi2, pi2, p22); diag(B22) <- 0
  B11 <- young_ratio(pi1, pi1, p11); diag(B11) <- 0
  B21 <- young_ratio(pi2, pi1, p21)  # no diagonal: i and j are different units

  vp22 <- sum(outer(Y2, Y2) * B22)
  vp11 <- sum(outer(Y1, Y1) * B11)
  vc   <- sum(outer(Y2, Y1) * B21)

  # Young's inequality for the pairs just zeroed (Aronow and Samii 2013). For
  # an ordered pair the unidentified term is at most (y_i^2 + y_j^2)/2 within a
  # condition and y_i^2 + y_j^2 across the two, and summing over both orders
  # leaves y_i^2 once per zero-probability partner. y_i^2 is estimated from the
  # one observation of it, Z_i y_i^2 / pi_i, which is pi_i * Y_i^2 on the
  # observed units. The partner counts run over every in-study unit, not only
  # the observed ones: a pair with p_ij = 0 can never have both members
  # observed, so the partner is counted here and estimated on the draws where
  # it is the one that appears.
  y2sq <- pi2 * Y2^2
  y1sq <- pi1 * Y1^2
  cond2 <- (n + 1L):(2L * n)
  cond1 <- seq_len(n)
  z22 <- joint_mat[i2, cond2, drop = FALSE] == 0
  z11 <- joint_mat[i1, cond1, drop = FALSE] == 0
  # p21[i, i] is 0 for every unit, since no unit is in both conditions, but
  # that term is the one sum(Y2^2) + sum(Y1^2) already bounds. Only distinct
  # units are counted here.
  z21 <- joint_mat[i2, cond1, drop = FALSE] == 0
  z21[cbind(seq_along(t2), t2)] <- FALSE
  z12 <- joint_mat[cond2, i1, drop = FALSE] == 0
  z12[cbind(t1, seq_along(t1))] <- FALSE

  youngs <- sum(y2sq * (rowSums(z22) + rowSums(z21))) +
    sum(y1sq * (rowSums(z11) + colSums(z12)))

  (sum(Y2^2) + sum(Y1^2) + vp22 + vp11 - 2 * vc + youngs) / N^2
}
