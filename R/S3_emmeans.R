### Support for emmeans package
# Note: recover_data and emm_basis methods are registered dynamically in zzz.R

#' @importFrom stats weights
recover_data.lm_robust <- function(object, ...) {
  # This is emmeans' recover_data.lm without its `frame = object$model`. A fit
  # stores no model frame, and emmeans 2.0.5 builds a formula from the frame's
  # names, which errors when they are NULL.
  data <- emmeans::recover_data(object$call, delete.response(object$terms),
                                object$na.action, pwts = weights(object), ...)
  if (object$rank < object$k)
    attr(data, "pass.it.on") <- TRUE
  data
}

emm_basis.lm_robust <- function(object, trms, xlev, grid, ...) {
  bhat <- coef(object)
  n.mult <- ifelse(is.matrix(bhat), ncol(bhat), 1)
  m <- suppressWarnings(model.frame(trms, grid, na.action = na.pass, xlev = xlev))
  X <- model.matrix(trms, m, contrasts.arg = object$contrasts)
  # The grid holds treatment and covariates; an lm_lin fit's coefficients are on
  # the centred covariates and their interactions, so the plain model matrix
  # was non-conformable with them.
  if (!is.null(object$scaled_center)) X <- lin_design(object, X)
  V <- emmeans::.my.vcov(object, ...)

  if (!anyNA(bhat))
    nbasis <- estimability::all.estble
  else {
    desmat <- model.matrix(trms, data = attr(object, "data"))
    nbasis <- estimability::nonest.basis(desmat)
  }
  misc <- list()
  if (n.mult > 1) {
    eye <- diag(n.mult)
    X <- kronecker(eye, X)
    nbasis <- kronecker(eye, nbasis)
    if (is.null(colnames(bhat)))
      colnames(bhat) <- seq_len(n.mult)
    misc$ylevs <- list(rep.meas = colnames(bhat))
    bhat <- as.numeric(bhat)
  }
  # emmeans calls this with `k` over the estimable coefficients alone.
  dfargs <- list(df = reference_df(object), contrast_df = contrast_df_function(object))
  dffun <- function(k, dfargs) dfargs$contrast_df(as.vector(k))
  list(X = X, bhat = bhat, nbasis = nbasis, V = V,
       dffun = dffun, dfargs = dfargs, misc = misc)
}
