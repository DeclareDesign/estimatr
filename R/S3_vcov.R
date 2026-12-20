#' @export
vcov.lm_robust <- function(object, complete = TRUE, ...) {
  vcov_simple(object, complete = complete)
}

#' @export
vcov.iv_robust <- vcov.lm_robust

#' @export
vcov.difference_in_means <- function(object, ...) {
  return(object$vcov)
}

#' @export
vcov.horvitz_thompson <- function(object, ...) {
  return(object$vcov)
}

vcov_simple <- function(object, complete) {
  if (is.null(object$vcov)) {
    stop(
      "Object must have vcov matrix. Try setting `return_vcov = TRUE` in ",
      "the estimator function."
    )
  }
  if (complete && (object$rank < object$k)) {
    coefs <- coef(object, complete = TRUE)
    # With several outcomes the matrix runs over every outcome's terms in turn.
    labels <- if (is.matrix(coefs)) {
      paste0(rep(colnames(coefs), each = nrow(coefs)), ":", rownames(coefs))
    } else {
      object$term
    }
    vc <- matrix(NA_real_, length(coefs), length(coefs),
                 dimnames = list(labels, labels))
    j <- which(!is.na(coefs))
    vc[j, j] <- object$vcov
    return(vc)
  } else {
    return(object$vcov)
  }
}
