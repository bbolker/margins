# internal helpers used to propagate coefficient uncertainty into marginal effects

# `model_coefs()` returns the named vector of parameters that `vcov(model)`
# refers to and that `reset_coefs()` knows how to put back into the model.
model_coefs <- function(model) {
    UseMethod("model_coefs")
}

#' @export
model_coefs.default <- function(model) {
    stats::coef(model)
}

#' @export
model_coefs.merMod <- function(model) {
    requireNamespace("lme4")
    lme4::fixef(model)
}

#' @export
model_coefs.polr <- function(model) {
    # predicted probabilities depend on the thresholds as well as on the slopes
    c(stats::coef(model), model[["zeta"]])
}

#' @export
model_coefs.betareg <- function(model) {
    # coefficients of the mean equation, as in `reset_coefs()`
    model[["coefficients"]][["mean"]]
}

#' @export
model_coefs.multinom <- function(model) {
    cf <- stats::coef(model)
    if (!is.matrix(cf)) {
        return(cf)
    }
    # same order and names as `vcov(model)`: all terms of the first outcome, then of the second...
    stats::setNames(as.vector(t(cf)),
                    paste(rep(rownames(cf), each = ncol(cf)), rep(colnames(cf), nrow(cf)), sep = ":"))
}

# Match coefficients and variance-covariance matrix by name.
# Returns the coefficients to differentiate with respect to and the corresponding `vcov`.
align_coefs_vcov <- function(model, vcov) {
    coefs <- model_coefs(model)
    vcov <- as.matrix(vcov)
    if (is.null(rownames(vcov))) {
        if (!is.null(colnames(vcov))) {
            rownames(vcov) <- colnames(vcov)
        } else if (nrow(vcov) == length(coefs)) {
            dimnames(vcov) <- list(names(coefs), names(coefs))
        } else {
            stop("'vcov' has no row names and does not match the number of coefficients in the model.")
        }
    }
    if (is.null(colnames(vcov))) {
        colnames(vcov) <- rownames(vcov)
    }
    # drop coefficients that could not be estimated (see `make_full_rank()`)
    coefs <- coefs[!is.na(coefs)]
    absent <- setdiff(names(coefs), rownames(vcov))
    if (length(absent)) {
        if (inherits(model, "polr") && all(absent %in% names(model[["zeta"]]))) {
            warning("'vcov' does not include the thresholds of the model, so their uncertainty is ignored.", call. = FALSE)
            coefs <- coefs[setdiff(names(coefs), absent)]
        } else {
            stop("'vcov' does not include these coefficients: ", paste(absent, collapse = ", "))
        }
    }
    list(coefs = coefs, vcov = vcov[names(coefs), names(coefs), drop = FALSE])
}

# Step used to differentiate with respect to each coefficient. A fixed step is
# too large for the coefficient of a variable measured in, say, dollars, and too
# small for that of a variable with tiny values, so use the standard error, which
# is always on the scale of the coefficient.
coef_steps <- function(coefs, vcov, eps = 1e-7) {
    step <- sqrt(diag(vcov)) * 10 * eps
    fallback <- pmax(abs(coefs), 1) * eps
    bad <- !is.finite(step) | step <= 0
    step[bad] <- fallback[bad]
    step
}

# J V J'
delta_vcov <- function(jacobian, vcov) {
    aligned <- vcov[colnames(jacobian), colnames(jacobian), drop = FALSE]
    as.matrix(jacobian %*% aligned %*% t(jacobian))
}

# When some coefficients are NA because of collinearity, return a copy of the
# model that gives the same predictions but in which those coefficients are
# zeros that can be perturbed, plus a basis of the null space of the design
# matrix. An effect is identified only if it does not change along that space.
make_full_rank <- function(model) {
    if (!inherits(model, "lm") || inherits(model, "svyglm") || !anyNA(stats::coef(model)) || is.null(model[["qr"]])) {
        return(NULL)
    }
    QR <- model[["qr"]]
    k <- ncol(QR[["qr"]])
    r <- model[["rank"]]
    if (is.null(k) || is.null(r) || r < 1L || r >= k) {
        return(NULL)
    }
    R <- qr.R(QR)
    used <- seq_len(r)
    null_space <- matrix(0, nrow = k, ncol = k - r)
    null_space[used, ] <- backsolve(R[used, used, drop = FALSE], R[used, -used, drop = FALSE])
    null_space[-used, ] <- -diag(k - r)
    rownames(null_space) <- names(stats::coef(model))[QR[["pivot"]]]
    aliased <- names(stats::coef(model))[is.na(stats::coef(model))]
    model[["coefficients"]][aliased] <- 0
    model[["rank"]] <- k
    list(model = model, aliased = aliased, null_space = null_space)
}

# steps for the dropped coefficients, on the scale implied by the collinearity
aliased_steps <- function(null_space, steps, aliased) {
    vapply(aliased, function(term) {
        direction <- null_space[, which(null_space[term, ] != 0)[1L]]
        ratio <- steps / abs(direction[names(steps)])
        ratio <- ratio[is.finite(ratio)]
        if (length(ratio)) min(ratio) else max(steps)
    }, FUN.VALUE = numeric(1))
}

# TRUE for effects that change along the null space of the design matrix
not_estimable <- function(jacobian, null_space, tol = 1e-3) {
    moves <- jacobian[, rownames(null_space), drop = FALSE]
    apply(moves, 1L, function(j) {
        terms <- j * null_space
        any(abs(colSums(terms)) > tol * apply(abs(terms), 2L, max))
    })
}
