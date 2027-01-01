# internal helpers used by the `dydx()` methods

# Step for the numerical derivative, one per observation. It is proportional to
# the value of each observation, so that the result does not depend on the units
# of the variable and a few very large values do not distort the derivative at
# small ones. `scale`, the typical size of the variable, sets a minimum for
# values at or near zero.
derivative_step <- function(x, eps = 1e-7, scale = NULL) {
    if (is.null(scale) || is.na(scale)) {
        scale <- typical_size(x)
    }
    h <- pmax(abs(x), 0.01 * scale) * sqrt(eps)
    # make sure that the step is exactly representable
    (x + h) - x
}

typical_size <- function(x) {
    x <- abs(x[is.finite(x) & x != 0])
    if (length(x)) as.numeric(stats::median(x)) else 1
}

# `margins()` may fix a variable with `at` or work row by row, and the size of
# the variable can no longer be seen in the data, so carry it as an attribute.
margins_datalist <- function(data, at = NULL) {
    numeric_columns <- names(data)[vapply(data, function(v) is.numeric(v) && is.null(dim(v)), logical(1))]
    scales <- vapply(numeric_columns, function(v) typical_size(data[[v]]), numeric(1))
    data_list <- build_datalist(data, at = at)
    data_list[] <- lapply(data_list, function(one) {
        attr(one, "step_scale") <- scales
        one
    })
    data_list
}

keep_step_scale <- function(new, old) {
    attr(new, "step_scale") <- attr(old, "step_scale")
    new
}

# stack two copies of the data; `rbindlist()` does not accept matrix-like columns (e.g., "Surv")
stack_data <- function(d0, d1) {
    if (any(vapply(d0, function(v) !is.null(dim(v)), logical(1)))) {
        rbind(as.data.frame(d0), as.data.frame(d1), make.row.names = FALSE)
    } else {
        data.table::rbindlist(list(d0, d1))
    }
}

# levels of a factor as seen by the model when it was estimated
estimated_levels <- function(model, variable) {
    if (!is.list(model)) {
        return(NULL)
    }
    xlevels <- model[["xlevels"]]
    candidates <- c(variable, paste0(c("factor(", "as.factor("), variable, ")"))
    found <- candidates[candidates %in% names(xlevels)]
    if (length(found)) xlevels[[found[1L]]] else NULL
}

# columns of `data` that are named in the model, or all of them if that is not clear
model_columns <- function(model, data, varslist = NULL) {
    vars <- tryCatch(c(all.vars(stats::formula(model)), all.vars(stats::getCall(model))),
                     error = function(e) NULL)
    if (is.null(vars) || "." %in% vars) {
        return(data)
    }
    keep <- names(data) %in% c(vars, unlist(varslist))
    if (all(keep) || !any(keep)) {
        return(data)
    }
    as.data.frame(data)[, keep, drop = FALSE]
}
