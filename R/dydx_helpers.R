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
