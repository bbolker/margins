#' @export
confint.margins <- 
function(object, parm, level = 0.95, ...) {
    all_parm <- missing(parm)
    a <- (1 - level)/2
    fac <- qnorm(c(a, 1 - a))
    
    # one set of effects per combination of `at` values
    at_number <- object[["_at_number"]]
    at_number <- if (is.null(at_number)) rep(1L, nrow(object)) else at_number
    sets <- split(seq_len(nrow(object)), at_number)
    
    ci <- lapply(names(sets), function(i) {
        one <- object[sets[[i]], , drop = FALSE]
        mes <- marginal_effects(one, with_at = FALSE)
        names(mes) <- gsub("^dydx_", "", names(mes))
        if (isTRUE(attr(object, "weighted"))) {
            cf <- vapply(mes, stats::weighted.mean, w = one[["_weights"]], na.rm = TRUE, FUN.VALUE = numeric(1))
        } else {
            cf <- colMeans(mes, na.rm = TRUE)
        }
        variances <- unlist(one[1L, grepl("Var_dydx_", names(one), fixed = TRUE), drop = TRUE])
        ses <- if (is.null(variances)) rep(NA_real_, length(cf)) else sqrt(variances)
        out <- cbind(lower = cf + ses * fac[1L], upper = cf + ses * fac[2L])
        rownames(out) <- names(cf)
        if (!all_parm) {
            keep <- if (is.character(parm)) gsub("^dydx_", "", parm) else parm
            if (is.character(keep) && any(!keep %in% names(cf))) {
                stop("Some values in 'parm' are not marginal effects in the object: ",
                     paste(setdiff(keep, names(cf)), collapse = ", "))
            }
            out <- out[keep, , drop = FALSE]
        }
        if (length(sets) > 1L) {
            rownames(out) <- paste0(rownames(out), ".", i)
        }
        out
    })
    do.call("rbind", ci)
}
