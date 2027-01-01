# function to get effect variances using specified vce method
get_effect_variances <- 
function(data, 
         model = model, 
         variables = NULL, # which mes do we need variances of
         type = c("response", "link", "terms"),
         vcov = stats::vcov(model),
         vce = c("delta", "simulation", "bootstrap", "none"),
         iterations = 50L, # if vce == "bootstrap" or "simulation"
         weights = NULL,
         eps = 1e-7,
         varslist = NULL,
         ...) {
    
    # march.arg() for arguments
    if (!is.null(type)) {
        type <- match.arg(type)
    }
    vce <- match.arg(vce)
    
    # deploy appropriate vce procedure
    if (vce == "none") {
        return(list(variances = NULL, vcov = NULL, jacobian = NULL))
    }
    
    # setup vcov
    if (is.function(vcov)) {
        vcov <- vcov(model)
    }
    
    # identify classes of terms in `model`
    if (is.null(varslist)) {
        varslist <- find_terms_in_model(model, variables = variables)
    }
    
    if (vce == "delta") {
        
        # default method
        
        # express each marginal effect as a function of estimated coefficients
        # holding data constant (using `gradient_factory()`)
        # use `jacobian(gradient_factory(), model$coef)`
        # to get `jacobian`, an ME-by-beta matrix,
        # such that jacobian %*% V %*% t(jacobian)
        # gives the variance of each marginal effect
        # http://www.soderbom.net/lecture10notes.pdf
        # http://stats.stackexchange.com/questions/122066/how-to-use-delta-method-for-standard-errors-of-marginal-effects
        
        # match coefficients and vcov by name
        aligned <- align_coefs_vcov(model, vcov)
        coefs <- aligned[["coefs"]]
        vcov <- aligned[["vcov"]]
        steps <- coef_steps(coefs, vcov, eps)
        
        # collinear terms: also differentiate with respect to the dropped
        # coefficients to find out which effects are identified
        full_rank <- make_full_rank(model)
        if (!is.null(full_rank)) {
            model <- full_rank[["model"]]
            extra <- full_rank[["aliased"]]
            coefs <- c(coefs, stats::setNames(rep(0, length(extra)), extra))
            steps <- c(steps, aliased_steps(full_rank[["null_space"]], steps, extra))
        }
        
        # build gradient function
        FUN <- gradient_factory(data = data,
                                model = model,
                                variables = variables,
                                type = type,
                                weights = weights,
                                eps = eps,
                                varslist = varslist,
                                ...)
        # get jacobian
        jacobian <- jacobian(FUN, coefs, weights = weights, eps = eps, steps = steps)
        
        if (!is.null(full_rank)) {
            unidentified <- not_estimable(jacobian, full_rank[["null_space"]])
            jacobian <- jacobian[, colnames(vcov), drop = FALSE]
            if (any(unidentified)) {
                warning("Some terms were dropped from the model because of collinearity. ",
                        "No standard errors for effects that cannot be estimated: ",
                        paste(sub("^dydx_", "", rownames(jacobian)[unidentified]), collapse = ", "), call. = FALSE)
                jacobian[unidentified, ] <- NA_real_
            }
        }
        
        # sandwich
        vc <- delta_vcov(jacobian, vcov)
        # extract variances from diagonal
        variances <- diag(vc)
        names(variances) <- rownames(jacobian)
        
    } else if (vce == "simulation") {
        
        # match coefficients and vcov by name
        aligned <- align_coefs_vcov(model, vcov)
        vcov <- aligned[["vcov"]]
        
        # copy model for quick use in estimation
        tmpmodel <- model
        if (!inherits(model, "merMod")) {
            tmpmodel[["model"]] <- NULL # remove data from model for memory
        }
        
        # simulate from multivariate normal
        coefmat <- MASS::mvrnorm(iterations, aligned[["coefs"]], vcov)
        if (!is.matrix(coefmat)) {
            coefmat <- matrix(coefmat, ncol = length(aligned[["coefs"]]))
        }
        colnames(coefmat) <- names(aligned[["coefs"]])
        
        # estimate AME from from each simulated coefficient vector
        effectmat <- apply(coefmat, 1, function(coefrow) {
            tmpmodel <- reset_coefs(tmpmodel, coefrow)
            if (is.null(weights)) {
                if (is.null(type)) {
                    means <- colMeans(marginal_effects(model = tmpmodel, data = data, variables = variables, eps = eps, varslist = varslist, ...), na.rm = TRUE)
                } else {
                    means <- colMeans(marginal_effects(model = tmpmodel, data = data, variables = variables, type = type, eps = eps, varslist = varslist, ...), na.rm = TRUE)
                }
            } else {
                if (is.null(type)) {
                    me_tmp <- marginal_effects(model = tmpmodel, data = data, variables = variables, eps = eps, varslist = varslist, ...)
                } else {
                    me_tmp <- marginal_effects(model = tmpmodel, data = data, variables = variables, type = type, eps = eps, varslist = varslist, ...)
                }
                means <- unlist(stats::setNames(lapply(me_tmp, stats::weighted.mean, w = weights, na.rm = TRUE), names(me_tmp)))
            }
            if (!is.matrix(means)) {
                matrix(means, ncol = 1L)
            }
            return(means)
        })
        # When length(variables) == 1, effectmat is a vector
        if (!is.matrix(effectmat)) {
            # Coerce to 1 row matrix
            effectmat <- matrix(effectmat, nrow = 1)
            # Rownames are lost in these cases
            rownames(effectmat) <- paste0("dydx_", variables)
        }
        # calculate the variance of the simulated AMEs
        vc <- var(t(effectmat))
        variances <- diag(vc)
        jacobian <- NULL
        
    } else if (vce == "bootstrap") {
    
        # function to calculate AME for one bootstrap subsample
        bootfun <- function() {
            samp <- sample(seq_len(nrow(data)), nrow(data), TRUE)
            tmp_call <- getCall(model)
            tmp_call[["data"]] <- data[samp,]
            tmpmodel <- eval(tmp_call)
            if (is.null(weights)) {
                if (is.null(type)) {
                    means <- colMeans(marginal_effects(model = tmpmodel,
                                                       data = data[samp,],
                                                       variables = variables,
                                                       eps = eps,
                                                       varslist = varslist,
                                                       ...), na.rm = TRUE)
                } else {
                    means <- colMeans(marginal_effects(model = tmpmodel,
                                                       data = data[samp,],
                                                       variables = variables,
                                                       type = type,
                                                       eps = eps,
                                                       varslist = varslist,
                                                       ...), na.rm = TRUE)
                }
            } else {
                if (is.null(type)) {
                    me_tmp <- marginal_effects(model = tmpmodel, data = data[samp,], variables = variables, eps = eps, varslist = varslist, ...)
                } else {
                    me_tmp <- marginal_effects(model = tmpmodel, data = data[samp,], variables = variables, type = type, eps = eps, varslist = varslist, ...)
                }
                means <- unlist(stats::setNames(lapply(me_tmp, stats::weighted.mean, w = weights, na.rm = TRUE), names(me_tmp)))
            }
            means
        }
        # bootstrap the data and take the variance of bootstrapped AMEs
        vc <- if (length(variables) > 1) {
            var(t(replicate(iterations, bootfun())))
        } else { # Take the variance of the vector
            # Need to coerce to 1 x 1 matrix with appropriate dimnames
            matrix(var(replicate(iterations, bootfun())), nrow = 1L, 
                   dimnames = list(nms <- paste0("dydx_", variables), nms))
        }
        variances <- diag(vc)
        jacobian <- NULL
    }
    
    # replicate to nrow(data)
    variances <- setNames(lapply(variances, rep, nrow(data)), paste0("Var_", names(variances)))
    
    return(list(variances = variances, vcov = vc, jacobian = jacobian))
}
