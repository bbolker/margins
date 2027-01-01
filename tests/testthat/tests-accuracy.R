# compare with exact formulas and with results computed by other means
context("Accuracy of effects and standard errors")

library("datasets")

# ignore names
same <- function(object, expected, ...) {
    expect_equal(unname(object), unname(expected), ...)
}

# average marginal effects and delta-method standard errors of a logit that is
# linear in numeric regressors, from the analytical derivatives
exact_logit <- function(model, weights = NULL) {
    X <- stats::model.matrix(model)
    b <- stats::coef(model)
    p <- stats::plogis(drop(X %*% b))
    density <- p * (1 - p)
    if (is.null(weights)) weights <- rep(1, length(p))
    weights <- weights / sum(weights)
    out <- sapply(names(b)[-1L], function(k) {
        J <- colSums(weights * density * (1 - 2 * p) * b[[k]] * X)
        J[k] <- J[k] + sum(weights * density)
        c(AME = sum(weights * density) * b[[k]], SE = sqrt(drop(J %*% stats::vcov(model) %*% J)))
    })
    as.data.frame(t(out))
}

expect_exact <- function(m, truth, tolerance = 1e-4) {
    s <- as.data.frame(summary(m))
    truth <- truth[as.character(s$factor), ]
    same(s$AME, truth$AME, tolerance = tolerance)
    same(s$SE, truth$SE, tolerance = tolerance)
    same(s$lower, truth$AME - stats::qnorm(.975) * truth$SE, tolerance = tolerance)
}

set.seed(1)
n <- 500
dat <- data.frame(u = stats::rlnorm(n, 0, .5), z = stats::rnorm(n))
dat$y <- stats::rbinom(n, 1, stats::plogis(-1 + .7 * dat$u + .5 * dat$z))

test_that("results do not depend on the units of the variable", {
    for (scale in c(1e-6, 1, 1e4, 1e8)) {
        dat$x <- dat$u * scale
        m <- glm(y ~ x + z, family = binomial, data = dat)
        expect_exact(margins(m, data = dat), exact_logit(m))
    }
})

test_that("results do not depend on units when a variable is fixed at zero", {
    dat$x <- (dat$u - 1) * 1e6
    m <- glm(y ~ x + z, family = binomial, data = dat)
    s <- summary(margins(m, data = dat, at = list(x = 0), variables = "x"))
    X <- cbind(1, 0, dat$z)
    p <- plogis(drop(X %*% coef(m)))
    d <- p * (1 - p)
    J <- colMeans(d * (1 - 2 * p) * coef(m)[["x"]] * X) + c(0, mean(d), 0)
    same(s$AME, mean(d) * coef(m)[["x"]], tolerance = 1e-4)
    same(s$SE, sqrt(drop(J %*% vcov(m) %*% J)), tolerance = 1e-4)
})

test_that("log of a skewed variable", {
    dat$income <- exp(9 + 1.5 * dat$z)
    dat$w <- 1 + 2 * log(dat$income) + dat$u
    m <- lm(w ~ log(income), data = dat)
    s <- summary(margins(m, data = dat))
    same(s$AME, coef(m)[[2L]] * mean(1 / dat$income), tolerance = 1e-5)
    same(s$SE, sqrt(vcov(m)[2L, 2L]) * mean(1 / dat$income), tolerance = 1e-5)
})

test_that("unit-specific standard errors", {
    m <- glm(y ~ u + z, family = binomial, data = dat)
    few <- dat[1:5, ]
    r <- margins(m, data = few, unit_ses = TRUE)
    X <- cbind(1, few$u, few$z)
    p <- plogis(drop(X %*% coef(m)))
    d <- p * (1 - p)
    se <- sapply(1:5, function(i) {
        J <- d[i] * (1 - 2 * p[i]) * coef(m)[["u"]] * X[i, ] + c(0, d[i], 0)
        sqrt(drop(J %*% vcov(m) %*% J))
    })
    same(r$SE_dydx_u, se, tolerance = 1e-4)
})

test_that("user-supplied vcov is matched by name", {
    m <- glm(y ~ u + z, family = binomial, data = dat)
    V <- vcov(m)
    a <- summary(margins(m, data = dat))$SE
    same(summary(margins(m, data = dat, vcov = V[3:1, 3:1]))$SE, a)
    same(summary(margins(m, data = dat, vcov = unname(V)))$SE, a)
    expect_error(margins(m, data = dat, vcov = V[1:2, 1:2]))
})

test_that("collinear terms: only effects that can be estimated have standard errors", {
    dat$z2 <- 2 * dat$z
    m <- glm(y ~ u + z + z2, family = binomial, data = dat)
    short <- glm(y ~ u + z, family = binomial, data = dat)
    expect_warning(r <- margins(m, data = dat), "cannot be estimated: z, z2")
    s <- summary(r)
    same(s$SE[s$factor == "u"], exact_logit(short)["u", "SE"], tolerance = 1e-4)
    expect_true(all(is.na(s$SE[s$factor != "u"])))
})

test_that("confidence level, 'parm' and 'at'", {
    m <- lm(mpg ~ hp * wt, data = mtcars)
    r <- margins(m, data = mtcars)
    s <- as.data.frame(summary(r))
    same(unname(confint(r, "wt")[1L, ]), c(s$lower[2L], s$upper[2L]))
    same(unname(confint(r, 2)[1L, ]), c(s$lower[2L], s$upper[2L]))
    expect_error(confint(r, "other"))
    s50 <- as.data.frame(margins_summary(m, data = mtcars, level = .5))
    same(s50$upper, s50$AME + qnorm(.75) * s50$SE)
    r <- margins(m, data = mtcars, at = list(wt = c(2, 4)), variables = "hp")
    s <- as.data.frame(summary(r))
    ci <- confint(r)
    same(rownames(ci), c("hp.1", "hp.2"))
    same(unname(ci[, "lower"]), s$lower)
})

test_that("functions in the formula", {
    cube <- function(v) v^3
    m <- lm(mpg ~ cube(wt) + hp, data = mtcars)
    s <- as.data.frame(summary(margins(m, data = mtcars)))
    same(s$AME[s$factor == "wt"], coef(m)[[2L]] * mean(3 * mtcars$wt^2), tolerance = 1e-6)
    m1 <- lm(mpg ~ poly(hp, 2), data = mtcars)
    m2 <- lm(mpg ~ hp + I(hp^2), data = mtcars)
    same(as.data.frame(summary(margins(m1, data = mtcars)))[, 2:3],
                 as.data.frame(summary(margins(m2, data = mtcars)))[, 2:3], tolerance = 1e-4)
    m <- glm(y ~ offset(z) + u, family = binomial, data = dat)
    p <- fitted(m)
    s <- as.data.frame(summary(margins(m, data = dat, variables = "u")))
    same(s$AME, mean(p * (1 - p)) * coef(m)[["u"]], tolerance = 1e-5)
})

test_that("factor levels that are not in the model", {
    d <- mtcars
    d$gear <- factor(d$gear, levels = 3:6)
    m <- lm(hp ~ gear, data = d)
    s <- as.data.frame(summary(margins(m, data = d)))
    same(s$AME, unname(coef(m)[-1L]))
    same(s$SE, unname(sqrt(diag(vcov(m))[-1L])), tolerance = 1e-5)
    m <- lm(Sepal.Length ~ Sepal.Width * Species, data = iris)
    s <- as.data.frame(summary(margins(m, data = iris, at = list(Species = "setosa"), variables = "Sepal.Width")))
    same(nrow(s), 1L)
    same(s$AME, coef(m)[["Sepal.Width"]], tolerance = 1e-6)
})

test_that("data with a matrix-like column", {
    d <- mtcars
    d$m <- cbind(d$hp, d$am)
    m <- lm(mpg ~ wt, data = d)
    same(summary(margins(m, data = d))$AME[[1L]], coef(m)[["wt"]], tolerance = 1e-6)
})

if (requireNamespace("MASS")) {
    test_that("'polr' standard errors include the thresholds", {
        set.seed(2)
        dat$q <- cut(dat$z + rlogis(n), c(-Inf, -1, 1, Inf), labels = c("a", "b", "c"))
        m <- MASS::polr(q ~ z, data = dat, Hess = TRUE)
        # Pr(a) = F(zeta_1 - b z)
        effect <- function(theta) mean(-theta[1L] * dlogis(theta[2L] - theta[1L] * dat$z))
        theta <- c(coef(m), m$zeta)
        J <- sapply(seq_along(theta), function(i) {
            h <- replace(numeric(length(theta)), i, 1e-5)
            (effect(theta + h) - effect(theta - h)) / 2e-5
        })
        V <- vcov(m)[names(theta), names(theta)]
        s <- summary(margins(m, data = dat))
        same(s$AME[[1L]], effect(theta)[[1L]], tolerance = 1e-5)
        same(s$SE[[1L]], sqrt(drop(J %*% V %*% J)), tolerance = 1e-4)
        expect_true("SE_dydx_z" %in% names(margins(m, data = dat[1:3, ], unit_ses = TRUE)))
    })
}

if (requireNamespace("nnet")) {
    test_that("'multinom' standard errors", {
        # with two outcomes it is a logit for the second one
        dat$y <- factor(dat$y)
        m <- nnet::multinom(y ~ u + z, data = dat, trace = FALSE, reltol = 1e-14)
        logit <- glm(y ~ u + z, family = binomial, data = dat)
        s <- as.data.frame(summary(margins(m, data = dat)))
        same(s$SE, exact_logit(logit)$SE, tolerance = 1e-3)
        set.seed(3)
        dat$k <- factor(sample(c("a", "b", "c"), n, TRUE))
        m <- nnet::multinom(k ~ u + z, data = dat, trace = FALSE)
        # Pr(c), from the parameters
        effect <- function(B) {
            B <- matrix(B, nrow = 2L, byrow = TRUE)
            X <- cbind(1, dat$u, dat$z)
            e <- exp(cbind(0, X %*% t(B)))
            P <- e / rowSums(e)
            mean(P[, 3L] * (B[2L, 2L] - drop(P[, -1L] %*% B[, 2L])))
        }
        theta <- as.vector(t(coef(m)))
        J <- sapply(seq_along(theta), function(i) {
            h <- replace(numeric(length(theta)), i, 1e-5)
            (effect(theta + h) - effect(theta - h)) / 2e-5
        })
        s <- as.data.frame(summary(margins(m, data = dat, category = "c", variables = "u")))
        same(s$AME, effect(theta), tolerance = 1e-5)
        same(s$SE, sqrt(drop(J %*% vcov(m) %*% J)), tolerance = 1e-4)
    })
}

if (requireNamespace("survey")) {
    test_that("'svyglm': weighted intervals, missing values and subsets", {
        data("api", package = "survey", envir = environment())
        design <- survey::svydesign(id = ~1, strata = ~stype, weights = ~pw, data = apistrat, fpc = ~fpc)
        m <- survey::svyglm(I(api00 > 700) ~ ell + meals, design = design, family = quasibinomial)
        expect_exact(margins(m, design = design), exact_logit(m, weights(design)))
        # `target` has missing values
        m <- survey::svyglm(I(api00 > 700) ~ ell + target, design = design, family = quasibinomial)
        expect_exact(margins(m, design = design), exact_logit(m, weights(m$survey.design)))
        m <- survey::svyglm(I(api00 > 700) ~ ell + target, design = design, family = quasibinomial, subset = stype != "E")
        expect_exact(margins(m, design = design), exact_logit(m, weights(m$survey.design)))
        expect_error(margins(m, design = design, vce = "bootstrap"), "not available")
    })
}

test_that("cplot() with a data.table", {
    d <- data.table::as.data.table(mtcars)
    m <- lm(mpg ~ hp * wt, data = d)
    out <- cplot(m, "hp", data = d, draw = FALSE)
    same(out$yvals, cplot(m, "hp", data = mtcars, draw = FALSE)$yvals)
})

test_that("columns that the model does not use", {
    d <- mtcars
    d$g <- factor(d$gear)
    d$o <- d$qsec / 10
    unused <- as.data.frame(matrix(1, nrow(d), 50L))
    wide <- cbind(d, unused)
    f <- am ~ wt + offset(o)
    # not copied
    m <- suppressWarnings(glm(f, data = wide, family = binomial, weights = carb))
    expect_equal(sort(names(margins:::model_columns(m, wide))), c("am", "carb", "o", "wt"))
    values <- function(m) as.data.frame(lapply(summary(m), as.vector))
    # same results, and the output still has every column
    for (at in list(NULL, list(wt = c(2, 3)))) {
        small <- margins(suppressWarnings(glm(f, data = d, family = binomial, weights = carb)), at = at)
        large <- margins(m, at = at)
        expect_identical(values(large), values(small))
        expect_true(all(names(wide) %in% names(large)))
    }
    small <- margins(lm(mpg ~ wt * g + log(hp), data = d), unit_ses = TRUE)
    large <- margins(lm(mpg ~ wt * g + log(hp), data = wide), unit_ses = TRUE)
    expect_identical(values(large), values(small))
    expect_identical(large[["SE_dydx_wt"]], small[["SE_dydx_wt"]])
    # with '.' in the formula
    m <- lm(mpg ~ ., data = d[1:6])
    s <- values(margins(m))
    expect_equal(s$AME, unname(coef(m)[as.character(s$factor)]), tolerance = 1e-6)
})
