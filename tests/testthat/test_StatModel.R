test_that("StatModel construction", {
    ## Empty mode
    expect_true(validObject(StatModel()))
    ## Default model type
    expect_identical(StatModel()@type, "fitError")
    ## Fully defined model
    mod <- StatModel(
        type = "rlm",
        params = list(x = 3, y = 7, b = 4),
        varPosterior = c(0.1, 0.2, 0.3),
        dfPosterior = c(6, 7, 8)
    )
    expect_true(validObject(mod))
})

test_that("getContrast and varContrast return NA for failed fits", {
    ## a failed fit as msqrobLm / msqrobLmer store it
    mod <- StatModel(
        type = "fitError",
        params = list(coefficients = NA, vcovUnscaled = NA, sigma = NA,
                      df.residual = NA, w = NA),
        varPosterior = as.numeric(NA),
        dfPosterior = as.numeric(NA)
    )
    L <- makeContrast("conditionB = 0", parameterNames = "conditionB")
    expect_true(is.na(getContrast(mod, L)[1, 1]))
    expect_true(is.na(varContrast(mod, L)[1, 1]))
})

test_that("getContrast and varContrast return NA for names that are no model parameters", {
    set.seed(1)
    cd <- data.frame(condition = factor(rep(c("A", "B"), each = 4)))
    y  <- matrix(rnorm(8), 1, dimnames = list("p1", NULL))
    mod <- msqrobLm(y, ~condition, cd, robust = FALSE)[[1]]
    ## "conditionX" is a typo: only the first contrast can be computed
    L <- makeContrast(c("conditionB = 0", "conditionX = 0", "conditionB - conditionX = 0"),
                      parameterNames = c("conditionB", "conditionX"))
    est <- getContrast(mod, L)
    expect_equal(unname(est[1, 1]), getCoef(mod)[["conditionB"]])
    expect_true(all(is.na(est[2:3, 1])))
    v <- varContrast(mod, L)
    expect_equal(unname(v[1, 1]), getVcovUnscaled(mod)["conditionB", "conditionB"] * getVarPosterior(mod))
    expect_true(all(is.na(v[2:3, ])))
    expect_true(all(is.na(v[, 2:3])))
})

## One protein with three conditions that is not observed in condition B, so
## that conditionB is dropped from the (rank-deficient) fit.
.make_dropped_coef_model <- function() {
    set.seed(3)
    cd <- data.frame(condition = factor(rep(c("A", "B", "C"), each = 4)))
    y  <- matrix(rnorm(24, mean = 10), 2,
                 dimnames = list(c("p1", "p2"), NULL))
    y[1, cd$condition == "B"] <- NA
    msqrobLm(y, ~condition, cd, robust = FALSE)[[1]]
}

test_that("getContrast and varContrast give NA for contrasts on a dropped coefficient, with and without a nonestimability basis", {
    mod <- .make_dropped_coef_model()
    expect_true(is.na(getCoef(mod)[["conditionB"]]))
    L <- makeContrast(c("conditionC = 0", "conditionC - conditionB = 0"),
                      parameterNames = c("conditionB", "conditionC"))
    ## models without a nonestimability basis, e.g. saved by msqrob2 < 1.21.1
    noNb <- mod
    noNb@params$nonest.basis <- NULL
    for (m in list(mod, noNb)) {
        est <- getContrast(m, L)
        expect_equal(unname(est[1, 1]), getCoef(mod)[["conditionC"]])
        expect_true(is.na(est[2, 1]))
        v <- varContrast(m, L)
        expect_equal(unname(v[1, 1]),
                     getVcovUnscaled(mod)["conditionC", "conditionC"] *
                         getVarPosterior(mod))
        expect_true(all(is.na(v[2, ])))
        expect_true(all(is.na(v[, 2])))
    }
})

test_that("varContrast is NA, not 0, without a posterior variance", {
    mod <- .make_dropped_coef_model()
    mod@varPosterior <- NA_real_
    L <- makeContrast("conditionC = 0", parameterNames = "conditionC")
    expect_true(is.na(varContrast(mod, L)[1, 1]))
})
