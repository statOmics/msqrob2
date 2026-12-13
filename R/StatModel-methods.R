#' Methods for StatModel class
#'
#' @description Methods for StatModel class
#'              \describe{
#'              \item{getContrast(object, L)}{to calculate contrasts of the model parameters}
#'              \item{varContrast(object, L)}{to calculate the variance-covariance matrix of the contrasts}
#'              }
#' @param object A list with elements of the class `StatModel` that are
#'        estimated using the \code{\link{msqrob}} function
#' @param L contrast `numeric` matrix specifying one or more contrasts of
#'        the linear model coefficients to be tested equal to zero.
#'        The rownames of the matrix should be equal to the names of
#'        parameters of the model.
#' @examples
#' data(pe)
#' # Aggregate peptide intensities in protein expression values
#' pe <- aggregateFeatures(pe, i = "peptide", fcol = "Proteins", name = "protein")
#'
#' # Fit msqrob model
#' pe <- msqrob(pe, i = "protein", formula = ~condition)
#'
#' # Define contrast
#' getCoef(rowData(pe[["protein"]])$msqrobModels[[1]])
#' # Define contrast for log2 fold change between condition c and condition b:
#' L <- makeContrast("conditionc - conditionb=0", c("conditionb", "conditionc"))
#'
#' getContrast(rowData(pe[["protein"]])$msqrobModels[[1]], L)
#' varContrast(rowData(pe[["protein"]])$msqrobModels[[1]], L)
#' @rdname statModelMethods
#' @return A matrix with the calculated contrasts or variance-covariance matrix of contrasts
#' @aliases statModelMethods StatModel-method getContrast varContrast
#' @importFrom methods is
#' @importFrom estimability is.estble

setMethod(
    "getContrast", "StatModel",
    function(object, L) {
        if (!is(L, "matrix")) L <- as.matrix(L)
        coefs <- getCoef(object)
        out <- matrix(rep(NA, ncol(L)))
        rownames(out) <- colnames(L)
        ## failed fit: no coefficients at all, so no contrast (not 0)
        if (all(is.na(coefs))) return(out)
        coefsSub <- coefs[rownames(L)]
        ## coefficients dropped from a rank-deficient fit count as 0; contrasts
        ## for which that matters are set to NA below
        coefsSub[is.na(coefsSub)] <- 0
        hlp <- try(t(L) %*% coefsSub, silent = TRUE)
        if (!is(hlp, "try-error")) out[] <- hlp
        out[.na_contrasts(L, coefs, object@params$nonest.basis), ] <- NA_real_
        return(out)
    }
)

## Which contrasts (columns of L) cannot be computed, given the named
## coefficients of the model (NA for coefficients dropped from a rank-deficient
## fit) and its nonestimability basis nb (rows named by parameter):
## - contrasts with a non-zero weight on a name that is not a parameter of the
##   model (e.g. a typo);
## - contrasts with a non-zero weight on a dropped coefficient that nb does not
##   cover, e.g. models without nb (saved by msqrob2 < 1.21.1, or built by
##   other code): there a dropped coefficient cannot be treated as 0;
## - contrasts that are not estimable according to nb.
.na_contrasts <- function(L, coefs, nb) {
    dropped   <- names(coefs)[is.na(coefs)]
    uncovered <- !rownames(L) %in% names(coefs) |
        (rownames(L) %in% dropped & !rownames(L) %in% rownames(nb))
    out <- colSums(L[uncovered, , drop = FALSE] != 0) > 0
    if (!is.null(nb) && ncol(nb) > 0L) {
        L_full <- matrix(0, nrow = nrow(nb), ncol = ncol(L),
                         dimnames = list(rownames(nb), colnames(L)))
        shared <- intersect(rownames(L), rownames(nb))
        L_full[shared, ] <- L[shared, , drop = FALSE]
        out <- out | !apply(L_full, 2, estimability::is.estble, nb = nb)
    }
    out
}

#' @rdname statModelMethods
#' @importFrom methods is

setMethod(
    "varContrast", "StatModel",
    function(object, L) {
        if (!is(L, "matrix")) L <- as.matrix(L)
        out <- matrix(NA, ncol(L), ncol(L))
        rownames(out) <- colnames(out) <- colnames(L)
        vcovUnsc <- getVcovUnscaled(object)
        ## failed fit, or no posterior variance (the NA must not become 0 below)
        if (all(is.na(vcovUnsc)) || is.na(object@varPosterior)) return(out)
        vcovTmp <- vcovUnsc * object@varPosterior
        known   <- rownames(L) %in% rownames(vcovTmp)
        hlp <- try({
            vcovSub <- vcovTmp[rownames(L)[known], rownames(L)[known], drop = FALSE]
            vcovSub[is.na(vcovSub)] <- 0
            t(L[known, , drop = FALSE]) %*% vcovSub %*% L[known, , drop = FALSE]
        }, silent = TRUE)
        if (!is(hlp, "try-error")) out[] <- hlp
        ## coefficients dropped from the fit have NA (co)variances
        coefs <- stats::setNames(diag(vcovUnsc), rownames(vcovUnsc))
        na_contr <- .na_contrasts(L, coefs, object@params$nonest.basis)
        out[na_contr, ] <- NA_real_
        out[, na_contr] <- NA_real_
        return(out)
    }
)
