## ---------------------------------------------------------------------------
## Classification and probabilistic-accuracy measures for a fit (the
## ziopclassification suite of Dale and Sirchenko 2021): confusion matrix,
## share correctly classified, Brier and ranked probability scores, and the
## per-category precision, recall (hit rate), and adjusted noise-to-signal ratio.
## ---------------------------------------------------------------------------

#' Classification table and accuracy scores
#'
#' Summarizes how well a fitted model's predicted probabilities reproduce the
#' observed categories: the classification (confusion) table of observed
#' versus modal predicted categories, the share of correct classifications,
#' the Brier score and the ranked probability score (both strictly proper
#' scoring rules, smaller is better, 0 for perfect probabilistic prediction),
#' and for every category the precision, the recall (hit rate), and the
#' adjusted noise-to-signal ratio of Kaminsky and Reinhart (1999). The same
#' measures are used by Dale and Sirchenko (2021) to compare ordered and
#' inflated ordered fits; because they are computed from predicted
#' probabilities they apply identically to every model in the package and to
#' new data.
#'
#' @param object An `"iord"` object.
#' @param newdata Optional data frame with the covariates and the response, to
#'   score out of sample; default is the estimation data.
#' @param weights Optional prior weights for `newdata` (the fit's weights are
#'   used for the estimation data).
#' @return An object of class `"iop_classification"`: a list with `table`
#'   (observed in rows, predicted in columns; with weights, sums of weights
#'   per cell, so that it agrees with the weighted scores), `correct` (share correctly
#'   classified), `brier`, `rps` (ranked probability score), `by_category`
#'   (precision, recall, noise-to-signal, and the observed share per
#'   category), `n`, and `loglik` (the per-observation mean log score,
#'   another proper scoring rule).
#' @details The modal-class accuracy measures (share correctly classified,
#'   precision, recall) can look poor for a minority category even when the
#'   model is well specified: the modal category of a probability vector is
#'   rarely a minority category, so its recall is often zero; the proper
#'   scoring rules (Brier, ranked probability, log score) are the better
#'   summaries of fit.
#' The Brier score is \eqn{\frac{1}{n}\sum_i \sum_j (P_{ij} -
#'   I_{ij})^2} and the ranked probability score \eqn{\frac{1}{n}\sum_i
#'   \sum_j (Q_{ij} - D_{ij})^2} with \eqn{Q} and \eqn{D} the cumulative
#'   predicted probabilities and the cumulative indicator; both are
#'   weighted by the prior weights when present. Precision is TP/(TP + FP),
#'   recall TP/(TP + FN), and the adjusted noise-to-signal ratio
#'   \{FP/(FP + TN)\}/\{TP/(TP + FN)\}, all from the modal-category
#'   classification.
#' @references Brier, G.W. (1950). Verification of forecasts expressed in
#'   terms of probability. \emph{Monthly Weather Review}, 78, 1-3. Epstein,
#'   E.S. (1969). A scoring system for probability forecasts of ranked
#'   categories. \emph{Journal of Applied Meteorology}, 8, 985-987. Kaminsky,
#'   G.L. and Reinhart, C.M. (1999). The twin crises: The causes of banking
#'   and balance-of-payments problems. \emph{American Economic Review}, 89,
#'   473-500. Dale, D. and Sirchenko, A. (2021). Estimation of nested and
#'   zero-inflated ordered probit models. \emph{Stata Journal}, 21, 3-38.
#' @examples
#' data(bp)
#' m_op <- oprobit(violence ~ loggdppc + parliament + disaster, data = bp)
#' m_zi <- iop(violence ~ loggdppc + parliament + disaster | loggdppc + parliament + disaster,
#'             data = bp, inflate = "bottom")
#' classification(m_op)
#' classification(m_zi)
#' c(op = classification(m_op)$brier, ziop = classification(m_zi)$brier)
#' @seealso [predict.iord()], [compare_models()], [vuong()]
#' @family model comparison
#' @export
classification <- function(object, newdata = NULL, weights = NULL) {
  if (!inherits(object, "iord")) stop("'object' must be a fitted iop-package model.")
  if (is.null(newdata)) {
    P <- object$fitted.values; y <- object$y; w <- object$weights
  } else {
    P <- predict(object, newdata = newdata, type = "prob")
    rn <- all.vars(object$formula)[1L]
    if (!rn %in% names(newdata)) stop("'newdata' must contain the response (", rn, ").")
    yy <- newdata[[rn]]; if (is.character(yy)) yy <- factor(yy)
    y <- match(as.character(yy), object$levels) - 1L
    if (anyNA(y)) stop("'newdata' response has values outside the fitted categories.")
    w <- if (is.null(weights)) rep(1, length(y)) else as.numeric(weights)
    if (length(w) != length(y)) stop("'weights' must have one entry per row of 'newdata'.")
  }
  J <- object$J; lev <- object$levels; n <- length(y)
  pred <- max.col(P, ties.method = "first") - 1L
  ## the table carries the weights too (sums of weights per cell), so that it
  ## agrees with the weighted share correctly classified printed under it
  tab <- stats::xtabs(w ~ observed + predicted,
                      data.frame(w = w, observed = factor(lev[y + 1L], levels = lev), predicted = factor(lev[pred + 1L], levels = lev)))
  tab <- unclass(tab); attr(tab, "call") <- NULL; class(tab) <- "table"
  wsum <- sum(w)
  correct <- sum(w * (pred == y)) / wsum
  I <- matrix(0, n, J); I[cbind(seq_len(n), y + 1L)] <- 1
  brier <- sum(w * rowSums((P - I)^2)) / wsum
  Q <- t(apply(P, 1L, cumsum)); Dm <- t(apply(I, 1L, cumsum))
  if (J == 1L) { Q <- matrix(Q, n, 1L); Dm <- matrix(Dm, n, 1L) }
  rps <- sum(w * rowSums((Q - Dm)^2)) / wsum
  logscore <- sum(w * log(pmax(P[cbind(seq_len(n), y + 1L)], 1e-300))) / wsum
  byc <- t(vapply(seq_len(J) - 1L, function(j) {
    tp <- sum(w * (pred == j & y == j)); fp <- sum(w * (pred == j & y != j))
    fn <- sum(w * (pred != j & y == j)); tn <- sum(w * (pred != j & y != j))
    prec <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
    rec  <- if (tp + fn > 0) tp / (tp + fn) else NA_real_
    nts  <- if (is.finite(rec) && rec > 0 && fp + tn > 0) (fp / (fp + tn)) / rec else NA_real_
    c(share = sum(w * (y == j)) / wsum, predicted_share = sum(w * (pred == j)) / wsum, precision = prec, recall = rec, noise_to_signal = nts)
  }, numeric(5)))
  rownames(byc) <- lev
  structure(list(table = tab, correct = correct, brier = brier, rps = rps, logscore = logscore,
                 by_category = as.data.frame(byc), n = n, model = .model_title(object)),
            class = "iop_classification")
}

#' @export
print.iop_classification <- function(x, digits = 3, ...) {
  cat("Classification and accuracy:", x$model, "\n\n")
  print(x$table)
  cat(sprintf("\nCorrectly classified: %.1f%%   Brier score: %.*f   Ranked probability score: %.*f   Mean log score: %.*f\n",
              100 * x$correct, digits, x$brier, digits, x$rps, digits, x$logscore))
  cat("\nBy category (modal-category classification):\n")
  print(round(x$by_category, digits))
  invisible(x)
}
