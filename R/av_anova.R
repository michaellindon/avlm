#' Convert an aov Object to Anytime-Valid aov (avaov)
#'
#' Converts an object of class \code{aov} to an anytime-valid version by setting the
#' precision parameter \code{g} as an attribute and updating the class.
#'
#' @param model An \code{aov} object resulting from an ANOVA analysis.
#' @param g A positive precision parameter for anytime-valid inference (see \code{\link{av.lm}}). Default is 1.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @details The ANOVA table uses sequential (Type I) sums of squares, as \code{\link[stats]{summary.aov}}
#' does, so in unbalanced designs each term is tested given the terms listed before it and the
#' p-values depend on the order of the terms. Each row is the anytime-valid version of that
#' sequential F-test. The object also inherits from \code{avlm}, so \code{\link{confint}} and
#' \code{\link{vcov}} give anytime-valid intervals for the coefficients.
#'
#' @return An object of class \code{avaov} (inheriting from \code{avlm}) with anytime-valid p-values.
#' @export
av.aov <- function(model, g = 1, ...) {
  if (inherits(model, "mlm")) {
    stop("av() does not yet support multivariate responses (class \"maov\").")
  }
  check_g(g)
  attr(model, "g") <- g
  class(model) <- c("avaov", "avlm", class(model))
  return(model)
}

# Replace the Pr(>F) column of an ANOVA table (one row per term plus a residual row) with
# anytime-valid p-values in a column named "p value", since they are not tail probabilities of
# the F distribution; the residual row has no F value and stays NA.
av_anova_pvalues <- function(tab, nu, n, g) {
  f <- tab$`F value`
  is_term <- !is.na(f)
  p <- rep(NA_real_, nrow(tab))
  p[is_term] <- p_G_f(log_G_f(f[is_term], tab$Df[is_term], nu, n, g))
  tab$`Pr(>F)` <- p
  names(tab)[names(tab) == "Pr(>F)"] <- "p value"
  tab
}

# print.anova only formats the last column as p-values (with significance stars) if it is
# named "Pr(...)", so the tables are printed under that name and the header is put back.
print_av_anova <- function(tab, ...) {
  names(tab)[names(tab) == "p value"] <- "Pr(>F)"
  gsub("Pr\\(>F\\)", "p value", capture.output(print(tab, ...)))
}


#' Summary Method for Anytime-Valid aov Objects
#'
#' This method produces a summary for objects of class \code{avaov}. It first calls the
#' default \code{summary.aov} method and then replaces the standard p-values with anytime-valid p-values 
#' calculated using the precision parameter \code{g}.
#'
#' @param object An object of class \code{avaov} created by \code{av.aov}.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return A summary object of class \code{summary.avaov}: a list holding one ANOVA table whose
#' anytime-valid p-values are in the column \code{p value} (not \code{Pr(>F)}, since they are
#' not tail probabilities of the F distribution).
#' 
#' @examples
#' 
#' # Fit an ANOVA model to the iris dataset.
#' # This model tests whether the sepal length differs by species.
#' fit_aov <- aov(Sepal.Length ~ Species, data = iris)
#'
#' # Convert the standard aov object to an anytime-valid aov (avaov) with precision parameter g = 1.
#' av_fit_aov <- av(fit_aov, g = 1)
#'
#' # Print the summary of the anytime-valid ANOVA model.
#' # The summary replaces standard p-values with anytime-valid p-values.
#' summary(av_fit_aov)
#' 
#' @export
summary.avaov <- function(object, ...) {
  # Not NextMethod(): the next class is avlm, whose summary is not an ANOVA table.
  summ <- summary.aov(object, ...)
  class(summ) <- c("summary.avaov", class(summ))
  g <- attr(object, "g")
  attr(summ, "g") <- g

  nu <- object$df.residual
  n <- nu + object$rank
  # summary.aov returns a list holding one ANOVA table.
  summ[] <- lapply(summ, av_anova_pvalues, nu = nu, n = n, g = g)
  summ
}

#' Anytime-Valid ANOVA Table for an avlm Object
#'
#' Computes a sequential (Type I) ANOVA table with anytime-valid p-values: each term is tested
#' given the terms listed before it. Comparing several models (\code{anova(fit1, fit2)}) is not
#' supported.
#'
#' With the classical covariance this is the table of \code{\link[stats]{anova.lm}} with its
#' p-values replaced by anytime-valid ones, using the same e-values as
#' \code{\link{summary.avaov}}.
#'
#' When the object was created with \code{vcov_estimator} or \code{cluster}, sums of squares are
#' not used. Each row is instead the robust Wald test of that term's coefficients in the model
#' holding the terms up to and including it, with the heteroskedasticity- or cluster-robust
#' covariance of that model, as in the joint test of \code{\link{summary.avlm}} (Lindon et al.,
#' 2026, Section 5; Lindon, 2026). The table then has the columns \code{Df}, \code{Res.Df} (the
#' denominator degrees of freedom: residual degrees of freedom of that model, or clusters minus
#' one), \code{F value} (the Wald statistic divided by \code{Df}) and \code{p value}. A term whose
#' robust covariance is singular gets p-value 1.
#'
#' The p-value column is named \code{p value} rather than \code{Pr(>F)}, since an anytime-valid
#' p-value is not a tail probability of the F distribution.
#'
#' @param object An \code{avlm} object.
#' @param ... Must be empty.
#'
#' @return An \code{anova} table with anytime-valid p-values in the column \code{p value}.
#' @examples
#' fit <- lm(mpg ~ wt + hp, data = mtcars)
#' anova(av(fit, g = 1))
#'
#' # Heteroskedasticity-robust Wald tests
#' anova(av(fit, g = 1, vcov_estimator = "HC1"))
#' @export
anova.avlm <- function(object, ...) {
  if (...length() > 0) {
    stop("anova() on an avlm object takes a single model.")
  }
  g <- attr(object, "g")
  av_heading <- paste0("Anytime-valid p-values (g = ", format(g), ")\n")
  if (!is.null(attr(object, "vcov_estimator")) || !is.null(attr(object, "cluster"))) {
    tab <- av_robust_anova(object, g)
    attr(tab, "heading") <- c(attr(tab, "heading"), av_heading)
    return(tab)
  }
  tab <- NextMethod()
  attr(tab, "heading") <- c(attr(tab, "heading"), av_heading)
  tab <- av_anova_pvalues(tab, object$df.residual, object$df.residual + object$rank, g)
  class(tab) <- c("anova.avlm", class(tab))
  tab
}

# Sequential robust Wald tests: term j is tested in the least-squares fit on the columns of
# terms 1..j, with the sandwich covariance of that fit.
av_robust_anova <- function(object, g) {
  ok <- !is.na(coef(object))
  X <- model.matrix(object)
  assign <- attr(X, "assign")[ok]
  X <- X[, ok, drop = FALSE]
  y <- object$fitted.values + object$residuals
  if (!is.null(object$offset)) y <- y - object$offset
  vcov_estimator <- attr(object, "vcov_estimator")
  cluster_f <- attr(object, "cluster")
  w <- object$weights
  if (!is.null(w)) {
    keep <- w != 0
    X <- X[keep, , drop = FALSE] * sqrt(w[keep])
    y <- y[keep] * sqrt(w[keep])
    if (!is.null(cluster_f)) cluster_f <- droplevels(cluster_f[keep])
  }
  if (!is.null(cluster_f)) warn_few_clusters(nlevels(cluster_f), ncol(X))

  term_ids <- setdiff(unique(assign), 0L)
  rows <- lapply(term_ids, function(j) {
    Xj <- X[, assign <= j, drop = FALSE]
    fit <- lm.fit(Xj, y)
    info <- sandwich_vcov(Xj, fit$residuals, vcov_estimator, cluster_f)
    tested <- assign[assign <= j] == j
    test <- av_wald_test(fit$coefficients[tested], info$vcov[tested, tested, drop = FALSE], info, g)
    data.frame(Df = sum(tested), Res.Df = info$nu, `F value` = test$f, `p value` = test$p,
               check.names = FALSE)
  })
  tab <- if (length(rows)) {
    do.call(rbind, rows)
  } else {
    data.frame(Df = integer(), Res.Df = numeric(), `F value` = numeric(), `p value` = numeric(),
               check.names = FALSE)
  }
  rownames(tab) <- attr(terms(object), "term.labels")[term_ids]
  type <- if (is.null(cluster_f)) vcov_estimator else "CR1"
  structure(tab,
            heading = c(paste0("Analysis of Variance Table (", type, " robust Wald tests)\n"),
                        paste("Response:", deparse(formula(object)[[2L]]))),
            class = c("anova.avlm", "anova", "data.frame"))
}

#' Print Method for Anytime-Valid ANOVA Tables
#'
#' Prints the table returned by \code{\link{anova.avlm}}, formatting its \code{p value} column
#' as p-values (with significance stars) the way \code{\link[stats]{anova}} tables are printed.
#'
#' @param x An object returned by \code{anova.avlm}.
#' @param ... Additional arguments passed to the default printing method.
#'
#' @return Invisibly returns \code{x}.
#' @export
print.anova.avlm <- function(x, ...) {
  tab <- x
  class(tab) <- setdiff(class(tab), "anova.avlm")
  cat(print_av_anova(tab, ...), sep = "\n")
  invisible(x)
}

#' Print Method for summary.avaov Objects
#'
#' This method prints the summary of an \code{avaov} object the way
#' \code{\link[stats]{summary.aov}} tables are printed, with the p-values under "p value", and
#' adds a note indicating that anytime-valid inference is used.
#'
#' @param x An object of class \code{summary.avaov}.
#' @param digits The number of significant digits to use when printing. Defaults to a value based on options.
#' @param signif.stars Logical indicating whether significance stars should be printed.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return Invisibly returns the summary object.
#' @export
print.summary.avaov <- function(x, digits = max(3L, getOption("digits") - 3L), 
                                signif.stars = getOption("show.signif.stars"), ...) {
  
  tab <- x
  class(tab) <- setdiff(class(tab), "summary.avaov")
  tab[] <- lapply(tab, function(t) {
    names(t)[names(t) == "p value"] <- "Pr(>F)"
    t
  })
  output <- gsub("Pr\\(>F\\)", "p value",
                 capture.output(print(tab, digits = digits, signif.stars = signif.stars, ...)))
  cat(paste(output, collapse = "\n"))
  cat("\nAnytime-Valid: TRUE (g = ", format(attr(x, "g"), digits = digits), ")\n", sep = "")

  invisible(x)
}


