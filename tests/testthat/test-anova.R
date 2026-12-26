test_that("avaov objects give anytime-valid confidence intervals and covariances", {
  fit <- aov(Sepal.Length ~ Species, data = iris)
  av_fit <- av(fit, g = 2)
  expect_equal(confint(av_fit), confint(av(lm(Sepal.Length ~ Species, data = iris), g = 2)))
  expect_false(isTRUE(all.equal(confint(av_fit), confint(fit))))
  expect_equal(vcov(av_fit), vcov(fit))
})

test_that("anova() on an avlm object replaces the p-values with anytime-valid ones", {
  fit <- lm(mpg ~ wt + hp, data = mtcars)
  av_fit <- av(fit, g = 3)
  tab <- anova(av_fit)
  classical <- anova(fit)
  expect_equal(tab$`F value`, classical$`F value`)
  expect_equal(tab$Df, classical$Df)
  # same e-values as summary.avaov
  expected <- summary(av(aov(mpg ~ wt + hp, data = mtcars), g = 3))[[1]]$`p value`
  expect_equal(tab$`p value`, expected)
  expect_true(all(tab$`p value`[1:2] >= classical$`Pr(>F)`[1:2]))
  expect_true(is.na(tab$`p value`[3]))
  expect_false("Pr(>F)" %in% names(tab))
  expect_output(print(tab), "Anytime-valid")
  printed <- paste(capture.output(print(tab)), collapse = "\n")
  expect_match(printed, "p value", fixed = TRUE)
  expect_no_match(printed, "Pr(>F)", fixed = TRUE)
  expect_error(anova(av_fit, fit), "single model")
})

test_that("avaov summaries store and print their p-values as \"p value\"", {
  s <- summary(av(aov(Sepal.Length ~ Species, data = iris), g = 2))
  expect_equal(names(s[[1]]), c("Df", "Sum Sq", "Mean Sq", "F value", "p value"))
  printed <- paste(capture.output(print(s)), collapse = "\n")
  expect_match(printed, "p value", fixed = TRUE)
  expect_match(printed, "***", fixed = TRUE)
  expect_no_match(printed, "Pr(>F)", fixed = TRUE)
})

test_that("avaov summaries report g and reject multivariate responses", {
  expect_output(print(summary(av(aov(Sepal.Length ~ Species, data = iris), g = 2.5))), "g = 2.5")
  expect_error(av(aov(cbind(mpg, qsec) ~ factor(cyl), data = mtcars)), "multivariate")
})

test_that("too few clusters for the coefficients gives a warning", {
  fit <- lm(mpg ~ wt + hp + qsec, data = mtcars)
  expect_warning(summary(av(fit, cluster = ~ am)), "singular")
  expect_warning(confint(av(fit, cluster = ~ am)), "singular")
  expect_no_warning(summary(av(lm(mpg ~ wt, data = mtcars), cluster = ~ cyl)))
})

test_that("confint validates level", {
  expect_error(confint(av(lm(mpg ~ wt, data = mtcars)), level = 1.5), "level")
})

test_that("anova() uses the robust covariance requested in av()", {
  fit <- lm(mpg ~ wt + factor(cyl) + hp, data = mtcars)
  classical <- anova(av(fit, g = 2))
  for (args in list(list(vcov_estimator = "HC1"), list(vcov_estimator = "HC3"), list(cluster = ~ carb))) {
    av_robust <- function(model) do.call(av, c(list(model, g = 2), args))
    tab <- anova(av_robust(fit))
    expect_equal(rownames(tab), c("wt", "factor(cyl)", "hp"))
    expect_equal(tab$Df, c(1, 2, 1))
    expect_false(isTRUE(all.equal(tab$`F value`, classical$`F value`[1:3])))

    # The first term is the joint test of summary() on the model holding only that term.
    first <- summary(av_robust(lm(mpg ~ wt, data = mtcars)))
    expect_equal(tab$`F value`[1], unname(first$fstatistic[1]))
    expect_equal(tab$Res.Df[1], unname(first$fstatistic[3]))
    expect_equal(tab$`p value`[1], attr(first, "f_pvalue"))

    # The last term is the single-coefficient test of summary() on the full model.
    last <- summary(av_robust(fit))$coefficients["hp", ]
    expect_equal(tab$`F value`[3], unname(last[3]^2))
    expect_equal(tab$`p value`[3], unname(last[4]))

    # A middle term is the Wald test of its coefficients in the model up to that term.
    mid <- av_robust(lm(mpg ~ wt + factor(cyl), data = mtcars))
    b <- coef(mid)[3:4]
    expect_equal(tab$`F value`[2], as.numeric(crossprod(b, solve(vcov(mid)[3:4, 3:4], b))) / 2)
  }
  expect_output(print(anova(av(fit, vcov_estimator = "HC1"))), "HC1 robust Wald tests")
  expect_output(print(anova(av(fit, cluster = ~ carb))), "CR1 robust Wald tests")
  robust <- anova(av(fit, vcov_estimator = "HC1"))
  expect_equal(names(robust), c("Df", "Res.Df", "F value", "p value"))
  printed <- paste(capture.output(print(robust)), collapse = "\n")
  expect_match(printed, "p value", fixed = TRUE)
  expect_no_match(printed, "Pr(>F)", fixed = TRUE)
})

test_that("robust anova() handles weights, aliased terms and singular covariances", {
  w <- rep(c(1, 2, 0, 3), 8)
  wfit <- lm(mpg ~ wt + hp, data = mtcars, weights = w)
  tab <- anova(av(wfit, vcov_estimator = "HC0"))
  last <- summary(av(wfit, vcov_estimator = "HC0"))$coefficients["hp", ]
  expect_equal(tab$`F value`[2], unname(last[3]^2))
  expect_equal(tab$`p value`[2], unname(last[4]))
  expect_equal(tab$Res.Df, c(22, 21))

  d <- transform(mtcars, wt2 = 2 * wt)
  aliased <- anova(av(lm(mpg ~ wt + wt2 + hp, data = d), vcov_estimator = "HC1"))
  expect_equal(rownames(aliased), c("wt", "hp"))
  expect_equal(aliased, anova(av(lm(mpg ~ wt + hp, data = d), vcov_estimator = "HC1")),
               ignore_attr = TRUE)

  # two clusters cannot identify a three-coefficient term: p-value 1, as in summary()
  expect_warning(few <- anova(av(lm(mpg ~ wt + factor(carb), data = mtcars), cluster = ~ am)),
                 "singular")
  expect_equal(few$`p value`[2], 1)
  expect_true(is.na(few$`F value`[2]))

  expect_equal(nrow(anova(av(lm(mpg ~ 1, data = mtcars), vcov_estimator = "HC0"))), 0)
})
