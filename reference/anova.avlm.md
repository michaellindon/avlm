# Anytime-Valid ANOVA Table for an avlm Object

Computes a sequential (Type I) ANOVA table with anytime-valid p-values:
each term is tested given the terms listed before it. Comparing several
models (`anova(fit1, fit2)`) is not supported.

## Usage

``` r
# S3 method for class 'avlm'
anova(object, ...)
```

## Arguments

- object:

  An `avlm` object.

- ...:

  Must be empty.

## Value

An `anova` table with anytime-valid p-values in the column `p value`.

## Details

With the classical covariance this is the table of
[`anova.lm`](https://rdrr.io/r/stats/anova.lm.html) with its p-values
replaced by anytime-valid ones, using the same e-values as
[`summary.avaov`](https://michaellindon.github.io/avlm/reference/summary.avaov.md).

When the object was created with `vcov_estimator` or `cluster`, sums of
squares are not used. Each row is instead the robust Wald test of that
term's coefficients in the model holding the terms up to and including
it, with the heteroskedasticity- or cluster-robust covariance of that
model, as in the joint test of
[`summary.avlm`](https://michaellindon.github.io/avlm/reference/summary.avlm.md)
(Lindon et al., 2026, Section 5; Lindon, 2026). The table then has the
columns `Df`, `Res.Df` (the denominator degrees of freedom: residual
degrees of freedom of that model, or clusters minus one), `F value` (the
Wald statistic divided by `Df`) and `p value`. A term whose robust
covariance is singular gets p-value 1.

The p-value column is named `p value` rather than `Pr(>F)`, since an
anytime-valid p-value is not a tail probability of the F distribution.

## Examples

``` r
fit <- lm(mpg ~ wt + hp, data = mtcars)
anova(av(fit, g = 1))
#> Analysis of Variance Table
#> 
#> Response: mpg
#> Anytime-valid p-values (g = 1)
#> 
#>           Df Sum Sq Mean Sq F value    p value    
#> wt         1 847.73  847.73 126.041 4.411e-10 ***
#> hp         1  83.27   83.27  12.381   0.03364 *  
#> Residuals 29 195.05    6.73                      
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Heteroskedasticity-robust Wald tests
anova(av(fit, g = 1, vcov_estimator = "HC1"))
#> Analysis of Variance Table (HC1 robust Wald tests)
#> 
#> Response: mpg
#> Anytime-valid p-values (g = 1)
#> 
#>    Df Res.Df F value    p value    
#> wt  1     30  66.683 2.092e-07 ***
#> hp  1     29  20.713  0.002442 ** 
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```
