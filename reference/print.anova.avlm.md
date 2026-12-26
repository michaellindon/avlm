# Print Method for Anytime-Valid ANOVA Tables

Prints the table returned by
[`anova.avlm`](https://michaellindon.github.io/avlm/reference/anova.avlm.md)
with the p-value column headed "p value" rather than "Pr(\>F)", since an
anytime-valid p-value is not a tail probability of the F distribution.
The column is still named `Pr(>F)` in the object itself, as in
[`summary.avaov`](https://michaellindon.github.io/avlm/reference/summary.avaov.md).

## Usage

``` r
# S3 method for class 'anova.avlm'
print(x, ...)
```

## Arguments

- x:

  An object returned by `anova.avlm`.

- ...:

  Additional arguments passed to the default printing method.

## Value

Invisibly returns `x`.
