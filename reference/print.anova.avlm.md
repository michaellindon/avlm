# Print Method for Anytime-Valid ANOVA Tables

Prints the table returned by
[`anova.avlm`](https://michaellindon.github.io/avlm/reference/anova.avlm.md),
formatting its `p value` column as p-values (with significance stars)
the way [`anova`](https://rdrr.io/r/stats/anova.html) tables are
printed.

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
