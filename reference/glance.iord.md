# Glance at an ordered / inflated ordered fit (broom method)

Glance at an ordered / inflated ordered fit (broom method)

## Usage

``` r
# S3 method for class 'iord'
glance(x, ...)
```

## Arguments

- x:

  An `"iord"` object.

- ...:

  Unused.

## Value

A one-row data frame: `logLik`, `AIC`, `BIC`, `df`, `nobs`, and for
inflated models `inflate` (the category) and `share_inflated` (its
observed share).

## See also

[`compare_models()`](https://bagozzib.github.io/iop/reference/compare_models.md)
for several fits side by side.

Other broom methods:
[`augment.iord()`](https://bagozzib.github.io/iop/reference/augment.iord.md),
[`tidy.iord()`](https://bagozzib.github.io/iop/reference/tidy.iord.md)
