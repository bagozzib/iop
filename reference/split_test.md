# Test of a common versus category-specific split equation

Tests the restriction that the inflation (split) equation is the same
for every non-inflated category – the ZiOP / MiOP / TiOP – against the
category-specific split of Brown, Harris and Spencer (2020)
(`split = "category"`): a Lagrange-multiplier (score) test computed from
the common-split fit alone, and the likelihood-ratio test from the
category-specific refit (or from the stored common-split counterpart
when `object` was fit with `split = "category"`). Under the null both
statistics are chi-squared with `(J - 2)` times the number of split
coefficients degrees of freedom (plus `J - 2` for the correlations when
`correlated = TRUE`).

## Usage

``` r
split_test(object, lr = TRUE)
```

## Arguments

- object:

  An `"iop"` or `"iol"` fit with `split = "common"` (the default) or
  `split = "category"`.

- lr:

  Also compute the likelihood-ratio test (refits the category-specific
  model when `object` has a common split).

## Value

A data frame of class `"split_test"` with one row per test (`LM`, and
`LR` when requested): `statistic`, `df`, `p.value`, and the
log-likelihoods of the two models on the LR row.

## Details

The LM statistic is \\s' \[S'S\]^{-1} s\\, with \\S\\ the
per-observation score matrix of the category-specific model evaluated at
the common-split estimates (every split equation set equal to the common
one) and \\s\\ its column sums; the outer-product-of-gradients
information is the one Brown, Harris and Spencer use. It needs no refit.
The LR test refits the category-specific model, which is nested in the
restricted one as an interior restriction, so the classical reference
applies (unlike the ordered-versus-inflated comparison of
[`inflation_test()`](https://bagozzib.github.io/iop/reference/inflation_test.md)).
The two statistics agree closely in well-behaved samples; a large gap
between them is itself a warning about the category-specific fit's
identification.

## References

Brown, S., Harris, M.N. and Spencer, C. (2020). Modelling category
inflation with multiple inflation processes: Estimation, specification,
and testing. *Oxford Bulletin of Economics and Statistics*, 82,
1342-1361.

## See also

[`iop()`](https://bagozzib.github.io/iop/reference/inflated.md)
(`split`),
[`inflation_test()`](https://bagozzib.github.io/iop/reference/inflation_test.md),
[`lr_test()`](https://bagozzib.github.io/iop/reference/lr_test.md)

Other model comparison:
[`classification()`](https://bagozzib.github.io/iop/reference/classification.md),
[`compare_models()`](https://bagozzib.github.io/iop/reference/compare_models.md),
[`inflation_test()`](https://bagozzib.github.io/iop/reference/inflation_test.md),
[`lr_test()`](https://bagozzib.github.io/iop/reference/lr_test.md),
[`parallel_test()`](https://bagozzib.github.io/iop/reference/parallel_test.md),
[`vuong()`](https://bagozzib.github.io/iop/reference/vuong.md)

## Examples

``` r
set.seed(8)
G <- cbind(c(0.3, 1), c(0.3, 1))                # equal split equations: the common model holds
d <- riop(800, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = G, inflate = "bottom")
m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
split_test(m)
#> Test of a common split equation against category-specific split equations (Brown, Harris and Spencer 2020)
#>  test statistic df p.value logLik_common logLik_category
#>    LM     0.246  2   0.884       -578.82              NA
#>    LR     0.209  2   0.901       -578.82         -578.72
# \donttest{
G2 <- cbind(c(0.3, 1.2), c(1.0, 0.2))            # different split equations
d2 <- riop(800, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = G2, inflate = "bottom")
split_test(iop(y ~ x1 + x2 | z1, d2, inflate = "bottom"))
#> Test of a common split equation against category-specific split equations (Brown, Harris and Spencer 2020)
#>  test statistic df  p.value logLik_common logLik_category
#>    LM    63.094  2 1.99e-14        -663.7              NA
#>    LR    39.371  2 2.82e-09        -663.7         -644.02
# }
```
