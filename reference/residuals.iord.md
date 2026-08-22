# Residuals for ordered / inflated ordered fits

Ordinal outcomes have no canonical residual; two are offered.
`"response"` is the observed category index minus its expected index
under the fitted probabilities (on the 0, 1, ..., J-1 scale).
`"pearson"` divides that by the fitted standard deviation of the index.
For model checking prefer the simulation route:
[`simulate()`](https://rdrr.io/r/stats/simulate.html) feeds
[`DHARMa::createDHARMa()`](https://rdrr.io/pkg/DHARMa/man/createDHARMa.html);
see
[`simulate.iord()`](https://bagozzib.github.io/iop/reference/simulate.iord.md).

## Usage

``` r
# S3 method for class 'iord'
residuals(object, type = c("response", "pearson"), ...)
```

## Arguments

- object:

  An `"iord"` object.

- type:

  `"response"` or `"pearson"`.

- ...:

  Unused.

## Value

A numeric vector.

## See also

[`simulate.iord()`](https://bagozzib.github.io/iop/reference/simulate.iord.md)
for simulated-residual diagnostics with DHARMa;
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) for the fitted
category probabilities.

Other simulation and diagnostics:
[`iord-distribution`](https://bagozzib.github.io/iop/reference/iord-distribution.md),
[`riop()`](https://bagozzib.github.io/iop/reference/riop.md),
[`simulate.iord()`](https://bagozzib.github.io/iop/reference/simulate.iord.md)

## Examples

``` r
data(bp)
m <- oprobit(violence ~ loggdppc + parliament + disaster, data = bp)
r <- residuals(m, type = "pearson")
summary(r)
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#> -4.610060 -0.650468 -0.468911 -0.005958  0.582826  5.264554 
## the simulation route, preferred for model checking
s <- simulate(m, nsim = 5)
dim(s)
#> [1] 1984    5
```
