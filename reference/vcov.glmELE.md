# Extract Variance-Covariance Matrix from a `glmELE` Object

Extracts the variance-covariance matrix of the main parameters for a
specific weighting method.

## Usage

``` r
# S3 method for class 'glmELE'
vcov(object, weight.matrix = NULL, ...)
```

## Arguments

- object:

  An object of class `"glmELE"`.

- weight.matrix:

  Character string specifying which weighting method to return. Defaults
  to the first method found in the object.

- ...:

  Additional arguments passed to methods.

## Value

A matrix of the estimated covariances between the parameter estimates.

## Examples

``` r
data(brfss, package = "postlink")

adj_object <- adjELE(linked.data = brfss,
                     m.rate = unique(brfss$m.rate),
                     blocks = imonth,
                     weight.matrix = "BLUE")

fit <- plglm(Weight ~ Height + Physhlth + Menthlth + Exerany,
             family = "gaussian", adjustment = adj_object)

vcov(fit)
#>              (Intercept)        Height      Physhlth      Menthlth
#> (Intercept) 423.63164761 -7.614001e-01 -1.973437e-01 -4.992544e-02
#> Height       -0.76140007  1.481602e-03  3.665571e-05  9.130438e-06
#> Physhlth     -0.19734366  3.665571e-05  2.538905e-02 -1.144318e-02
#> Menthlth     -0.04992544  9.130438e-06 -1.144318e-02  3.414804e-02
#> Exerany     -10.86407166 -1.606993e-03  4.055464e-02 -3.330145e-03
#>                   Exerany
#> (Intercept) -10.864071660
#> Height       -0.001606993
#> Physhlth      0.040554643
#> Menthlth     -0.003330145
#> Exerany       4.403416814
```
