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
#> (Intercept) 429.28063351 -7.724206e-01 -1.928646e-01 -0.0841591498
#> Height       -0.77242059  1.502919e-03  2.923019e-05  0.0000699633
#> Physhlth     -0.19286461  2.923019e-05  2.538320e-02 -0.0114271016
#> Menthlth     -0.08415915  6.996330e-05 -1.142710e-02  0.0341578296
#> Exerany     -10.83219451 -1.632147e-03  4.031409e-02 -0.0023175338
#>                   Exerany
#> (Intercept) -10.832194514
#> Height       -0.001632147
#> Physhlth      0.040314086
#> Menthlth     -0.002317534
#> Exerany       4.396096460
```
