# Compute Racial Disparities from Model Estimates

This function lets you easily compute differences in conditional
expectations between all pairs of specified racial groups.

## Usage

``` r
disparities(x, subgroup = FALSE, races = TRUE)
```

## Arguments

- x:

  A `birdie` model object.

- subgroup:

  If `TRUE`, return subgroup-level (rather than marginal) disparity
  estimates.

- races:

  A character vector of racial groups to compute disparities for. The
  special value `TRUE`, the default, computes disparities for all racial
  groups.

## Value

A data frame containing a row with every possible disparity for the
specified `races`, which are identified by columns `race_1` and
`race_2`. The reported disparity is `estimate_1 - estimate_2`.

## Examples

``` r
data(pseudo_vf)
r_probs = bisg(~ nm(last_name) + zip(zip), data=pseudo_vf)
fit = birdie(r_probs, turnout ~ 1, data=pseudo_vf)

disparities(fit)
#> # A tibble: 60 × 6
#>    race_1 race_2 turnout estimate_1 estimate_2 disparity
#>    <chr>  <chr>  <chr>        <dbl>      <dbl>     <dbl>
#>  1 black  white  no           0.355      0.306    0.0495
#>  2 black  white  yes          0.645      0.694   -0.0495
#>  3 hisp   white  no           0.397      0.306    0.0907
#>  4 hisp   white  yes          0.603      0.694   -0.0907
#>  5 asian  white  no           0.642      0.306    0.337 
#>  6 asian  white  yes          0.358      0.694   -0.337 
#>  7 aian   white  no           0.760      0.306    0.454 
#>  8 aian   white  yes          0.240      0.694   -0.454 
#>  9 other  white  no           0.152      0.306   -0.154 
#> 10 other  white  yes          0.848      0.694    0.154 
#> # ℹ 50 more rows
disparities(fit, races=c("white", "black"))
#> # A tibble: 4 × 6
#>   race_1 race_2 turnout estimate_1 estimate_2 disparity
#>   <chr>  <chr>  <chr>        <dbl>      <dbl>     <dbl>
#> 1 black  white  no           0.355      0.306    0.0495
#> 2 black  white  yes          0.645      0.694   -0.0495
#> 3 white  black  no           0.306      0.355   -0.0495
#> 4 white  black  yes          0.694      0.645    0.0495
```
