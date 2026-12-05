# Bayesian Improved Surname Geocoding (BISG)

Calculates individual probabilities of belonging to racial groups given
last name, location, and other covariates (optional). The standard
function `bisg()` treats the input tables as fixed. An alternative
function `bisg_me()`, assumes that the input tables are subject to
measurement error, and uses a Gibbs sampler to impute the individual
race probabilities, using the model of Imai et al. (2022).

## Usage

``` r
bisg(
  formula,
  data = NULL,
  p_r = p_r_natl(),
  p_rgx = NULL,
  p_rs = NULL,
  save_rgx = TRUE,
  save_sr = FALSE
)

bisg_me(
  formula,
  data = NULL,
  p_r = p_r_natl(),
  p_rgx = NULL,
  p_rs = NULL,
  iter = 1000,
  warmup = 100,
  cores = 1L
)

# S3 method for class 'bisg'
summary(object, p_r = NULL, ...)

# S3 method for class 'bisg'
predict(object, adj = NULL, ...)

# S3 method for class 'bisg'
simulate(object, nsim = 1, seed = NULL, ...)
```

## Arguments

- formula:

  A formula specifying the BISG model. Must include the special term
  `nm()` to identify the surname variable. Certain geographic variables
  can be identified similarly:
  [`zip()`](https://rdrr.io/r/utils/zip.html) for ZIP codes, and
  `state()` for states. If no other predictor variables are provided,
  then `bisg()` will automatically be able to build a table of census
  data to use in inference. If other predictor variables are included,
  or if other geographic identifiers are used, then the user must
  specify the `p_rgx` argument below. In this case, do *not* label the
  geographic variables with [`zip()`](https://rdrr.io/r/utils/zip.html)
  or `state()`, just include them as normal variables in the formula.
  The left-hand side of the formula is ignored. See the examples section
  below for sample formulas.

- data:

  The data frame containing the variables in `formula`.

- p_r:

  The prior distribution of race in the sample, as a numeric vector.
  Defaults to U.S. demographics as provided by
  [`p_r_natl()`](http://corymccartan.com/birdie/reference/p_r_natl.md).
  Can also set `p_r="est"` or `"estimate"` to estimate this from the
  observed surname and geographic distribution using an EM algorithm.
  Since the prior distribution on race strongly affects the calibration
  of the BISG probabilities and thus the accuracy of downstream
  estimates, users are encouraged to think carefully about an
  appropriate value for `p_r`. If no prior information on the racial
  makeup of the sample is available, and yet the sample is very
  different from the overall U.S. population, then `p_r="estimate"` will
  likely produce superior results.

- p_rgx:

  The distribution of race given location (G) and other covariates (X)
  specified in `formula`. Should be provided as a data frame, with
  columns matching the predictors in `formula`, and additional columns
  for each racial group containing the conditional probability for that
  racial group given the predictors. For example, if Census tracts are
  the only predictors, `p_rgx` should be a data frame with a tract
  column and columns `white`, `black`, etc. containing the racial
  distribution of each tract. If `formula` contains only labeled terms
  (like [`zip()`](https://rdrr.io/r/utils/zip.html)), then by default
  `p_rgx` will be constructed automatically from the most recent Census
  data. Thus, if a custom `p_rgx` is desired, do *not* use geographic
  labellers like [`zip()`](https://rdrr.io/r/utils/zip.html) in the
  formula.

  The `p_rgx` table will be normalized by row, so it can be provided as
  population counts as well. Column totals are used to calculate the
  reference race distribution, so counts are preferred and are required
  for `bisg_me()`. The
  [`census_race_geo_table()`](http://corymccartan.com/birdie/reference/census_race_geo_table.md)
  function can be helpful to prepare tables, as can be the `build_dec()`
  and `build_acs()` functions in the `censable` package.

  Note that no missing values are allowed in the predictors used in
  `p_rgx`. One can include a level `"<none>"` in the predictor columns
  of `p_rgx`, which will be imputed with the overall `p_r`. Thus it is
  important to preprocess `p_rgx` and/or the input data to ensure a 100%
  match rate.

- p_rs:

  The distribution of race given last name. As with `p_rgx`, should be
  provided as a data frame, with a column of names and additional
  columns for each racial group. Users should not have to specify this
  argument in most cases, as the table will be built from published
  Census surname tables automatically. Counts are required for
  `bisg_me()`. One of the last names can be `"<generic>"`, which, if
  included, will be used for any names not found in the table.

- save_rgx:

  If `TRUE`, save the `p_rgx` table (matched to each individual) as the
  `"p_rgx"` and `"gx"` attributes of the output. Necessary for some
  sensitivity analyses.

- save_sr:

  If `TRUE`, save the `p_sr` table (surname given race; matched to each
  individual as the `"p_sr"` and `"s"` attributes of the output.

- iter:

  How many sampling iterations in the Gibbs sampler

- warmup:

  How many burn-in iterations in the Gibbs sampler

- cores:

  How many parallel cores to use in computation. Around 4 seems to be
  optimal, even if more are available.

- object:

  An object of class `bisg`, the result of running `bisg()`.

- ...:

  Additional arguments to generic methods (ignored).

- adj:

  A point in the simplex that describes how BISG probabilities will be
  thresholded to produce point predictions. The probabilities are
  divided by `adj`, then the racial category with the highest
  probability is predicted. Can be used to trade off types of prediction
  error. Must be nonnegative but will be normalized to sum to 1. The
  default is to make no adjustment.

- nsim:

  The number of vectors to simulate. Defaults to 1.

- seed:

  Used to seed the random number generator. See
  [`stats::simulate()`](https://rdrr.io/r/stats/simulate.html).

## Value

An object of class `bisg`, which is just a data frame with some
additional attributes. The data frame has rows matching the input data
and columns for the race probabilities. The target and reference race
distributions are saved as the `"p_r"` and `"q_r"` attributes,
respectively.

## Methods (by generic)

- `summary(bisg)`: Summarize predicted race probabilities. Returns
  vector of individual entropies.

- `predict(bisg)`: Create point predictions of individual race. Returns
  factor vector of individual race labels. Strongly not recommended for
  any kind of inferential purpose, as biases may be extreme and in
  unpredictable directions.

- `simulate(bisg)`: Simulate race from the `Pr(R | G, X, S)`
  distribution.

## Functions

- `bisg()`: The standard BISG model.

- `bisg_me()`: The measurement error BISG model.

## Surname Matching

The Census surname table can be inspected with the following code:

    readRDS(system.file("extdata", "names_2010_counts.rds", package="birdie"))

Surnames are processed with
[`proc_name()`](http://corymccartan.com/birdie/reference/preproc.md)
before being matched to the table. The code also recognizes
double-barrelled (hyphenated) surnames and attempts to match each part
if the overall name is not found in the surname table. Specifying
`save_rs=TRUE` will save the matched surname table and a lookup vector
that matches each individual to their surname table row. The overall
match rate is reported as part of the
[`summary()`](https://rdrr.io/r/base/summary.html) output.

## References

Elliott, M. N., Fremont, A., Morrison, P. A., Pantoja, P., and Lurie, N.
(2008). A new method for estimating race/ethnicity and associated
disparities where administrative records lack self-reported
race/ethnicity. *Health Services Research*, 43(5p1):1722–1736.

Fiscella, K. and Fremont, A. M. (2006). Use of geocoding and surname
analysis to estimate race and ethnicity. *Health Services Research*,
41(4p1):1482–1500.

Imai, K., Olivella, S., & Rosenman, E. T. (2022). Addressing census data
problems in race imputation via fully Bayesian Improved Surname
Geocoding and name supplements. *Science Advances*, 8(49), eadc9824.

## Examples

``` r
data(pseudo_vf)
bisg(~ nm(last_name), data=pseudo_vf)
#> # A tibble: 5,000 × 6
#>    pr_white pr_black pr_hisp pr_asian pr_aian pr_other
#>       <dbl>    <dbl>   <dbl>    <dbl>   <dbl>    <dbl>
#>  1    0.818  0.0712   0.0331  0.00392 0.0210    0.0528
#>  2    0.354  0.549    0.0319  0.00345 0.00452   0.0566
#>  3    0.912  0.00903  0.0432  0.00775 0.00225   0.0258
#>  4    0.611  0.296    0.0342  0.00418 0.00546   0.0491
#>  5    0.884  0.0241   0.0448  0.00923 0.00298   0.0346
#>  6    0.837  0.0803   0.0336  0.00427 0.00547   0.0397
#>  7    0.482  0.422    0.0320  0.00428 0.00548   0.0545
#>  8    0.981  0.00588  0.0131  0       0         0     
#>  9    0.704  0.197    0.0346  0.00467 0.00699   0.0531
#> 10    0.585  0.340    0.0283  0.00307 0.00408   0.0393
#> # ℹ 4,990 more rows

r_probs = bisg(~ nm(last_name) + zip(zip), data=pseudo_vf)
summary(r_probs)
#> BISG individual race probabilities
#> 
#> Unmatched surnames: 246 (4.92%)
#> Unmatched geographies/covariates: 687 (13.7%)
#> 
#> Implied marginal race distribution:
#> pr_white pr_black  pr_hisp pr_asian  pr_aian pr_other 
#>    0.613    0.268    0.056    0.016    0.008    0.038 
#> 
#> Entropy decrease from marginal distribution:
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> -0.4430  0.1479  0.3258  0.3761  0.6196  1.0451 
head(predict(r_probs))
#> [1] white black white white white white
#> Levels: white black hisp asian aian other

# Using a custom p_rgx
# Requires a Census API key
if (FALSE) { # \dontrun{
d_census = census_race_geo_table(geo = "zcta", year = 2023, survey = "acs5")
# Manually process ZIPs & convert invalid to <none>; 'GEOID' matches d_census
pseudo_vf$GEOID = proc_zip(pseudo_vf$zip)
r_probs_acs = bisg(~ nm(last_name) + GEOID, data=pseudo_vf, p_rgx=d_census)
plot(r_probs$pr_black, r_probs_acs$pr_black)
} # }

data(pseudo_vf)
bisg_me(~ nm(last_name) + zip(zip), data=pseudo_vf)
#> # A tibble: 5,000 × 6
#>    pr_white pr_black pr_hisp pr_asian pr_aian pr_other
#>       <dbl>    <dbl>   <dbl>    <dbl>   <dbl>    <dbl>
#>  1    0.933   0.004   0.006    0.001    0.012   0.0440
#>  2    0.226   0.720   0.009    0.002    0.004   0.0390
#>  3    0.935   0.008   0.011    0.0210   0.001   0.024 
#>  4    0.626   0.295   0.023    0.002    0.004   0.0500
#>  5    0.968   0.002   0.009    0.001    0.003   0.017 
#>  6    0.560   0.271   0.0820   0.011    0.003   0.0730
#>  7    0.154   0.743   0.0360   0.012    0.003   0.0520
#>  8    0.980   0.002   0.0180   0        0       0     
#>  9    0.770   0.177   0.004    0        0.005   0.0440
#> 10    0.875   0.0740  0.01     0.002    0.004   0.0350
#> # ℹ 4,990 more rows
```
