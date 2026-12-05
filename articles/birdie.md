# Estimation of Racial Disparities When Race is Not Observed

This document will walk you through how to use `birdie`. First, load in
the package.

``` r

library(birdie)
library(dplyr)
```

For a concrete example, we’ll use some fake voter file data. Our goal is
to estimate turnout rates by race.

``` r

data(pseudo_vf)

print(pseudo_vf)
#> # A tibble: 5,000 × 4
#>    last_name zip   race  turnout
#>    <fct>     <fct> <fct> <fct>  
#>  1 BEAVER    28748 white yes    
#>  2 WILLIAMS  28144 black no     
#>  3 ROSEN     28270 white yes    
#>  4 SMITH     28677 black yes    
#>  5 FAY       28748 white no     
#>  6 CHURCH    28215 white yes    
#>  7 JOHNSON   28212 black yes    
#>  8 SZCZYGIEL NA    white yes    
#>  9 SUMMERS   28152 black yes    
#> 10 STARLING  28650 white yes    
#> # ℹ 4,990 more rows
```

You’ll notice that we have a `race` column in our data. That will allow
us to check our work once we’re done. For now, we’ll generate the *true*
distribution of turnout given race, along with the marginal distribution
of each variable.

``` r

p_xr = prop.table(table(pseudo_vf$turnout, pseudo_vf$race), margin=2)
p_x = prop.table(table(pseudo_vf$turnout))
p_r = prop.table(table(pseudo_vf$race))
```

There are two steps to applying the `birdie` methodology:

1.  Generate a first set of individual race probabilities using Bayesian
    Improved Surname Geocoding
    ([`bisg()`](http://corymccartan.com/birdie/reference/bisg.md)).
2.  For a specific outcome variable of interest, run a Bayesian
    Instrumental Regression for Disparity Estimation
    ([`birdie()`](http://corymccartan.com/birdie/reference/birdie.md))
    model to come up with estimated probabilities conditional on race.

## Generating BISG probabilities

For the first step, you can use any BISG software, including the [`wru`
R package](https://cran.r-project.org/package=wru). However, `birdie`
provides its own
[`bisg()`](http://corymccartan.com/birdie/reference/bisg.md) function to
make this easy and very computationally efficient. To use
[`bisg()`](http://corymccartan.com/birdie/reference/bisg.md), you
provide a formula that labels the predictors used. You use `nm()` to
show which variable contains last names, which must always be provided.
ZIP codes and states can be labeled with
[`zip()`](https://rdrr.io/r/utils/zip.html) and `state()`. Other types
of geographies can be used as well—just read the documentation for
[`bisg()`](http://corymccartan.com/birdie/reference/bisg.md).

``` r

r_probs = bisg(~ nm(last_name) + zip(zip), data=pseudo_vf, p_r=p_r)
print(r_probs)
#> # A tibble: 5,000 × 6
#>    pr_white pr_black  pr_hisp  pr_asian  pr_aian pr_other
#>       <dbl>    <dbl>    <dbl>     <dbl>    <dbl>    <dbl>
#>  1   0.963   0.00953 0.00121  0.0000659 0.0136    0.0122 
#>  2   0.104   0.888   0.000799 0.0000399 0.00118   0.00552
#>  3   0.979   0.00903 0.00190  0.00137   0.000899  0.00738
#>  4   0.441   0.546   0.00182  0.0000674 0.00172   0.00948
#>  5   0.986   0.00306 0.00155  0.000147  0.00183   0.00760
#>  6   0.419   0.555   0.00775  0.000553  0.00335   0.0138 
#>  7   0.0776  0.910   0.00332  0.000473  0.00142   0.00756
#>  8   0.990   0.00822 0.00175  0         0         0      
#>  9   0.602   0.383   0.000779 0.0000580 0.00332   0.0108 
#> 10   0.807   0.179   0.00130  0.0000955 0.00152   0.0106 
#> # ℹ 4,990 more rows
```

Each row `r_probs` matches a row in `pseudo_vf`. **It’s important to
note that here we are assuming that we know the overall racial
distribution of our population** (registered voters). Because of that,
we provide the `p_r=p_r` argument, which gives
[`bisg()`](http://corymccartan.com/birdie/reference/bisg.md) the overall
racial distribution. If you don’t know the overall racial distribution
in your context (even a guess is better than nothing), then you could
pass in something like the national distribution of race (which is
conveniently provided by
[`p_r_natl()`](http://corymccartan.com/birdie/reference/p_r_natl.md)).

### Alternative race probabilities

Rather than predicting individual race with the standard BISG
methodology, you may want to use the improved fully Bayesian Surname
Improved Geocoding (fBISG) of [Imai et
al. (2022)](https://doi.org/10.1126/sciadv.adc9824). Compared to
standard BISG, fBISG accounts for some of the measurement error in the
Census counts. This improves the calibration of the probabilities (which
is important for accurate disparity estimation), and also improves
accuracy among minority populations.

To generate fBISG probabilities, `birdie` provides the
[`bisg_me()`](http://corymccartan.com/birdie/reference/bisg.md)
function, which works just like
[`bisg()`](http://corymccartan.com/birdie/reference/bisg.md).

``` r

r_probs_me = bisg_me(~ nm(last_name) + zip(zip), data=pseudo_vf, p_r=p_r, iter=2000)
```

Comparing to the standard BISG probabilities, the
measurement-error-adjusted probabilities are often more calibrated. One
way to see this is to estimate the marginal distribution of race from
the probabilities.

``` r

colMeans(r_probs)
#>    pr_white    pr_black     pr_hisp    pr_asian     pr_aian    pr_other 
#> 0.617554707 0.327739008 0.023923009 0.007827558 0.010966363 0.011989354
colMeans(r_probs_me)
#>  pr_white  pr_black   pr_hisp  pr_asian   pr_aian  pr_other 
#> 0.6815940 0.1994503 0.0483536 0.0210853 0.0115523 0.0379645
# actual 
p_r
#> 
#>  white  black   hisp  asian   aian  other 
#> 0.7178 0.2078 0.0338 0.0114 0.0102 0.0190
```

The fBISG probabilities are much closer to the actual distribution of
race in the data than the standard BISG probabilities are.

### Why aren’t BISG probabilities enough?

At this point, many analyses stop. One can threshold the BISG
probabilities to produce a single racial prediction for every
individual. Or one can use the BISG probabilities inside weighted
averages and weighted regressions.

For example, we could try to estimate turnout rates by race, using the
BISG probabilities as weights:

``` r

est_weighted(r_probs, turnout ~ 1, data=pseudo_vf)
#> Weighted estimator
#> Formula: turnout ~ 1
#>    Data: pseudo_vf
#> Number of obs: 5,000; groups: 1
#> Estimated distribution:
#>     white black  hisp asian  aian other
#> no  0.316 0.334 0.375 0.539 0.488 0.342
#> yes 0.684 0.666 0.625 0.461 0.512 0.658
```

However, as discussed in the methodology paper ([McCartan et
al. 2025](https://doi.org/10.1080/01621459.2025.2526695)), **this
approach is generally biased**. Essentially, it only measures the part
of the association between race and turnout that is mediated through
names and locations. It doesn’t properly account for other ways in which
race could be associated with the outcome. The BIRDiE methodology
addresses this problem by relying on **a different assumption: that
names are independent of outcomes (here, turnout) conditional on
location and race.** For example, among White voters in a particular ZIP
code, this assumption would mean that voters name Smith and those named
Jones are both equally likely to vote.

## Estimating distributions by race

We’re now ready to estimate turnout by race. For this we’ll use the
[`birdie()`](http://corymccartan.com/birdie/reference/birdie.md)
function, and provide it with a formula describing our BIRDiE model,
including our variable of interest `turnout` and our geography variable
`zip`. We provide `family=cat_mixed()` to indicate that we want to fit a
Categorical mixed-effects regression model for turnout. Here, we wrap
`zip` in the
[`proc_zip()`](http://corymccartan.com/birdie/reference/preproc.md)
function, which, among other things, recodes missing ZIP codes as
“Other” so that the model doesn’t encounter any missing data. The first
argument to
[`birdie()`](http://corymccartan.com/birdie/reference/birdie.md) is
`r_probs`, the racial probabilities. `birdie` knows how to handle its
columns of because they came from this package. If you use a different
package, the columns may be named differently. The `prefix` parameter to
[`birdie()`](http://corymccartan.com/birdie/reference/birdie.md) lets
you specify the naming convention for your probabilities.

``` r

fit = birdie(r_probs, turnout ~ (1 | proc_zip(zip)), data=pseudo_vf, family=cat_mixed())
#> Using default prior for Pr(Y | R):
#> → Prior scale on intercepts: 2.0
#> → Prior scale on fixed effects coefficients: 0.2
#> → Prior mean of random effects standard deviation: 0.10
#> ⠙ EM iterations 5 done (2.3/s) | 2.2s
#> 
#> ⠹ EM iterations 9 done (2.1/s) | 4.3s
#> 
#> ⠸ EM iterations 16 done (2.3/s) | 6.9s
#> 
#> ⠼ EM iterations 31 done (3.2/s) | 9.8s
#> 
#> ⠴ EM iterations 42 done (3.3/s) | 12.8s
#> 
#> ⠦ EM iterations 77 done (4.9/s) | 15.8s
#> 
#> ⠦ EM iterations 134 done (7.6/s) | 17.6s
#> 
#> This message is displayed once every 8 hours.
print(fit)
#> Categorical mixed-effects BIRDiE model
#> Formula: turnout ~ (1 | proc_zip(zip))
#>    Data: pseudo_vf
#> Number of obs: 5,000
#> Estimated distribution:
#>     white black  hisp asian  aian other
#> no  0.295 0.357 0.416 0.596 0.611 0.512
#> yes 0.705 0.643 0.584 0.404 0.389 0.488
```

### Types of BIRDiE Models

The BIRDiE model we just fit is a *mixed-effects* model. It estimates a
different relationship between turnout and race in every ZIP, but
partially pools these estimates towards a common global estimate of the
turnout-race relationship. **BIRDiE supports three other general types
of models as well**: the complete-pooling and no-pooling categorical
regression models, and a Normal linear model which can be used for
continuous outcome variables (when the true regression function is
assumed to be additive and linear in the covariates). The
complete-pooling model uses a formula like `turnout ~ 1` and only
estimates a single, global relationship between turnout and race. The
model therefore assumes that turnout has no association with geography,
after controlling for race. The no-pooling model uses a formula like
`turnout ~ proc_zip(zip)`. While this model can be more computationally
efficient to fit than the mixed-effects model, its performance can
suffer on smaller datasets like the one used here. We recommend the
mixed-effects model for general use when the outcome variable is
discrete.

### Extracting population and small-area estimates

The [`birdie()`](http://corymccartan.com/birdie/reference/birdie.md)
function returns an object of class `birdie`, which supports many
additional functions. You can quickly extract the population
turnout-race estimates using
[`coef()`](https://rdrr.io/r/stats/coef.html) or
[`tidy()`](https://generics.r-lib.org/reference/tidy.html). The former
produces a matrix, while the latter returns a tidy data frame that may
be useful in plotting or in downstream analyses.

``` r

tidy(fit)
#> # A tibble: 12 × 3
#>    turnout race  estimate
#>    <chr>   <chr>    <dbl>
#>  1 no      white    0.295
#>  2 yes     white    0.705
#>  3 no      black    0.357
#>  4 yes     black    0.643
#>  5 no      hisp     0.416
#>  6 yes     hisp     0.584
#>  7 no      asian    0.596
#>  8 yes     asian    0.404
#>  9 no      aian     0.611
#> 10 yes     aian     0.389
#> 11 no      other    0.512
#> 12 yes     other    0.488
```

These estimates are quite close to the true distribution of turnout and
race for most racial groups:

``` r

coef(fit)
#>         white     black      hisp     asian      aian     other
#> no  0.2947264 0.3568307 0.4159315 0.5959655 0.6108948 0.5121529
#> yes 0.7052736 0.6431693 0.5840685 0.4040345 0.3891052 0.4878471
p_xr # Actual
#>      
#>           white     black      hisp     asian      aian     other
#>   no  0.3014767 0.3570741 0.4142012 0.4385965 0.6666667 0.5894737
#>   yes 0.6985233 0.6429259 0.5857988 0.5614035 0.3333333 0.4105263
```

The estimates suffer here for the smaller racial groups, which each
comprise roughly 1-2% of the sample

You can also extract estimates by geography (and other covariates, if
they are present in the model formula) by passing `subgroup=TRUE` to
either [`coef()`](https://rdrr.io/r/stats/coef.html) or
[`tidy()`](https://generics.r-lib.org/reference/tidy.html).

``` r

head(tidy(fit, subgroup=TRUE))
#> # A tibble: 6 × 4
#>   zip   turnout race  estimate
#>   <fct> <chr>   <chr>    <dbl>
#> 1 28748 no      white  0.256  
#> 2 28748 yes     white  0.744  
#> 3 28748 no      black  0.997  
#> 4 28748 yes     black  0.00293
#> 5 28748 no      hisp   0.00819
#> 6 28748 yes     hisp   0.992
```

### Generating improved individual BISG probabilities

In addition to producing estimates for the whole sample and specific
subgroups, BIRDiE yields improved individual race probabilities. The
“input” BISG probabilities are for race given surname and location. The
“output” probabilities from BIRDiE are for race given surname, location,
and also turnout. When the outcome variable is strongly associated with
race, these BIRDiE-improved probabilities can be significantly more
accurate than the standard BISG probabilities.

Accessing these improved probabilities is simple with the
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) function.

``` r

head(fitted(fit))
#> # A tibble: 6 × 6
#>    pr_white  pr_black   pr_hisp   pr_asian  pr_aian pr_other
#>       <dbl>     <dbl>     <dbl>      <dbl>    <dbl>    <dbl>
#> 1 0.965     0.0000376 0.00161   0.0000456  0.0178   0.0158  
#> 2 0.0000328 0.999     0.0000373 0.0000237  0.000558 0.000158
#> 3 0.979     0.0209    0.0000394 0.00000285 0.000206 0.000108
#> 4 0.457     0.542     0.0000128 0.00000514 0.00107  0.000208
#> 5 0.986     0.0119    0.0000495 0.000279   0.000177 0.00115 
#> 6 0.463     0.509     0.00855   0.000597   0.00366  0.0152

plot(r_probs$pr_white, fitted(fit)$pr_white, cex=0.1)
```

![](birdie_files/figure-html/unnamed-chunk-12-1.png)

### Multiple Imputation from a BIRDiE Model

By simulating from the improved BISG probabilities, multiple imputations
of the missing race assignments can be generated. Each imputation can be
fed through a downstream analysis, and the results combined by mixing
posterior draws or via Rubin’s rules.

For example, suppose we want to estimate the overall turnout rate for
Black and Hispanic voters combined. One way to do that would be as
follows.

``` r

race_lbl = levels(pseudo_vf$race)
calc_bh_turn = function(race_imp) {
    is_bh = race_lbl[race_imp] %in% c("black", "hisp")
    mean((pseudo_vf$turnout == "yes")[is_bh])
}

est_birdie = simulate(fit, 200) |> # 200 imputations stored as an integer matrix
    apply(2, calc_bh_turn) # calculate turnout for each imputation
hist(est_birdie)
```

![](birdie_files/figure-html/unnamed-chunk-13-1.png)

We can compare the results with doing the same imputation procedure from
the raw BISG probabilities. The BIRDiE imputations are much closer to
the true value.

``` r

est_bisg = simulate(r_probs, 200) |> # simulate() works on BISG objects too
    apply(2, calc_bh_turn) 

tibble(
    actual = with(pseudo_vf, mean((turnout == "yes")[race %in% c("black", "hisp")])),
    est_birdie = mean(est_birdie),
    est_bisg = mean(est_bisg),
)
#> # A tibble: 1 × 3
#>   actual est_birdie est_bisg
#>    <dbl>      <dbl>    <dbl>
#> 1  0.635      0.639    0.663
```

### Generating standard errors

One drawback of the computationally efficient EM algorithm that
[`birdie()`](http://corymccartan.com/birdie/reference/birdie.md) uses
for model fitting is the lack of uncertainty quantification. There are
two approaches to generating standard errors for BIRDiE models,
bootstrapping and Gibbs sampling, which are discussed below. However,
for most datasets, **non-sampling error in Census data and violations of
model assumptions will cause much more bias than sampling variance**.

Gibbs sampling is preferred as it produces posterior draws from the full
Bayesian model, but is not available for the mixed-effects model.
Calling [`simulate()`](https://rdrr.io/r/stats/simulate.html) to
generate multiple imputations after Gibbs sampling will produce
imputations that account for uncertainty in the model parameters, not
just the missing data. To use the Gibbs sampler for inference, provide
`algorithm="gibbs"` to
[`birdie()`](http://corymccartan.com/birdie/reference/birdie.md). The
`iter` parameter controls the number of bootstrap replicates. Posterior
variance estimates are accessible with `$se` or using the
[`vcov()`](https://rdrr.io/r/stats/vcov.html) generic, and will be
plotted with [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
The multiple imputation approach discussed above can also be used to
understand uncertainty in other quantities of interest.

To bootstrap, simply set `algorithm="em_boot"` in
[`birdie()`](http://corymccartan.com/birdie/reference/birdie.md).
Bootstrapping is also not yet available for the mixed-effects model. The
`iter` parameter controls the number of bootstrap replicates. The
standard errors are accessible with `$se` or using the
[`vcov()`](https://rdrr.io/r/stats/vcov.html) generic, and will be
plotted with [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

``` r

fit_boot = birdie(r_probs, turnout ~ 1, data=pseudo_vf, algorithm="em_boot", iter=200)
#> Using weakly informative empirical Bayes prior for Pr(Y | R)
#> This message is displayed once every 8 hours.

fit_boot$se
#>           white       black       hisp      asian       aian       other
#> no  0.007893933 0.009353492 0.03448029 0.06079219 0.04511569 0.009209401
#> yes 0.007893933 0.009353492 0.03448029 0.06079219 0.04511569 0.009209401
```
