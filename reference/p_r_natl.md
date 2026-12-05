# National Racial Demographics

Returns the proportion of the U.S. population in six racial groups in a
given year. Group definitions necessarily follow those used by the
Census Bureau in its surname tables:

- `white`: Non-Hispanic White alone

- `black`: Non-Hispanic Black alone

- `hisp`: Hispanic, any race

- `asian`: Non-Hispanic Asian, Native Hawaiian, or Pacific Islander
  alone

- `aian`: Non-Hispanic American Indian/Alaska Native

- `other`: Non-Hispanic, two or more races, or other race

## Usage

``` r
p_r_natl(year = 2024, vap = FALSE)
```

## Arguments

- year:

  The year to return demographics for.

- vap:

  If `TRUE`, return statistics for the voting-age population (18+)
  rather than the full U.S. population. Voting-age statistics are
  available from 2009 onward.

## Value

A named numeric vector of length 6.

## Details

Except for 2010, values come from the one-year American Community Survey
(ACS). The 2010 value comes from the decennial census. Because the
standard 2020 ACS one-year estimates were not released, the 2020 value
is interpolated from 2019 and 2021. Voting-age values come from ACS
Selected Population Profiles. To maintain a consistent ACS series, the
2010 and 2020 voting-age values are interpolated from the adjacent
years.

## Examples

``` r
p_r_natl(year=2010)
#>       white       black        hisp       asian        aian       other 
#> 0.637474968 0.122061191 0.163492546 0.048411064 0.007278155 0.021282076 
```
