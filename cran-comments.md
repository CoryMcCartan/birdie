## Test environments
* local R installation R 4.6.0
* macOS (on GitHub Actions), (release)
* Windows Server (on GitHub Actions), (release)
* ubuntu-latest (on GitHub Actions), (devel)
* ubuntu-latest (on GitHub Actions), (release)
* ubuntu-latest (on GitHub Actions), (old release)

## R CMD check results

0 errors | 0 warnings | 0 notes

* This submission fixes installation errors on CRAN due to a missing <ctime>
  import in a bundled Stan header.

* GNU make is a SystemRequirement in order to compile Stan models.

* Three examples are \dontrun{} in census_race_geo_table() since they require an 
  API key. The API key requirement is now documented in the examples, not just
  in the function documentation. This function is tested locally in
  tests/testthat/test-census.R.
  
* Examples are \donttest{} in birdie() since they generally take more than 5
  seconds to run. 
