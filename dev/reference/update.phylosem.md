# update predictions given new data

Given new data for a single taxon, update the predicted traits using the
predictive distribution and estimated measurement errors. Note that this
feature is only implemented for gaussian() or fixed()

## Usage

``` r
# S3 method for class 'phylosem'
update(object, taxon, newdata, tol = sqrt(.Machine$double.eps), ...)
```

## Arguments

- object:

  output from
  [phylosem](https://james-thorson-noaa.github.io/phylosem/dev/reference/phylosem.md)

- taxon:

  taxon name (matched against tree) to predict traits

- newdata:

  data frame of new data with same columns as original `data`

- tol:

  tolerance used internally for calculations involving
  `family = fixed()`. Any small value should give essentially identical
  results

- ...:

  Not used
