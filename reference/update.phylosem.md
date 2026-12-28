# update predictions given new data

Given new data for a single taxon, update the predicted traits using the
predictive distribution and estimated measurement errors. Note that this
feature is only implemented for
[`gaussian()`](https://rdrr.io/r/stats/family.html) or
[`family()`](https://rdrr.io/r/stats/family.html)

## Usage

``` r
# S3 method for class 'phylosem'
update(object, taxon, newdata, tol = sqrt(.Machine$double.eps), ...)
```

## Arguments

- object:

  output from
  [phylosem](https://james-thorson-noaa.github.io/phylosem/reference/phylosem.md)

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

## Examples

``` r
# Simulate data
set.seed(123)
tree = ape::rtree(100)
tree$tip.label = paste0("tip_", seq_len(100))
x1 = ape::rTraitCont(tree, sigma = 1)
x2 = 0.5 * x1 + ape::rTraitCont(tree, sigma = 1)

# Data removing tip_1
obs = true = cbind(
  y1 = c(x1,x1) + 0.5*rnorm(2*100),
  y2 = c(x2,x2) + 0.5*rnorm(2*100)
)
obs[ (rownames(obs) %in% "tip_1"), ] = NA

# model with correlation
model = "
  y1 -> y2, beta
"

# Fit with partial data
psem = phylosem(
  sem = model,
  data = as.data.frame(obs),
  data_labels = rownames(obs),
  tree = tree,
  family = list( y1 = gaussian(), y2 = gaussian() ),
  control = phylosem_control(
    getJointPrecision = TRUE
  )
)
#> NOTE: it is generally simpler to use specifyEquations() or cfa()
#>       see ?specifyEquations
#> List of estimated fixed and random effects:
#>   Coefficient_name Number_of_coefficients   Type
#> 1           beta_z                      3  Fixed
#> 2        lnsigma_z                      2  Fixed
#> 3             x_vj                    396 Random
#> 4           xbar_j                      2 Random
#> Running nlminb_loop #1
#> Running newton_loop #1
#> Running sdreport

# Fit with full data for comparison
psem_full = phylosem(
  sem = model,
  data = as.data.frame(true),
  data_labels = rownames(true),
  tree = tree,
  family = list( y1 = gaussian(), y2 = gaussian() ),
  control = phylosem_control(
    getJointPrecision = TRUE
  )
)
#> NOTE: it is generally simpler to use specifyEquations() or cfa()
#>       see ?specifyEquations
#> List of estimated fixed and random effects:
#>   Coefficient_name Number_of_coefficients   Type
#> 1           beta_z                      3  Fixed
#> 2        lnsigma_z                      2  Fixed
#> 3             x_vj                    396 Random
#> 4           xbar_j                      2 Random
#> Running nlminb_loop #1
#> Running newton_loop #1
#> Running sdreport

pred0 = predict(psem_full, taxon = "tip_1")
pred1 = predict(psem, taxon = "tip_1")

# Update partial fit with excluded data
pred2 = update(
  psem,
  taxon = "tip_1",
  newdata = as.data.frame(true[ (rownames(obs) %in% "tip_1"), ])
)

# Updated fit should be good approximation for full fit using those data
cbind( full = pred0$est[,1], partial = pred1$est[,1], updated = pred2$est )
#>         full    partial   updated
#> y1 0.8262571 -0.5201071 0.8241167
#> y2 1.3775919  1.0045273 1.3780971
```
