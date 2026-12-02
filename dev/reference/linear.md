# Linear model experiments

Provide observed stock biomass and recruitment time-series data, as well
as unfished spawning potential ratio and adult natural mortality rate,
to allow estimating recruitment density dependence.

## Usage

``` r
linear(taxon, data, formula, sigma_name = "shared")
```

## Arguments

- taxon:

  character string with taxonomy label matching tree

- data:

  data frame of data for fitting linear models, where any column that
  matches `data` provided to `phylosem` then uses phylogenetic variation
  in that estimated slope parameter

- formula:

  tilde-notation formula

- sigma_name:

  a name for the SD of residual variance, where a single `sigma_name`
  across `linear` calls makes them share a value
