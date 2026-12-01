# Organize stock-recruit time series

Provide observed stock biomass and recruitment time-series data, as well
as unfished spawning potential ratio and adult natural mortality rate,
to allow estimating recruitment density dependence.

## Usage

``` r
beverton_holt(
  taxon,
  data,
  R_column = "R",
  S_column = "S",
  SPRF0_column = "SPRF0",
  M_column = "M",
  form = c("MLER", "MAER"),
  SD_logb = NA
)
```

## Arguments

- taxon:

  character string with taxonomy label matching tree

- data:

  data frame of data for fitting the stock-recruit curve including

- R_column:

  character matching a column of `data`, providing recruitment values

- S_column:

  character matching a column of `data`, providing spawning output
  values

- SPRF0_column:

  character matching a column of `data`, providing spawners per recruit
  without fishing with units matching `recruits` and `spawners`
  (typically constant for all rows)

- M_column:

  character matching a column of `data`, providing annual adult natural
  mortality rate (typically constant for all rows)

- form:

  whether phi represents maximum lifetime or maximum annual excess
  replacement

- SD_logb:

  the SD for a normally distributed penalty on curvature parameter for
  the Beverton-Holt function (NA ignores such a penalty)
