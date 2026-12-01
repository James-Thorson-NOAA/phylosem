
#' @title Organize stock-recruit time series
#'
#' @description Provide observed stock biomass and recruitment time-series data,
#'   as well as unfished spawning potential ratio and adult natural mortality rate,
#'   to allow estimating recruitment density dependence.
#'
#' @param taxon character string with taxonomy label matching tree
#' @param data data frame of data for fitting the stock-recruit curve including
#' @param R_column character matching a column of \code{data}, providing
#'   recruitment values
#' @param S_column character matching a column of \code{data}, providing
#'   spawning output values
#' @param SPRF0_column character matching a column of \code{data}, providing
#'   spawners per recruit without fishing with units matching \code{recruits}
#'   and \code{spawners} (typically constant for all rows)
#' @param M_column character matching a column of \code{data}, providing
#'   annual adult natural mortality rate (typically constant for all rows)
#' @param form whether phi represents maximum lifetime or maximum annual
#'   excess replacement
#' @param SD_logb the SD for a normally distributed penalty on curvature parameter
#'   for the Beverton-Holt function (NA ignores such a penalty)
#'
#' @export
beverton_holt =
function( taxon,
          data,
          R_column = "R",
          S_column = "S",
          SPRF0_column = "SPRF0",
          M_column = "M",
          #variation_in_compensation = FALSE,
          form = c("MLER", "MAER"),
          SD_logb = NA ){
  # @param variation_in_compensation whether phi varies among populations within tips

  form = match.arg(form)
  assertCharacter( taxon, len = 1 )
  assertDataFrame( data )
  assertNumeric( data[,R_column], finite = TRUE )
  assertNumeric( data[,S_column], finite = TRUE )
  assertNumeric( data[,SPRF0_column], finite = TRUE )
  assertNumeric( data[,M_column], finite = TRUE )

  bh_data = data.frame(
    taxon = taxon,
    R = data[,R_column],
    S = data[,S_column],
    SPRF0 = data[,SPRF0_column],
    M = data[,M_column]
  )

  out = list(
    type = "BH",
    data = bh_data,
    #variation_in_compensation = variation_in_compensation,
    form = form,
    SD_logb = SD_logb
  )
  class(out) = "phylosem_within_tips"
  return(out)
}

# @title Linear model experiments
#
#
# @param taxon character string with taxonomy label matching tree
# @param data data frame of data for fitting the stock-recruit curve including
# @param R_column character matching a column of \code{data}, providing
#   recruitment values
# @param S_column character matching a column of \code{data}, providing
#   spawning output values
# @param SPRF0_column character matching a column of \code{data}, providing
#   spawners per recruit without fishing with units matching \code{recruits}
#   and \code{spawners} (typically constant for all rows)
# @param M_column character matching a column of \code{data}, providing
#   annual adult natural mortality rate (typically constant for all rows)
# @param form whether phi represents maximum lifetime or maximum annual
#   excess replacement
# @param SD_logb the SD for a normally distributed penalty on curvature parameter
#   for the Beverton-Holt function (NA ignores such a penalty)
#
# @export
#linear =
#function( taxon,
#          data,
#          formula ){
#  # @param variation_in_compensation whether phi varies among populations within tips
#
#  assertCharacter( taxon, len = 1 )
#  assertDataFrame( data )
#  assertClass( formula, classes = "formula" )
#
#  #
#  model.matrix( formula, data = data )
#
#  out = list(
#    type = "BH",
#    data = bh_data,
#    #variation_in_compensation = variation_in_compensation,
#    form = form,
#    SD_logb = SD_logb
#  )
#  class(out) = "phylosem_within_tips"
#  return(out)
#}
