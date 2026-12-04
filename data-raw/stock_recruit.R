
library(ape)
library(rfishbase)
library(readxl)

setwd( R'(C:\Users\jtuth\Documents\GitHub\phylosem)')

# Read in stock-recruit data
sr_data = as.data.frame(read_excel( file.path("data-raw","allstandard_lh_merge_v5.xlsx"), sheet = "allstandard" ))
stock_data = as.data.frame(read_excel( file.path("data-raw","allstandard_lh_merge_v5.xlsx"), sheet = "Life_history" ))

# Associate stocklong with scientific name
sr_stock = match( sr_data$SPECIES, stock_data$SPECIES )
sr_data = data.frame(
  scientific_name = stock_data[sr_stock,'SCI_NAME'],
  common_name = stock_data[sr_stock,'SPECIES'],
  stocklong = sr_data[,"STOCKID"],
  R = sr_data[,"RSTAND"],
  SSB = sr_data[,"SSBSTAND"],
  SPRF0 = sr_data[,"SPRF0"],
  M = as.numeric(sr_data[,"NATMORT"]),
  AgeRec = sr_data[,"AGEREC"],
  Amat = stock_data[sr_stock,'tm_age_at_maturity']
)

# Put in missing M values
sr_data$M = ifelse( sr_data$common_name %in%c("Sockeye.salmon","Chum.salmon","Chinook.salmon"), -log(0.5), sr_data$M )

# Reduce to stocks with >= 20 years of stock and recruit data
include_stock = names(which(tapply(sr_data[,'R']/sr_data[,'SSB'], FUN=function(Vec){sum(!is.na(Vec))}, INDEX=sr_data[,'stocklong'])>=20))
sr_data = sr_data[ which(sr_data[,'stocklong'] %in% include_stock),]

# Reduce to stocks with sufficient life history information
include_row = which( !is.na(sr_data[,'AgeRec']) & !is.na(sr_data[,'Amat']) )   # !is.na(sr_data[,'ORDER']) &
sr_data = sr_data[include_row,]

# Kicking out Chinook.salmon because it has only 4 spawning biomass levels observed and is highly imprecise when estimating bparam (density dependence)
species_to_exclude = c("Pink.salmon","Chinook.salmon")
sr_data = sr_data[ which( !sapply(sr_data[,'common_name'], FUN=function(Char){ Char %in% species_to_exclude })), ]

# Stock to exclude, based on having SE(b_param_stock) greater than SD_b_stock
stocks_to_exclude = c( "CRAPPIEOKA", "CRAPPIEROSS" )
sr_data = sr_data[ !(sr_data[,'stocklong'] %in% stocks_to_exclude), ]

# Fix one scientific name
sr_data$scientific_name = ifelse( sr_data$scientific_name == "Sebastes fasciatus and mentella", "Sebastes fasciatus", sr_data$scientific_name )

# Get values per stock
spp = unique(sr_data$scientific_name)
syn = validate_names(spp)
sr_data$scientific_name = syn[match( sr_data$scientific_name, unique(sr_data$scientific_name) )]

# Make tree for rfishbase taxonomy
fishtable <- as.data.frame(load_taxa())
colnames(fishtable) <- tolower(colnames(fishtable))
for( ci in c(2,3,5,6,7) ){
  fishtable[,ci] = ifelse(
    !is.na(as.numeric(fishtable[,ci])),
    NA,
    fishtable[,ci]
  )
}
fishtable = na.omit(fishtable[,c("species","genus","family","class","order")])
for( ci in 1:5 ) fishtable[,ci] = factor(fishtable[,ci])
tree = ape::as.phylo( ~class/order/family/genus/species, data=fishtable, collapse=FALSE)
tree$edge.length = rep(1,nrow(tree$edge))
tree = collapse.singles(tree)
tree = root(tree, node=ape::Ntip(tree)+1 )
taxonomic_tree = keep.tip( tree, tip = sr_data$scientific_name )

#
stock_recruit = list(
  taxonomic_tree = taxonomic_tree,
  sr_data = sr_data
)
usethis::use_data( stock_recruit )