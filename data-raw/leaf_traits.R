
library(ape)
setwd( R'(C:\Users\jtuth\Documents\GitHub\phylosem)' )

GLOPNET_species_data = read.csv( file.path("data-raw", "GLOPNET_species_data.csv") )
time_tree <- read.tree( file.path("data-raw", "time_tree.tre") )

leaf_traits = list(
  time_tree = tree,
  GLOPNET_species_data = GLOPNET_species_data
)
usethis::use_data( leaf_traits )
