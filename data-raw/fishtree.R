
# Load packages
library(fishtree)

# Download tree
out = fishtree_complete_phylogeny()
fishtree_phylo = out[[1]]

setwd( R'(C:\Users\jtuth\Documents\GitHub\phylosem)' )
usethis::use_data(
  fishtree_phylo
)
