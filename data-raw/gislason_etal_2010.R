
setwd( R'(C:\Users\jtuth\Documents\GitHub\phylosem)' )
library(rfishbase)
library(ape)
library(rgbif)

data = read.csv( file.path("data-raw","faf_350_sm_s1r.csv") )
colnames(data) = ifelse( colnames(data) == "L.", "Linf", colnames(data) )

# Update and fix taxonomy
check = name_backbone_checklist( unique(data$Species) )
data$canonicalName = check$canonicalName[match(data$Species, unique(data$Species))]
data$validName = validate_names(data$canonicalName)
sum( is.na(data$validName) ) # Should be zero

#
fishtable <- as.data.frame(load_taxa())
data = cbind(
  data,
  Class = factor( fishtable$Class[match(data$validName,fishtable$Species)] ),
  Order = factor( fishtable$Order[match(data$validName,fishtable$Species)] ),
  Family = factor( fishtable$Family[match(data$validName,fishtable$Species)] ),
  Genus = factor( fishtable$Genus[match(data$validName,fishtable$Species)] )
)
data$validName = factor(data$validName)
data = na.omit(data) # Drops one

#
tree = as.phylo(
  ~ Class / Order / Family / Genus / validName,
  data = unique(data[,c("Class","Order","Family","Genus","validName")]),
  collapse = FALSE
)
tree$edge.length = rep(1,nrow(tree$edge))
tree = root( tree, node = Ntip(tree)+1 )

#
#write.tree( tree, file = "taxonomy_tree.tre" )
#write.csv( gislason, file = "gislason.csv", row.names = FALSE )
gislason_2010 = list(
  data = data,
  tree = tree
)
usethis::use_data(gislason_2010)
