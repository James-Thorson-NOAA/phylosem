
library(phylosem)
library(ape)

Data_scaled = read.csv("C:/Users/jtuth/Desktop/Work/AFSC/2022-09 -- Leaf traits/GLOPNET_species_data.csv")
tree <- read.tree(file = "C:/Users/jtuth/Desktop/Work/AFSC/2022-09 -- Leaf traits/time_tree.tre")
leaf_traits = list(

)

#rownames(Data_scaled) = Data_scaled$species

species_to_keep = intersect( Data_scaled$species, tree$tip.label )
tree = keep.tip( tree, species_to_keep )
Data_scaled = Data_scaled[ match(species_to_keep,Data_scaled$species), ]

# phylosem
model_1 = "
  Nmass -> Amass, Nmass->Amass
  Amass -> LL, Amass->LL
  LMA -> Amass, LMA->Amass
  LMA -> LL, LMA->LL

  Nmass <->  LMA, Nmass<->LMA
  Amass <->  Amass, Amass<->Amass
  Nmass <->  Nmass, Nmass<->Nmass
  LMA <->  LMA, LMA<->LMA
  LL <->  LL, LL<->LL
  #Nmass <->  Nmass, V2
  #LMA <->  LMA, V2
"

model_2 = "
  Nmass -> Amass, b21
  LMA -> Nmass, b32
  LMA -> Amass, b31
  LMA -> LL, b34

  Amass <->  Amass, V1
  Nmass <->  Nmass, V2
  LMA <->  LMA, V3
  LL <->  LL, V4
  #LMA <->  LMA, V2
"

model_3 = "
  LV -> Amass, b01
  LV -> Nmass, b02
  LV -> LMA, b03
  LV -> LL, b04
  Amass -> LL, b14

  LV <-> LV, NA, 1
  Amass <->  Amass, V1
  Nmass <->  Nmass, V2
  LMA <->  LMA, V3
  LL <->  LL, V4
  #LMA <->  LMA, V2
"

P1 = phylosem(
  data = Data_scaled[,c("Amass","Nmass","LMA","LL")],
  sem = model_1,
  tree = tree,
  control = phylosem_control(
    getsd = FALSE
  )
)

P2 = phylosem(
  data = Data_scaled[,c("Amass","Nmass","LMA","LL")],
  sem = model_2,
  tree = tree,
  control = phylosem_control(
    getsd = FALSE
  )
)

P3 = phylosem(
  data = cbind( "LV"=NA_real_, Data_scaled[,c("Amass","Nmass","LMA","LL")]) ,
  sem = model_3,
  estimate_xbar = c("Amass","Nmass","LMA","LL"),
  tree = tree,
  control = phylosem_control(
    getsd = FALSE
  )
)

expect_equal(
  as.numeric(c(P1$opt$obj, P2$opt$obj, P3$opt$obj)),
  c( -939.6362, -888.8027, -944.8361 ),
  tol = 1e-2
)


