
#devtools::install_local( R'(C:\Users\jtuth\Documents\GitHub\phylosem)' )
#devtools::install_github( "james-thorson-NOAA/phylosem@dev" )
library(phylosem)

# Load data
data( gislason_2010 )
tree = gislason_2010$tree
experiments = gislason_2010$data
experiments$A = 0.65 * experiments$L. * experiments$K
experiments$LoverLinf = experiments$L / experiments$L.

# Published regression
summary(lm(log(M) ~ 1 + log(L) + log(Linf) + log(K), data = experiments))

################
# Intercept as random
################

experiments$logLdev = log(experiments$L) - mean(log(experiments$L))
experiments$ones = 1

# Format for phylosem
within_tips = vector("list", length = length(unique(experiments$validName)))
names(within_tips) = unique(experiments$validName)
for( i in seq_along(within_tips) ){
  within_tips[[i]] = linear(
    taxon = names(within_tips)[i],
    data = subset( experiments, validName == names(within_tips)[i] ),
    formula = log(M) ~ 0 + ones + log(L)
  )
}

# User interface
data = data.frame(
  "ones" = rep(NA_real_, length(tree$tip.label)),
  check.names = FALSE
)
sem = "
  ones <-> ones, sd_residual
"

fit = phylosem(
  data = data,
  data_labels = tree$tip.label,
  sem = sem,
  tree = tree,
  within_tips = within_tips,
)

################
# Try with glmmTMB
################

library(glmmTMB)

#
phylo_varcov <- ape::vcv(tree)
experiments$validName = factor( experiments$validName, levels = rownames(phylo_varcov) )
experiments$dummy = factor( 1 )

# Try random intercept by species
lmm = glmmTMB( log(M) ~ log(L) + ( 1 | validName ), data = experiments, REML = TRUE )

################
# Try with phyr
################

library(phyr)
mod <- pglmm(
  log(M) ~ logLdev + (1 | validName),
  data = experiments,
  cov_ranef = list(validName = tree)
)

################
# Alternative form
################

# Format for phylosem
within_tips = vector("list", length = length(unique(experiments$validName)))
names(within_tips) = unique(experiments$validName)
for( i in seq_along(within_tips) ){
  within_tips[[i]] = linear(
    taxon = names(within_tips)[i],
    data = subset( experiments, validName == names(within_tips)[i] ),
    formula = log(M) ~ 0 + ones + log(L)
  )
}

# User interface
data = data.frame(
  "ones" = rep(NA_real_, nrow(experiments) ),
  "logLinf" = log(experiments$Linf),
  "logK" = log(experiments$K),
  check.names = FALSE
)
sem = "
  logK -> ones, logK_to_logM
  logLinf -> ones, logLinf_to_logM
"

fit = phylosem(
  data = data,
  data_labels = as.character(experiments$validName),
  family = list( "ones" = fixed(), logLinf = gaussian(), logK = gaussian() ),
  sem = sem,
  tree = tree,
  within_tips = within_tips,
)
