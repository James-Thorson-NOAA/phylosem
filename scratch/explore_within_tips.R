
#devtools::install_local( R'(C:\Users\jtuth\Documents\GitHub\phylosem)' )
#devtools::install_github( "james-thorson-NOAA/phylosem@dev" )
library(phylosem)

# Load data
data( gislason_2010 )
tree = gislason_2010$tree
experiments = gislason_2010$data
experiments$ones = 1

# Format for phylosem
within_tips = vector("list", length = length(unique(experiments$validName)))
names(within_tips) = unique(experiments$validName)
for( i in seq_along(within_tips) ){
  within_tips[[i]] = linear(
    taxon = names(within_tips)[i],
    data = subset( experiments, validName == names(within_tips)[i] ),
    formula = log(M) ~ 0 + ones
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

# Original way
fit0 = phylosem(
  data = data.frame("logM" = log(experiments$M)),
  data_labels = as.character(experiments$validName),
  sem = "",
  tree = tree,
  family = list("logM" = gaussian()),
  control = phylosem_control(
    run_model = FALSE
  )
)
tmb_inputs = fit0$tmb_inputs
  #tmb_inputs$random = NULL
fit0 = phylosem(
  data = data.frame("logM" = log(experiments$M)),
  data_labels = as.character(experiments$validName),
  sem = "",
  tree = tree,
  family = list("logM" = gaussian()),
  control = phylosem_control(
    run_model = FALSE,
    tmb_inputs = tmb_inputs
  )
)

# New way
fit1 = phylosem(
  data = data.frame( "ones" = rep(NA_real_,nrow(experiments)) ),
  data_labels = as.character(experiments$validName),
  sem = sem,
  tree = tree,
  within_tips = within_tips,
  control = phylosem_control(
    run_model = FALSE
  )
)
tmb_inputs = fit1$tmb_inputs
  tmb_inputs$parameters_list$x_vj = fit0$tmb_inputs$parameters_list$x_vj
  #tmb_inputs$random = NULL
fit1 = phylosem(
  data = data.frame( "ones" = rep(NA_real_,nrow(experiments)) ),
  data_labels = as.character(experiments$validName),
  sem = sem,
  tree = tree,
  within_tips = within_tips,
  control = phylosem_control(
    run_model = FALSE,
    tmb_inputs = tmb_inputs
  )
)

