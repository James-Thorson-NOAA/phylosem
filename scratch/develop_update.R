
library(phylosem)
library(checkmate)
library(testthat)

################
# NEW FUNCTION
################

update.phylosem <-
function( object,
          taxon,
          newdata,
          tol = sqrt(.Machine$double.eps) ){

  # Drop rows with no data
  newdata = newdata[ rowSums(!is.na(newdata))>0, , drop = FALSE ]
  if( !all(object$tmb_inputs$data$familycode_j %in% c(0,1)) ){
    stop("update only designed for family = fixed() or gaussian()")
  }

  # Check for input errors
  assert_data_frame(newdata)
  assert_names( names(newdata), identical.to = names(data) )
  assertSubset( taxon, choices = c(tree$tip.label,tree$node.label) )

  #
  pred = predict( object = object, taxon = taxon )
  # Prior mean given model
  mu_j = pred$est[,taxon]
  # Prior variance given model
  V_jj = pred$cov[,,taxon]
  I_jj = diag(length(mu_j))
  # Measurement variance given model
  S_jj = tol * I_jj
  #sigmastart_j = object$tmb_inputs$data$sigmastart_j + 1
  #sigmastart_j = sigmastart_j[ object$tmb_inputs$data$familycode_j == 1 ]
  which_rows = which( object$tmb_inputs$data$familycode_j == 1 )
  S_jj[cbind(which_rows,which_rows)] = exp(2 * object$parhat$lnsigma_z)

  #
  Qpost = solve(V_jj)
  mupost = Qpost %*% mu_j
  for(zi in seq_along(Pz)){
    y_j = as.numeric(newdata[zi,])
    include_j = which(!is.na(y_j))
    Pz = I_jj[include_j,,drop=FALSE]
    Qz = t(Pz) %*% solve(Pz %*% S_jj %*% t(Pz)) %*% Pz
    Qpost = Qpost + Qz
    mupost = mupost + Qz %*% ifelse( is.na(y_j), 0, y_j )
  }
  mupost = solve(Qpost) %*% mupost

  # Back correct for tolerance
  Vpost = solve(Qpost)
  Vpost = ifelse( Vpost < tol, 0, Vpost )

  out = list(
    est = mupost[,1],
    cov = Vpost
  )
  return(out)
}

##################
# Simulate data
##################

# Simulate a tree and traits
set.seed(123)
tree = ape::rtree(100)
tree$tip.label = paste0("tip_", seq_len(100))
x1 = ape::rTraitCont(tree, sigma = 1)
x2 = 0.5 * x1 + ape::rTraitCont(tree, sigma = 1)

##################
# Case 1:  Complete data
##################

obs = true = cbind(
  y1 = c(x1,x1) + 0.5*rnorm(2*100),
  y2 = c(x2,x2) + 0.5*rnorm(2*100)
)
obs[ (rownames(obs) %in% "tip_1"), ] = NA

model = "
  y1 -> y2, beta
"
psem = phylosem(
  sem = model,
  data = as.data.frame(obs),
  data_labels = rownames(obs),
  tree = tree,
  family = list( y1 = gaussian(), y2 = gaussian() ),
  control = phylosem_control(
    getJointPrecision = TRUE
  )
)

psem_full = phylosem(
  sem = model,
  data = as.data.frame(true),
  data_labels = rownames(true),
  tree = tree,
  family = list( y1 = gaussian(), y2 = gaussian() ),
  control = phylosem_control(
    getJointPrecision = TRUE
  )
)

pred0 = predict(psem_full, taxon = "tip_1")
pred1 = predict(psem, taxon = "tip_1")
pred2 = update.phylosem(
  psem,
  taxon = "tip_1",
  newdata = as.data.frame(true[ (rownames(obs) %in% "tip_1"), ])
)

expect_equal(
  as.numeric(pred0$est),
  as.numeric(pred2$est),
  tol = 1e-2
)
expect_equal(
  as.numeric(pred0$cov),
  as.numeric(pred2$cov),
  tol = 1e-2
)

##################
# Case 2:  x1 known without error
##################

obs = true = cbind(
  y1 = x1,
  y2 = x2 + 0.5*rnorm(100)
)
obs[ (rownames(obs) %in% "tip_1"), ] = NA

model = "
  y1 -> y2, beta
"
psem = phylosem(
  sem = model,
  data = as.data.frame(obs),
  data_labels = rownames(obs),
  tree = tree,
  family = list( y1 = fixed(), y2 = gaussian() ),
  control = phylosem_control(
    getJointPrecision = TRUE
  )
)

psem_full = phylosem(
  sem = model,
  data = as.data.frame(true),
  data_labels = rownames(true),
  tree = tree,
  family = list( y1 = fixed(), y2 = gaussian() ),
  control = phylosem_control(
    getJointPrecision = TRUE
  )
)

pred0 = predict(psem_full, taxon = "tip_1")
pred1 = predict(psem, taxon = "tip_1")
pred2 = update.phylosem(
  psem,
  taxon = "tip_1",
  newdata = as.data.frame(true[ (rownames(obs) %in% "tip_1"),,drop=FALSE ])
)

expect_equal(
  as.numeric(pred0$est),
  as.numeric(pred2$est),
  tol = 1e-2
)
expect_equal(
  as.numeric(pred0$cov),
  as.numeric(pred2$cov),
  tol = 1e-2
)
