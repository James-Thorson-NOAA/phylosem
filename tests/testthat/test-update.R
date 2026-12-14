
context("Testing update.phylosem() ")

# Simulate a tree and traits
set.seed(123)
tree = ape::rtree(100)
tree$tip.label = paste0("tip_", seq_len(100))
x1 = ape::rTraitCont(tree, sigma = 1)
x2 = 0.5 * x1 + ape::rTraitCont(tree, sigma = 1)

##################
# Case 1:  Complete data
##################

test_that("update.phylosem is working with gaussian() ", {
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
  pred2 = update(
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
})

##################
# Case 2:  x1 known without error
##################

test_that("update.phylosem is working with fixed() and gaussian() ", {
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
  pred2 = update(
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
})
