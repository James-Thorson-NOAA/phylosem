
context("Testing cross platform and R version compatibility")

test_that("mixing family = fixed() and gaussian() works with repeated measures", {
  skip_on_cran()

  # Simulate a tree and traits
  set.seed(123)
  tree = ape::rtree(100)
  tree$tip.label = paste0("tip_", seq_len(100))
  x1 = ape::rTraitCont(tree, sigma = 1)
  x2 = 0.5 * x1 + ape::rTraitCont(tree, sigma = 1)

  obs = true = cbind(
    y1 = c(NA*x1, x1),
    y2 = c(x2, x2) + 0.5*rnorm(2*100)
  )

  model = "
    y1 -> y2, beta
  "
  psem = phylosem(
    sem = model,
    data = as.data.frame(obs),
    data_labels = rownames(obs),
    tree = tree,
    family = list( y1 = fixed(), y2 = gaussian() ),
  )

  #
  expect_equal(
    as.numeric(psem$opt$objective),
    414.5497,
    tol = 1e-3
  )
})

test_that("phylosem Poisson-PCGLMM is working ", {
  skip_on_cran()
  Ntree = 100
  sd_x = 0.3
  sd_y = 0.3
  b0_x = 1
  b0_y = 0
  b_xy = 1

  # Simulate tree
  set.seed(1)
  tree = ape::rtree(n=Ntree)

  # Simulate data
  x = b0_x + sd_x * phylolm::rTrait(n = 1, phy=tree)
  ybar = b0_y + b_xy*x
  y_normal = ybar + sd_y * phylolm::rTrait(n = 1, phy=tree)
  y_pois = rpois( n=Ntree, lambda=exp(y_normal) )

  # Construct, re-order, and reduce data
  Data = data.frame(x=x, y=y_pois)
  Data = Data[ sample(seq_len(Ntree), size = 0.8*Ntree, replace = FALSE), ]

  #
  #pglmm = phyr::pglmm_compare(
  #  y ~ 1 + x,
  #  family = "poisson",
  #  data = Data,
  #  phy = tree
  #)

  #
  pgsem = phylosem(
    sem = "x -> y, p",
    data = Data,
    family = list( x = fixed(), y = poisson("log") ),
    tree = tree,
    control = phylosem_control(
      quiet = TRUE,
      getsd = TRUE,
      newton_loops = 0,
      use_REML = FALSE
    )
  )

  #
  expect_equal(
    as.numeric(subset(summary(pgsem)$coefficients, Path == "x -> y" )['Estimate']),
    1.171041,
    tol = 1e-3
  )
})

test_that("phylosem Binomial-PCGLMM is working ", {
  skip_on_cran()
  Ntree = 100
  sd_x = 0.3
  sd_y = 0.3
  b0_x = 1
  b0_y = 0
  b_xy = 1

  # Simulate tree
  set.seed(1)
  tree = ape::rtree(n=Ntree)

  # Simulate data
  x = b0_x + sd_x * phylolm::rTrait(n = 1, phy=tree)
  ybar = b0_y + b_xy*x
  y_normal = ybar + sd_y * phylolm::rTrait(n = 1, phy=tree)
  y_binom = rbinom( n=Ntree, size=1, prob=plogis(y_normal) )

  # Construct, re-order, and reduce data
  Data = data.frame(x=x,y=y_binom)
  Data = Data[ sample(seq_len(Ntree), size = 0.8*Ntree, replace = FALSE), ]

  #
  #pglmm = phyr::pglmm_compare(
  #  y ~ 1 + x,
  #  family = "binomial",
  #  data = Data,
  #  phy = tree )

  #
  pgsem = phylosem( sem = "x -> y, p",
            data = Data,
            family = list( x = fixed(), y = binomial("logit") ),
            tree = tree,
            control = phylosem_control(quiet = TRUE) )

  pgsem2 = phylosem( sem = "x -> y, p",
            data = Data,
            family = list( x = fixed(), y = categorical("binary") ),
            tree = tree,
            control = phylosem_control(quiet = TRUE) )


  #
  expect_equal(
    as.numeric(subset(summary(pgsem)$coefficients, Path == "x -> y" )['Estimate']),
    0.3061349,
    tol = 1e-3
  )
  expect_equal(
    as.numeric(subset(summary(pgsem)$coefficients, Path == "x -> y" )['Estimate']),
    as.numeric(subset(summary(pgsem2)$coefficients, Path == "x -> y" )['Estimate']),
    tol = 1e-4
  )
})

