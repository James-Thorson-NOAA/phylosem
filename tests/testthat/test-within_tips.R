

context("Testing within_tips functionality")

test_that("gislason-2010 is stable ", {
  skip_on_cran()

  # Load data
  data( gislason_2010 )
  tree = gislason_2010$tree
  experiments = gislason_2010$data

  # Format for phylosem
  within_tips = vector("list", length = length(unique(experiments$validName)))
  names(within_tips) = unique(experiments$validName)
  for( i in seq_along(within_tips) ){
    sub = subset( experiments, validName == names(within_tips)[i] )
    within_tips[[i]] = linear(
      taxon = names(within_tips)[i],
      data = sub,
      formula = log(M) ~ 1 + log(L) + log(Linf) + log(K)
    )
  }

  # User interface
  data = data.frame(
    "(Intercept)" = rep(NA_real_,ape::Ntip(tree)),
    check.names = FALSE
  )
  sem = "
    (Intercept) <-> (Intercept), sd_residual
  "
  fit = phylosem(
    data = data,
    data_labels = tree$tip.label,
    sem = sem,
    tree = tree,
    within_tips = within_tips,
  )

  #
  expect_equal(
    as.numeric(fit$opt$obj),
    167.6609,
    tol = 1e-2
  )
})

test_that("gislason-2010 collapses to linear model when expected ", {
  skip_on_cran()

  # Load data
  data( gislason_2010 )
  tree = gislason_2010$tree
  experiments = gislason_2010$data

  # Format for phylosem
  within_tips = vector("list", length = length(unique(experiments$validName)))
  names(within_tips) = unique(experiments$validName)
  for( i in seq_along(within_tips) ){
    sub = subset( experiments, validName == names(within_tips)[i] )
    within_tips[[i]] = linear(
      taxon = names(within_tips)[i],
      data = sub,
      formula = log(M) ~ 1 + log(L) + log(Linf) + log(K)
    )
  }

  # User interface
  data = data.frame(
    "dummy" = rep(NA_real_,ape::Ntip(tree)),
    check.names = FALSE
  )
  sem = "
    dummy <-> dummy, NA, 1
  "
  fit = phylosem(
    data = data,
    data_labels = tree$tip.label,
    sem = sem,
    tree = tree,
    estimate_xbar = character(),
    within_tips = within_tips
  )

  # Equivalent linear model
  Lm = lm(
    log(M) ~ 1 + log(L) + log(Linf) + log(K),
    data = experiments
  )

  #
  expect_equal(
    unname(fit$opt$par[names(fit$opt$par)=="gamma_m"]),
    unname(coef(Lm)),
    tol = 1e-3
  )
})

test_that("within_tips matches existing options ", {
  skip_on_cran()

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
      getsd = FALSE
    )
  )

  fit1 = phylosem(
    data = data.frame( "ones" = rep(NA_real_,nrow(experiments)) ),
    data_labels = as.character(experiments$validName),
    sem = sem,
    tree = tree,
    within_tips = within_tips,
    control = phylosem_control(
      getsd = FALSE
    )
  )

  #
  expect_equal(
    as.numeric(fit0$opt$obj),
    as.numeric(fit1$opt$obj),
    tol = 1e-2
  )
})
