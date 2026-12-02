

context("Testing cross platform and R version compatibility")

test_that("phylosem Poisson-PCGLMM is working ", {
  skip_on_cran()

  # Load data
  data( gislason_2010 )
  tree = gislason_2010$tree
  experiments = gislason_2010$data
  experiments$A = 0.65 * experiments$L. * experiments$K
  experiments$LoverLinf = experiments$L / experiments$L.

  # Published regression
  summary(lm(log(M) ~ 1 + log(L) + log(Linf) + log(K), data = experiments))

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
    169.9676,
    tol = 1e-2
  )
})
