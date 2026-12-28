#' @title predict phylosem
#'
#' @description extract the predictive mean and covariance
#'        for nodes or tips based on names from tree,
#'        \code{x$tree$tip.label} and \code{x$tree$node.label}
#'
#' @param object Output from \code{\link{phylosem}}
#' @param taxon vector of taxon names (matched against tree) to predict traits
#' @param what What output to calculate
#'        (currently only the linear predictor is supported)
#' @param se.fit Whether to report predictive covariance, where
#'        \code{sqrt(diag(pred$cov))} is the standard errors
#' @param include_fixed Whether to include uncertainty in fixed effects
#'        when calculating predictive covariance
#' @param ... Not used
#'
#' @return
#' When \code{se.fit = FALSE}, it returns a matrix of predicted traits (rows) by taxon (column).
#' When \code{se.fit = TRUE}, it returns a list:
#' \describe{
#' \item{est}{matrix of predicted traits}
#' \item{cov}{array of predictive covariance among traits (1st and 2nd dims) by taxon (3rd dim)}
#' }
#'
#' @method predict phylosem
#' @export
predict.phylosem <-
function( object,
          taxon,
          what = c("p_g"),
          se.fit = TRUE,
          include_fixed = TRUE,
          ... ){

  what = match.arg(what)
  vi = match( taxon, c(object$tree$tip.label,object$tree$node.label) )
  ni = length(vi)
  nj = ncol(object$data)
  if(length(vi) != length(taxon)) stop("`taxon` not found in `tree$tip.label` or `tree$node.label`")

  # Return existing prediction
  out = t(object$report$x_vj[vi,,drop=FALSE])
  dimnames(out) = list( variable = colnames(object$data), taxon = taxon )

  #
  if( isTRUE(se.fit) ){
    if( isTRUE(include_fixed) ){
      if( is.null(object$sdrep$jointPrecision) ){
        stop("rerun with `getJointPrecision = TRUE`")
      }
      Q_nn = object$sdrep$jointPrecision
      L_nn = object$L_jointPrecision
    }else{
      stop("Option not added yet")
    }

    # Extract cells of joint covariance including NA for fixed values that are missing
    xmap_vj = matrix( as.numeric(object$tmb_inputs$map$x_vj), ncol = nj, byrow = FALSE )
    xmap_j = as.vector(xmap_vj[vi,])

    # Indexing
    p = which(rownames(Q_nn) == "x_vj")[na.omit(xmap_j)]
    n = nrow(Q_nn)
    nk = length(p)

    # Do one forward solve
    E_nk = Matrix::sparseMatrix(i = p, j = seq_len(nk), x = 1, dims = c(n, nk))
    PE_nk = Matrix::solve(L_nn, E_nk, system = "P")
    W_nk  = Matrix::solve(L_nn, PE_nk, system = "L")
    V_kk  = as.matrix(Matrix::crossprod(W_nk))

    # Add zeros for fixed variables
    pfull = as.numeric(factor(xmap_j))
    Vfull = V_kk[pfull, pfull]
    Vfull[is.na(Vfull)] = 0

    # Make array
    V = array(
      sapply(seq_len(ni), function(i) {
        idx = seq( nj*(i - 1) + 1, i * nj )
        Vfull[idx, idx]
      }),
      dim = c(nj, nj, ni)
    )
    dimnames(V) = list( variable = colnames(object$data), variable = colnames(object$data), taxon = taxon )

    # Add to output
    out = list(
      est = out,
      cov = V
    )
  }

  class(out) = "predict_phylosem"
  return( out )
}


node_to_tip_dist <- function(phy, node) {
  if(is.character(node)){
    node = match( node, c(phy$tip.label, c(phy$node.label)) )
  }

  Nt   <- Ntip(phy)
  Nn   <- Nt + phy$Nnode
  anc  <- phy$edge[, 1]
  desc <- phy$edge[, 2]
  el   <- phy$edge.length

  # Put edges in an order where parents are processed before children
  phy <- ape::reorder.phylo(phy, "cladewise")
  anc <- phy$edge[, 1]; desc <- phy$edge[, 2]; el <- phy$edge.length

  parent  <- integer(Nn)
  parent[desc] <- anc
  elen_up <- numeric(Nn)
  elen_up[desc] <- el      # length of edge above each node

  # Mark the path from `node` up to the root
  on_path <- logical(Nn)
  path_dist <- numeric(Nn)                          # distance from `node` to each ancestor
  x <- node
  d <- 0
  on_path[x] <- TRUE
  while (parent[x] != 0L) {
    d <- d + elen_up[x]
    x <- parent[x]
    on_path[x] <- TRUE
    path_dist[x] <- d
  }

  # Distance from `node` to every node:
  #  - ancestors: path_dist
  #  - others: distance to nearest on-path ancestor (via preorder sweep) + path_dist of that ancestor
  dist <- numeric(Nn)
  dist[on_path] <- path_dist[on_path]
  for (i in seq_along(desc)) {                      # cladewise = parents before children
    ch <- desc[i]
    if (!on_path[ch]) dist[ch] <- dist[anc[i]] + el[i]
  }
  dist[1:Nt]
}

#' @title plot predictions from phylosem
#'
#' @description plot the predictive distribution for one or two variables
#'   extracted using \code{\link{predict.phylosem}}
#'
#' @inheritParams phylosem
#'
#' @param x Output from \code{\link{predict.phylosem}}
#' @param y Not used
#' @param variables which variables to plot (can only plot one or two at a time)
#' @param data optional data.frame of fitted data e.g., \code{fit$data}
#' @param distance_threshold distance from taxa to use when plotting data
#' @param tree ...
#' @param plot_legend logical; whether to display the legend. Default: TRUE.
#' @param legend_cex numeric; character expansion factor for the legend text. Default: 1.
#' @param ... Not used
#'
#' @method plot predict_phylosem
#' @export
plot.predict_phylosem <-
function( x,
          y,
          variables = 1,
          data,
          data_labels,
          distance_threshold = 0,
          tree,
          plot_legend = TRUE,
          legend_cex = 1,
          ... ){

  #
  if( all(is.numeric(variables)) ){
    variables = rownames(x$est)[variables]
  }
  assertCharacter(variables, any.missing = FALSE, min.len = 1, max.len = 2 )
  assertSubset(variables, rownames(x$est) )
  taxa = dimnames(x$cov)[[3]]

  #
  if( !missing(data) & !missing(data_labels) ){
    if( missing(tree) ){
      which_rows = lapply(
        taxa,
        FUN = function(taxon){
          which(data_labels %in% taxon)
        }
      )
    }else{
      which_rows = lapply(
        taxa,
        FUN = function(taxon){
          D = node_to_tip_dist( tree, taxon )
          near = tree$tip.label[which(D <= distance_threshold)]
          which(data_labels %in% near)
        }
      )
    }
    obs = data[ unlist(which_rows), variables ]
    obs_labels = rep( taxa, each = sapply(which_rows,length) )
  }else{
    obs = data.frame(Map(function(.) numeric(0), variables))
    obs_labels = vector(length=0)
  }

  # Avoid numerical singularity
  nj = dim(x$cov)[[1]]
  ni = dim(x$cov)[[3]]
  cov = x$cov + 1e-12 * diag(nj) %o% rep(1,ni)

  if( length(variables) == 1 ){
    from = x$est[variables,] - 3 * sqrt(x$cov[variables,variables,])
    to = x$est[variables,] + 3 * sqrt(x$cov[variables,variables,])
    xval = seq( min(c(from,obs[[1]]),na.rm=TRUE), max(c(to,obs[[1]]),na.rm=TRUE), length = 1000 )
    yval = sapply(
      seq_len(ni),
      function(i) dnorm(xval, x$est[variables,i], sqrt(x$cov[variables,variables,i]) )
    )

    # plot densities
    matplot(
      x = xval,
      y = yval,
      type = "l", lty = "solid",
      col = viridisLite::viridis(n = ni),
      ylab = "Distribution for mean",
      xlab = variables
    )
    if (isTRUE(plot_legend)) legend( "topright", fill = viridisLite::viridis(n = ni), legend = taxa, bty = "n", cex = legend_cex )

    # Plot data
    points(
      x = obs, y = obs*0,
      col = viridisLite::viridis(n = ni)[match(obs_labels,taxa)]
    )
  }else if( length(variables) == 2 ){
    make_ellipse = function(mu, Sigma, n = 200) {   # p = 0.95,
      theta = seq(0, 2*pi, length.out = n)
      circle = rbind(cos(theta), sin(theta))  # * sqrt(qchisq(p, df = 2))
      t(mu + t(chol(Sigma)) %*% circle)   # n x 2 matrix of points
    }

    # set up the plot region to fit the largest ellipse
    ellipse_i = array(NA, dim = c(200,2,ni))
    for(i in seq_len(ni)){
      ellipse_i[,,i] = make_ellipse(x$est[variables,i], cov[variables,variables,i])
    }
    xylim = apply( ellipse_i, MARGIN = 2, FUN = range, na.rm = TRUE ) # rows: min, max.  cols: x, y
    xylim = apply( rbind(xylim,as.matrix(obs)), MARGIN = 2, FUN = range, na.rm = TRUE )

    # Plot stuff
    plot( 1, type = "n", xlim = xylim[,1], ylim = xylim[,2], xlab = variables[1], ylab = variables[2] )
    for(i in seq_len(ni)){
      lines(
        ellipse_i[,,i],
        col = viridisLite::viridis(n = ni)[i]
      )
      points(
        x$est[variables[1],i],
        x$est[variables[2],i],
        pch = 3, col = viridisLite::viridis(n = ni)[i]
      )
    }
    if (isTRUE(plot_legend)) legend( "topright", fill = viridisLite::viridis(n = ni), legend = taxa, bty = "n", cex = legend_cex )

    # Plot data
    points(
      x = rep(xylim[1,1], nrow(obs)), y = obs[,2],
      col = viridisLite::viridis(n = ni)[match(obs_labels,taxa)],
      pch = 1
    )
    points(
      x = obs[,1], y = rep(xylim[1,2], nrow(obs)),
      col = viridisLite::viridis(n = ni)[match(obs_labels,taxa)],
      pch = 4
    )
  }
}

#' @title update predictions given new data
#'
#' @description
#' Given new data for a single taxon, update the predicted traits
#' using the predictive distribution and estimated measurement errors.
#' Note that this feature is only implemented for \code{gaussian()} or
#' \code{family()}
#'
#' @param object output from \link{phylosem}
#' @param taxon taxon name (matched against tree) to predict traits
#' @param newdata data frame of new data with same columns as original \code{data}
#' @param tol tolerance used internally for calculations involving
#'   \code{family = fixed()}.  Any small value should give essentially identical results
#' @param ... Not used
#'
#' @examples
#' # Simulate data
#' set.seed(123)
#' tree = ape::rtree(100)
#' tree$tip.label = paste0("tip_", seq_len(100))
#' x1 = ape::rTraitCont(tree, sigma = 1)
#' x2 = 0.5 * x1 + ape::rTraitCont(tree, sigma = 1)
#'
#' # Data removing tip_1
#' obs = true = cbind(
#'   y1 = c(x1,x1) + 0.5*rnorm(2*100),
#'   y2 = c(x2,x2) + 0.5*rnorm(2*100)
#' )
#' obs[ (rownames(obs) %in% "tip_1"), ] = NA
#'
#' # model with correlation
#' model = "
#'   y1 -> y2, beta
#' "
#'
#' # Fit with partial data
#' psem = phylosem(
#'   sem = model,
#'   data = as.data.frame(obs),
#'   data_labels = rownames(obs),
#'   tree = tree,
#'   family = list( y1 = gaussian(), y2 = gaussian() ),
#'   control = phylosem_control(
#'     getJointPrecision = TRUE
#'   )
#' )
#'
#' # Fit with full data for comparison
#' psem_full = phylosem(
#'   sem = model,
#'   data = as.data.frame(true),
#'   data_labels = rownames(true),
#'   tree = tree,
#'   family = list( y1 = gaussian(), y2 = gaussian() ),
#'   control = phylosem_control(
#'     getJointPrecision = TRUE
#'   )
#' )
#'
#' pred0 = predict(psem_full, taxon = "tip_1")
#' pred1 = predict(psem, taxon = "tip_1")
#'
#' # Update partial fit with excluded data
#' pred2 = update(
#'   psem,
#'   taxon = "tip_1",
#'   newdata = as.data.frame(true[ (rownames(obs) %in% "tip_1"), ])
#' )
#'
#' # Updated fit should be good approximation for full fit using those data
#' cbind( full = pred0$est[,1], partial = pred1$est[,1], updated = pred2$est )
#'
#' @method update phylosem
#' @export
update.phylosem <-
function( object,
          taxon,
          newdata,
          tol = sqrt(.Machine$double.eps),
          ... ){

  # Drop rows with no data
  newdata = newdata[ rowSums(!is.na(newdata))>0, , drop = FALSE ]
  if( !all(object$tmb_inputs$data$familycode_j %in% c(0,1)) ){
    stop("update only designed for family = fixed() or gaussian()")
  }

  # Check for input errors
  assertDataFrame(newdata)
  assertNames( names(newdata), identical.to = names(object$data) )
  assertSubset( taxon, choices = c(object$tree$tip.label,object$tree$node.label) )

  #
  pred = predict( object = object, taxon = taxon )
  # Prior mean given model
  mu_j = pred$est[,taxon]
  # Prior variance given model
  V_jj = pred$cov[,,taxon]
  # Measurement variance given model
  I_jj = diag(length(mu_j))
  S_jj = tol * I_jj
  which_rows = which( object$tmb_inputs$data$familycode_j == 1 )
  S_jj[cbind(which_rows,which_rows)] = exp(2 * object$parhat$lnsigma_z)

  # Start cumulative sum of prediction and precision
  Qpost = solve(V_jj)
  mupost = Qpost %*% mu_j
  # Loop through rows of data
  for(zi in seq_len(nrow(newdata))){
    y_j = as.numeric(newdata[zi,])
    include_j = which(!is.na(y_j))
    # Projection from data to available data
    Pz = I_jj[include_j,,drop=FALSE]
    # Precision for available data
    Qz = t(Pz) %*% solve(Pz %*% S_jj %*% t(Pz)) %*% Pz
    # Cumulative sum of precision
    Qpost = Qpost + Qz
    # Cumulative sum of weighted predictions
    mupost = mupost + Qz %*% ifelse( is.na(y_j), 0, y_j )
  }
  # Denominator for weighted sum of predictions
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


#' @title predict values for new tip
#'
#' @description Predict phylosem
#'
#' @inheritParams phytools::bind.tip
#'
#' @param x Output from \code{\link{phylosem}}
#' @param ... passed to \code{\link[phytools]{bind.tip}}
#'
#' @return predict new values
#'
#' @method predict phylosem
#' @export
#predict.phylosem <-
#function( x,
#          tip.label = "new_tip",
#          edge.length = NULL,
#          where = NULL,
#          ... ){
#
#  if( is.character(where) ){
#    where = which( c(x$tree$tip.label,x$tree$node.label) == where )
#    if(length(where)!=1) stop("`where` not found in `tree$tip.label` or `tree$node.label`")
#  }
#
#  # Return existing prediction OR rebuild
#  if( where <= Ntip(x$tree) ){
#    out = x$report$x_vj[where,]
#  }else{
#    # Add default edge.length
#    if(is.null(edge.length)){
#      if(is.ultrametric(x$tree)){
#        # node.depth, node.height, node.depth.edgelength
#        node_depth = node.depth.edgelength(x$tree)
#        edge_length = x$tree$edge.length
#        node_edgeout_length = edge_length[ match(1:(Ntip(x$tree)+Nnode(x$tree)),x$tree$edge[,1]) ]
#        node_and_edgeout_depth = node_depth + ifelse( is.na(node_edgeout_length), 0, node_edgeout_length )
#        tree_depth = max(node_and_edgeout_depth)
#        edge.length = tree_depth - node_depth[where]
#      }else{
#        stop("Must supply `edge.length`")
#      }
#    }
#
#    # build new tree
#    tree_new = phytools::bind.tip( x$tree,
#                                   tip.label = tip.label,
#                                   edge.length = edge.length,
#                                   where = where,
#                                   position = 0,
#                                   ... )
#
#    # refit
#    Args = as.list(x$call[-1])
#    Args$tree = tree_new
#    Args$startpar = x$opt$par
#    Args$quiet = TRUE
#    psem_new = do.call("phylosem", Args )
#
#    # extract
#    out = psem_new$report$x_vj[ which(psem_new$tree$tip.label == tip.label), ]
#  }
#
#  names(out) = colnames(x$data)
#  return( out )
#}
