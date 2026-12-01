# Recover exact conditional Gaussian moments from a fitted bnlearn CG-BN.
# All discrete nodes must be supplied in genotype. No separate refitting.
conditional_moments <- function(fit, dag, genotype) {
  if (!requireNamespace('bnlearn', quietly=TRUE)) stop('Install bnlearn first.')
  if (!inherits(fit, 'bn.fit') || !inherits(dag, 'bn'))
    stop('fit must be a bnlearn bn.fit and dag must be a bnlearn bn.')
  all_nodes <- bnlearn::nodes(dag)
  if (!setequal(names(fit), all_nodes)) stop('fit and dag have different node sets.')
  discrete <- all_nodes[vapply(all_nodes, function(v) inherits(fit[[v]], 'bn.fit.dnode'), logical(1))]
  continuous <- setdiff(all_nodes, discrete)
  if (!length(continuous)) stop('No continuous nodes found.')
  if (!all(vapply(continuous, function(v) inherits(fit[[v]], c('bn.fit.gnode','bn.fit.cgnode')), logical(1))))
    stop('Only Gaussian and conditional Gaussian continuous nodes are supported.')
  if (!is.null(discrete) && length(discrete)) {
    if (is.null(names(genotype)) || !setequal(names(genotype), discrete))
      stop('genotype must name every discrete node, exactly once.')
    genotype <- as.character(genotype[discrete]); names(genotype) <- discrete
    for (v in discrete) {
      lev <- fit[[v]]$levels
      if (!is.null(lev) && !(genotype[[v]] %in% as.character(lev)))
        stop('Invalid genotype level for ', v, ': ', genotype[[v]])
    }
  } else {
    if (length(genotype)) stop('This network has no discrete nodes; use genotype=character().')
    genotype <- character()
  }
  k <- length(continuous)
  A <- matrix(0, k, k, dimnames=list(continuous,continuous))
  intercept <- stats::setNames(numeric(k),continuous)
  residual_sd <- intercept
  for (v in continuous) {
    node <- fit[[v]]
    pa <- bnlearn::parents(dag, v)
    dpa <- intersect(pa, discrete)
    cpa <- intersect(pa, continuous)
    if (length(dpa)) {
      requested <- as.list(genotype[dpa]); names(requested) <- dpa
      cf <- stats::coef(node, for.parents=requested)
      sd0 <- stats::sigma(node, for.parents=requested)
    } else {
      cf <- stats::coef(node)
      sd0 <- stats::sigma(node)
    }
    if (is.matrix(cf)) {
      if (ncol(cf) != 1L) stop('Expected one coefficient column for ',v)
      z <- as.numeric(cf[,1L]); nm <- rownames(cf)
    } else {
      z <- as.numeric(cf); nm <- names(cf)
    }
    expected <- c('(Intercept)', cpa)
    if (length(z) != length(expected) || anyNA(z) || any(!is.finite(z)))
      stop('Invalid regression coefficients for ',v,' (unidentifiable genotype configuration?).')
    if (!is.null(nm) && length(nm)==length(z)) {
      nm[tolower(trimws(nm)) %in% c('intercept','(intercept)')] <- '(Intercept)'
    }
    if (is.null(nm) || !setequal(nm,expected) || anyDuplicated(nm)) {
      # bnlearn's stored coefficient order is intercept, then stored continuous parents.
      stored <- intersect(node$parents, continuous)
      if (length(stored)+1L != length(z)) stop('Cannot reconstruct coefficient order for ',v)
      nm <- c('(Intercept)', stored)
    }
    names(z) <- nm
    intercept[v] <- z['(Intercept)']
    if (length(cpa)) A[v,cpa] <- z[cpa]
    residual_sd[v] <- as.numeric(sd0)[1]
    if (!is.finite(residual_sd[v]) || residual_sd[v]<=0)
      stop('Invalid residual SD for ',v)
  }
  L <- solve(diag(k)-A)
  mu <- as.vector(L %*% intercept); names(mu) <- continuous
  Sigma <- L %*% diag(residual_sd^2, k) %*% t(L)
  dimnames(Sigma) <- list(continuous,continuous)
  if (any(!is.finite(Sigma))) stop('Invalid covariance matrix.')
  list(mu=mu, Sigma=Sigma, continuous=continuous, discrete=discrete)
}
