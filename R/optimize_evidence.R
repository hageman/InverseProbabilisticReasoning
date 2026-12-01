# Exact maximum of Gaussian upper-tail probability on a reference ellipsoid.
# Reference c,Q may be shared across genotypes or conditional on genotype.
optimize_evidence <- function(moments, target, subset, threshold, radius,
                              reference_mean=moments$mu,
                              reference_cov=moments$Sigma) {
  mu <- moments$mu; Sigma <- moments$Sigma
  if (anyDuplicated(subset) || !length(subset) || target %in% subset ||
      !all(c(target,subset) %in% names(mu))) stop('Invalid target/subset.')
  if (!is.numeric(threshold) || length(threshold)!=1L || !is.finite(threshold))
    stop('threshold must be finite.')
  if (!is.numeric(radius) || length(radius)!=1L || !is.finite(radius) || radius<0)
    stop('radius must be nonnegative.')
  if (!all(subset %in% names(reference_mean)) ||
      !all(subset %in% rownames(reference_cov)) ||
      !all(subset %in% colnames(reference_cov)))
    stop('Reference mean/covariance must be named and cover the subset.')
  C <- Sigma[subset,subset,drop=FALSE]
  beta <- as.vector(solve(C, matrix(Sigma[subset,target],ncol=1)))
  q <- reference_cov[subset,subset,drop=FALSE]
  if (max(abs(q-t(q)))>1e-8) stop('Reference covariance must be symmetric.')
  if (min(eigen(q,symmetric=TRUE,only.values=TRUE)$values)<=1e-10)
    stop('Reference covariance must be positive definite.')
  center <- reference_mean[subset]
  direction <- as.vector(q %*% beta)
  norm <- sqrt(sum(beta*direction))
  x <- if (norm < 1e-12 || radius==0) center else center+radius*direction/norm
  names(x) <- subset
  cond_mean <- as.numeric(mu[target]+sum(beta*(x-mu[subset])))
  cond_var <- as.numeric(Sigma[target,target]-sum(Sigma[target,subset]*beta))
  if (!is.finite(cond_var) || cond_var<=0) stop('Non-positive conditional variance.')
  probability <- stats::pnorm((cond_mean-threshold)/sqrt(cond_var))
  distance2 <- as.numeric(crossprod(x-center,solve(q,x-center)))
  if (distance2>radius^2+1e-6) stop('Optimized point outside feasible ellipsoid.')
  list(subset=subset, values=x, probability=probability,
       conditional_mean=cond_mean, conditional_sd=sqrt(cond_var),
       distance_squared=distance2)
}
