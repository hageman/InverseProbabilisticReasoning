# Standalone sourceable interface: no BayesNetBP modifications.
inverse_reasoning <- function(fit, dag, target, threshold, candidates, genotype,
                              max_subset=2L, radius=2, reference_mean=NULL,
                              reference_cov=NULL, screen=TRUE) {
  if (!is.logical(screen) || length(screen)!=1L || is.na(screen)) stop('Invalid screen flag.')
  if (xor(is.null(reference_mean),is.null(reference_cov)))
    stop('Supply both reference_mean and reference_cov, or neither.')
  moments <- conditional_moments(fit,dag,genotype)
  if (target %in% moments$discrete || !target %in% moments$continuous)
    stop('Target must be a continuous node.')
  if (!length(candidates) || any(!candidates %in% moments$continuous) ||
      target %in% candidates || anyDuplicated(candidates)) stop('Invalid continuous candidates.')
  max_subset <- as.integer(max_subset)
  if (length(max_subset)!=1L || is.na(max_subset) || !max_subset %in% c(1L,2L))
    stop('max_subset must be 1 or 2.')
  if (screen) {
    graphical <- screen_evidence(dag,target,candidates,moments$discrete,max_subset)
    sets <- graphical$sets
  } else {
    sets <- lapply(candidates,function(v)v)
    if (max_subset==2L && length(candidates)>=2L)
      sets <- c(sets,combn(candidates,2L,simplify=FALSE))
    graphical <- list(sets=sets, excluded=list(), connected=rep(TRUE,length(candidates)),
                      eligible_single=length(candidates),total=length(sets))
  }
  if (is.null(reference_mean)) {
    reference_mean <- moments$mu
    reference_cov <- moments$Sigma
    reference_type <- 'genotype_conditional'
  } else reference_type <- 'user_supplied'
  baseline <- stats::pnorm((moments$mu[target]-threshold)/sqrt(moments$Sigma[target,target]))
  if (!length(sets)) {
    return(list(best=NULL, ranking=data.frame(), baseline_probability=baseline,
                screening=graphical, reference_type=reference_type, moments=moments))
  }
  results <- lapply(sets,function(S) optimize_evidence(moments,target,S,threshold,radius,
                                      reference_mean,reference_cov))
  ranking <- do.call(rbind,lapply(results,function(z) data.frame(
    subset=paste(z$subset,collapse='+'),k=length(z$subset),
    gene1=z$subset[1],value1=unname(z$values[1]),
    gene2=if(length(z$subset)==2L) z$subset[2] else '',
    value2=if(length(z$subset)==2L) unname(z$values[2]) else NA_real_,
    optimized_probability=z$probability,
    baseline_probability=baseline,
    improvement=z$probability-baseline,
    distance_squared=z$distance_squared,stringsAsFactors=FALSE)))
  ranking <- ranking[order(-ranking$optimized_probability,ranking$k,ranking$subset),,drop=FALSE]
  rownames(ranking)<-NULL
  list(best=ranking[1L,,drop=FALSE],ranking=ranking,
       baseline_probability=baseline,screening=graphical,
       reference_type=reference_type,moments=moments)
}
