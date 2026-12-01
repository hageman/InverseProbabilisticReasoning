# 07_fit_unified_cgbn.R
# ONE genuine conditional linear Gaussian BN:
# multiple discrete eQTL SNPs + continuous pathway genes + continuous ERG9.
# Model contains SNP nodes; NO separate genotype-stratified network fits.
# Run after 06_select_pathway_eqtl.R from CG_BN_Yeast_RealData root.
# Source code uses bnlearn::hc(...,score='bic-cg') and bn.fit(...,'mle-cg').
# Inference uses the exact CG-BN implied Gaussian moments at a fixed genotype.

options(stringsAsFactors=FALSE)
if (!requireNamespace('bnlearn',quietly=TRUE)) stop('Install bnlearn: install.packages("bnlearn")')
file <- 'results/multisnp/multisnp_panel.rds'
if (!file.exists(file)) stop('Run scripts/06_select_pathway_eqtl.R first')
p <- readRDS(file)
D <- p$data; target <- p$target; genes <- c(p$candidates,target)
snps <- p$selected_snps$SNP
stopifnot(all(c(snps,genes) %in% names(D)))
if (anyNA(D)) stop('Unexpected missing data in panel')
if (length(snps) < 2L) stop('Need at least 2 SNPs')
cat('Unified CG-BN:',nrow(D),'segregants,',length(snps),'SNPs,',length(genes),'continuous genes\n')

out <- 'results/multisnp';dir.create(out,recursive=TRUE,showWarnings=FALSE)
# Constraints: SNPs must be roots; target ERG9 must be a sink.
# Allow one prescreened SNP parent per molecular gene, and at most three total
# parents. Prescreened marker-gene links are REQUIRED to anchor the genetic layer.
# (This is a two-stage, exploratory network; do not claim independent validation.)
bl <- rbind(
  expand.grid(from=genes,to=snps,stringsAsFactors=FALSE),
  expand.grid(from=snps,to=snps,stringsAsFactors=FALSE),
  expand.grid(from=target,to=setdiff(genes,target),stringsAsFactors=FALSE)
)
bl <- bl[bl$from!=bl$to,,drop=FALSE]
links <- p$selected_links
wl <- unique(data.frame(from=links$SNP,to=links$gene,stringsAsFactors=FALSE))
if (!nrow(wl)) stop('No SNP->pathway gene links for whitelisting')
# Every SNP->gene relationship except the eQTL-screened primary anchor is blocked.
other <- expand.grid(from=snps,to=genes,stringsAsFactors=FALSE)
key <- paste(wl$from,wl$to,sep='::')
other <- other[!paste(other$from,other$to,sep='::') %in% key,,drop=FALSE]
bl <- unique(rbind(bl,other))
if (any(paste(wl$from,wl$to,sep='::') %in% paste(bl$from,bl$to,sep='::'))) stop('Whitelist/blacklist conflict')
write.csv(wl,file.path(out,'whitelisted_eqtl_arcs.csv'),row.names=FALSE)
cat('Learning unified DAG with',nrow(wl),'required SNP->gene links...\n')
set.seed(246810)
dag <- bnlearn::hc(D,score='bic-cg',maxp=3,blacklist=bl,whitelist=wl)
arc <- as.data.frame(bnlearn::arcs(dag))
write.csv(arc,file.path(out,'unified_cgbn_arcs.csv'),row.names=FALSE)
cat('Learned DAG:',nrow(arc),'total arcs;',sum(arc$from %in% snps),'genetic arcs\n')
fit <- bnlearn::bn.fit(dag,D,method='mle-cg')
if (!bnlearn::identifiable(fit)) stop('Some local CG-BN parameters not identifiable; reduce markers/parents')
saveRDS(list(dag=dag,fit=fit,panel=p),file.path(out,'fitted_unified_cgbn.rds'))

# Conditional on ALL discrete SNP states, all continuous variables jointly
# follow a multivariate Gaussian distribution. Propagate exact local linear
# Gaussian parameters through the DAG (equivalent to Gaussian BN inference).
get_moments <- function(g) {
  k <- length(genes)
  A <- matrix(0,k,k,dimnames=list(genes,genes))
  intercept <- setNames(numeric(k),genes)
  sdv <- intercept
  for (v in genes) {
    node <- fit[[v]]
    pa <- bnlearn::parents(dag,v)
    dpa <- intersect(pa,snps)
    cpa <- intersect(pa,genes)
    if (length(dpa)) {
      wanted <- as.list(as.character(g[dpa])); names(wanted)<-dpa
      cf <- stats::coef(node,for.parents=wanted)
      sd0 <- stats::sigma(node,for.parents=wanted)
    } else {
      cf <- stats::coef(node)
      sd0 <- stats::sigma(node)
    }
    # bnlearn's coef() may return a named vector or a matrix, and some
    # versions drop names when subsetting one conditional Gaussian column.
    # A CG local regression always has an intercept followed by one
    # coefficient per CONTINUOUS parent. Restore names only if necessary.
    if (is.matrix(cf)) {
      if (ncol(cf) != 1L)
        stop('Expected one SNP-parent configuration for ',v,
             ' but received ',ncol(cf),' columns')
      vcf <- as.numeric(cf[, 1L])
      coef_names <- rownames(cf)
    } else {
      vcf <- as.numeric(cf)
      coef_names <- names(cf)
    }
    expected <- c('(Intercept)', cpa)
    if (length(vcf) != length(expected)) {
      stop('Wrong number of coefficients for ',v,': got ',length(vcf),
           ', expected ',length(expected), ' (intercept + ',length(cpa),
           ' continuous parents). Local node class: ',
           paste(class(node),collapse='/'))
    }
    # Prefer valid explicit parameter names. Some methods use 'Intercept'
    # rather than '(Intercept)', and sometimes return no names at all.
    if (!is.null(coef_names) && length(coef_names) == length(vcf)) {
      coef_names[trimws(tolower(coef_names)) %in%
                   c('intercept','(intercept)')] <- '(Intercept)'
    }
    if (is.null(coef_names) ||
        !setequal(coef_names, expected) || anyDuplicated(coef_names)) {
      # bnlearn orders CG regression coefficients: intercept first,
      # followed by continuous parents in the node's stored parent order.
      stored_continuous <- intersect(node$parents, genes)
      if (length(vcf) != length(stored_continuous)+1L)
        stop('Cannot restore coefficient names for ',v)
      coef_names <- c('(Intercept)', stored_continuous)
      cat('  Restored coefficient names for ',v,' (',
          paste(class(node),collapse='/'),')\n',sep='')
    }
    names(vcf) <- coef_names
    intercept[v] <- unname(vcf['(Intercept)'])
    if (length(cpa)) {
      if (!all(cpa %in% names(vcf)))
        stop('Missing continuous-parent coefficients for ',v)
      A[v,cpa] <- vcf[cpa]
    }
    sdv[v] <- as.numeric(sd0)[1]
    if (!is.finite(sdv[v]) || sdv[v]<=0) stop('Invalid residual SD for ',v)
  }
  L <- solve(diag(k)-A)
  m <- as.vector(L %*% intercept);names(m)<-genes
  S <- L %*% diag(sdv^2,k) %*% t(L); dimnames(S)<-list(genes,genes)
  if(any(!is.finite(S))) stop('Non-finite conditional covariance')
  list(mu=m,Sigma=S)
}

# Shared evidence constraints for all genotype profiles, derived from the
# measured continuous variables across all segregants. This is observational
# evidence optimization, NOT an intervention/do() calculation.
X <- D[,genes,drop=FALSE]
center <- colMeans(X)
Q <- cov(X)
threshold <- as.numeric(quantile(X[[target]],0.75))
radius <- 1.5
sets <- c(lapply(p$candidates,function(z)z),combn(p$candidates,2,simplify=FALSE))
opt <- function(mod,S) {
  sig <- mod$Sigma
  C <- sig[S,S,drop=FALSE]
  beta <- as.vector(solve(C,matrix(sig[S,target],ncol=1)))
  q <- Q[S,S,drop=FALSE]
  direction <- as.vector(q %*% beta)
  norm <- sqrt(sum(beta*direction))
  x <- if(norm<1e-12) center[S] else center[S]+radius*direction/norm
  x <- as.numeric(x);names(x)<-S
  mY <- as.numeric(mod$mu[target] + sum(beta*(x-mod$mu[S])))
  vY <- as.numeric(sig[target,target]-sig[target,S,drop=FALSE] %*%
                       solve(C,matrix(sig[S,target],ncol=1)))
  if(!is.finite(vY) || vY<=0) stop('Non-positive target conditional variance')
  prob <- pnorm((mY-threshold)/sqrt(vY))
  dist <- as.numeric(crossprod(x-center[S],solve(q,x-center[S])))
  if(dist>radius^2+1e-5) stop('Evidence outside permitted region')
  data.frame(subset=paste(S,collapse='+'), k=length(S),
             gene1=S[1],value1=unname(x[1]),
             gene2=if(length(S)==2)S[2] else '',
             value2=if(length(S)==2)unname(x[2]) else NA_real_,
             conditional_mean=mY,conditional_sd=sqrt(vY),
             optimized_probability=prob,distance_squared=dist)
}

# Report observed SNP profiles with adequate representation. Many of the 2^8
# possible genotypes are rare: optimizing every hypothetical combination
# would imply support that the data do not have.
profile <- apply(D[,snps,drop=FALSE],1,function(z) paste(as.character(z),collapse='|'))
tab <- sort(table(profile),decreasing=TRUE)
profiles <- names(tab)[tab>=8]
if (length(profiles)<2) {
  warning('Fewer than two genotype profiles have n>=8; reporting two commonest descriptively')
  profiles <- names(tab)[seq_len(min(2,length(tab)))]
}
profiles <- head(profiles,3L)
profile_audit <- data.frame(profile=names(tab),n=as.integer(tab),stringsAsFactors=FALSE)
write.csv(profile_audit,file.path(out,'observed_genotype_profiles.csv'),row.names=FALSE)

all <- list();summary <- list()
for (i in seq_along(profiles)) {
  pr <- profiles[i]
  g <- strsplit(pr,'|',fixed=TRUE)[[1]];names(g)<-snps
  model <- get_moments(g)
  baseline <- pnorm((model$mu[target]-threshold)/sqrt(model$Sigma[target,target]))
  cat(sprintf('Optimizing profile %d/%d (n=%d), baseline=%.3f, subsets=%d\n',
              i,length(profiles),as.integer(tab[pr]),baseline,length(sets)))
  rr <- do.call(rbind,lapply(sets,function(z) opt(model,z)))
  rr$profile_id <- sprintf('P%02d',i)
  rr$profile <- pr
  rr$profile_n <- as.integer(tab[pr])
  rr$baseline_probability <- baseline
  rr$improvement <- rr$optimized_probability-baseline
  rr <- rr[order(-rr$optimized_probability),,drop=FALSE]
  all[[i]]<-rr
  for (budget in 1:2) {
    zz<-rr[rr$k==budget,,drop=FALSE][1,,drop=FALSE]
    summary[[length(summary)+1L]] <- zz
  }
}
rankings <- do.call(rbind,all); rownames(rankings)<-NULL
best <- do.call(rbind,summary); rownames(best)<-NULL
write.csv(rankings,file.path(out,'unified_evidence_rankings.csv'),row.names=FALSE)
write.csv(best,file.path(out,'unified_best_configs.csv'),row.names=FALSE)
write.csv(data.frame(target=target,threshold=threshold,radius=radius,
                     n_samples=nrow(D),n_snps=length(snps),n_genes=length(genes),
                     n_arcs=nrow(arc),n_profiles=length(profiles)),
          file.path(out,'unified_model_audit.csv'),row.names=FALSE)
cat('\nBest evidence configurations:\n')
print(best[,c('profile_id','profile_n','k','subset','optimized_probability','baseline_probability')],
      row.names=FALSE)
cat('Saved all files to',out,'\n')
