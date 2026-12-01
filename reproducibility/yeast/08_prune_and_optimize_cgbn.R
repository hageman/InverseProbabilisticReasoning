# 08_prune_and_optimize_cgbn.R
# Unified conditional Gaussian BN for the Albert/Bloom yeast pathway panel.
# Fixes over-connected SNP layer: at most 3 REQUIRED SNP->gene links per SNP.
# Keeps 8 discrete SNP nodes + 22 continuous nodes in ONE fitted CG-BN.
# Explicitly screens all molecular evidence candidates by d-connection to
# ERG9, CONDITIONAL ON SNP evidence, BEFORE finding the optimal configuration.
# Writes NEW results to results/multisnp_pruned/ (old runs are untouched).
# This is associative evidence optimization, NOT causal manipulation.

options(stringsAsFactors=FALSE)
if (!requireNamespace('bnlearn', quietly=TRUE))
  stop('Install bnlearn: install.packages("bnlearn")')
file <- 'results/multisnp/multisnp_panel.rds'
if (!file.exists(file))
  stop('Missing multisnp_panel.rds. Run scripts/06_select_pathway_eqtl.R first.')
p <- readRDS(file)
D <- p$data
snps <- as.character(p$selected_snps$SNP)
target <- as.character(p$target)
genes <- c(as.character(p$candidates),target)
if(anyDuplicated(c(snps,genes))) stop('Duplicated node names')
stopifnot(all(c(snps,genes) %in% names(D)))
if (anyNA(D[,c(snps,genes),drop=FALSE])) stop('Missing panel values')
if (length(snps)<2L) stop('At least two SNPs required')
for(s in snps) if (!is.factor(D[[s]]) || nlevels(D[[s]])!=2L)
  stop('Expected biallelic factor for SNP ',s)
for(v in genes) if (!is.numeric(D[[v]])) stop('Non-numeric expression node ',v)

out <- 'results/multisnp_pruned'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
CAP <- 3L
MAX_PARENTS <- 3L
cat('Unified CG-BN:',nrow(D),'segregants;',length(snps),
    'SNPs;',length(genes),'continuous genes\n')

# Stage 1: allocate at least one ORIGINAL target-gene association to every SNP.
# This preserves the eight selected loci while using a maximum of three
# links per SNP. Critically, associations NOT retained are BLACKLISTED, so
# the learned model cannot recreate the previous 18-edge S01 hub.
anchors <- p$selected_snps[,c('SNP','gene','p','fdr'),drop=FALSE]
if (anyDuplicated(anchors$gene)) stop('Non-unique anchor pathway genes')
if (!all(anchors$gene %in% p$candidates))
  stop('An anchor is not among the prespecified molecular candidates')
links <- p$selected_links
needed <- c('SNP','gene','p','fdr')
if (!all(needed %in% names(links)))
  stop('Selected eQTL links lack expected columns')
links <- links[is.finite(links$p),,drop=FALSE]
links <- links[order(links$p,links$SNP,links$gene),,drop=FALSE]

alloc <- data.frame(SNP=anchors$SNP,gene=anchors$gene,p=anchors$p,
                    fdr=anchors$fdr,source='anchor',stringsAsFactors=FALSE)
assigned <- alloc$gene
for (s in snps) {
  cand <- links[links$SNP==s & !(links$gene %in% assigned) &
                  links$gene %in% p$candidates,,drop=FALSE]
  cand <- cand[!duplicated(cand$gene),,drop=FALSE]
  nslots <- CAP - sum(alloc$SNP==s)
  if(nslots>0L && nrow(cand)>0L) {
    cand <- head(cand,nslots)
    alloc <- rbind(alloc,data.frame(SNP=cand$SNP,gene=cand$gene,
                  p=cand$p,fdr=cand$fdr,source='additional',stringsAsFactors=FALSE))
    assigned <- c(assigned,cand$gene)
  }
}
if (any(table(alloc$SNP)>CAP)) stop('SNP child cap violated')
if (anyDuplicated(alloc$gene)) stop('Gene assigned to more than one SNP')
alloc <- alloc[order(match(alloc$SNP,snps),alloc$p),,drop=FALSE]
write.csv(alloc,file.path(out,'retained_eqtl_links.csv'),row.names=FALSE)

# Save all discarded original links for biological audit.
ignored <- links[!paste(links$SNP,links$gene) %in%
                  paste(alloc$SNP,alloc$gene),,drop=FALSE]
write.csv(ignored,file.path(out,'excluded_eqtl_links.csv'),row.names=FALSE)
cat('Genetic whitelist:',nrow(alloc),'arcs (previously',nrow(p$selected_links),')\n')
print(data.frame(SNP=snps,retained=vapply(snps,function(s)sum(alloc$SNP==s),integer(1))),row.names=FALSE)

# Standard CLG constraints: SNPs are roots, ERG9 is a sink, genetic children
# restricted to retained targeted-eQTL links. Remaining molecular-to-molecular
# edges are scored by BIC-CG with at most 3 TOTAL parents per gene.
bl <- rbind(
  expand.grid(from=genes,to=snps,stringsAsFactors=FALSE),
  expand.grid(from=snps,to=snps,stringsAsFactors=FALSE),
  expand.grid(from=target,to=setdiff(genes,target),stringsAsFactors=FALSE)
)
bl <- bl[bl$from!=bl$to,,drop=FALSE]
wl <- unique(data.frame(from=alloc$SNP,to=alloc$gene,stringsAsFactors=FALSE))
other <- expand.grid(from=snps,to=genes,stringsAsFactors=FALSE)
other <- other[!paste(other$from,other$to) %in%
               paste(wl$from,wl$to),,drop=FALSE]
bl <- unique(rbind(bl,other))
if(any(paste(wl$from,wl$to) %in% paste(bl$from,bl$to)))
  stop('Whitelist/blacklist overlap')

set.seed(246810)
cat('Learning constrained unified DAG with BIC-CG...\n')
dag <- bnlearn::hc(D,score='bic-cg',maxp=MAX_PARENTS,
                   blacklist=bl,whitelist=wl)
arc <- as.data.frame(bnlearn::arcs(dag))
if(nrow(arc)==0L) stop('No arcs in learned graph')
genetic_arcs <- arc[arc$from %in% snps,,drop=FALSE]
if(nrow(genetic_arcs)!=nrow(wl)) stop('Learned genetic arc count does not match whitelist')
if(any(table(genetic_arcs$from)>CAP)) stop('Learned SNP outdegree exceeds cap')
write.csv(arc,file.path(out,'pruned_unified_cgbn_arcs.csv'),row.names=FALSE)
write.csv(genetic_arcs,file.path(out,'pruned_genetic_arcs.csv'),row.names=FALSE)
cat('Learned',nrow(arc),'total arcs and',nrow(genetic_arcs),
    'genetic arcs; max SNP outdegree',max(table(genetic_arcs$from)),'\n')
fit <- bnlearn::bn.fit(dag,D,method='mle-cg')
if(!bnlearn::identifiable(fit))
  stop('CG-BN parameters not identifiable; inspect local parent counts')
saveRDS(list(dag=dag,fit=fit,panel=p,retained_links=alloc),
        file.path(out,'fitted_pruned_unified_cgbn.rds'))

# Export DOT for reproducible publication rendering with Graphviz.
# The gold nodes in this structural network are candidate pathway genes,
# NOT yet selected optimization winners.
dot <- c('digraph CG_BN {','  rankdir=LR;','  overlap=false;',
         '  node [fontname="Helvetica"];')
for (s in snps) dot <- c(dot,sprintf('  "%s" [shape=box,style=filled,fillcolor="lightgray"];',s))
for (v in genes) {
  color <- if (v==target) 'palegreen' else 'white'
  shape <- if (v==target) 'doublecircle' else 'ellipse'
  dot <- c(dot,sprintf('  "%s" [shape=%s,style=filled,fillcolor="%s"];',v,shape,color))
}
for (i in seq_len(nrow(arc))) dot <- c(dot,sprintf('  "%s" -> "%s";',arc$from[i],arc$to[i]))
writeLines(c(dot,'}'),file.path(out,'pruned_unified_cgbn.dot'))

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
# D-connection is tested GIVEN the genotype markers because the subsequent
# optimization conditions on a complete multilocus genotype profile.
# A node d-separated from ERG9 by these SNPs cannot affect the ERG9 posterior
# through observational evidence in this fitted DAG.
# An ancestor flag is also reported, but not imposed: non-ancestors can
# remain informative through open fork paths. Inferred arrows are not causal.
anc <- bnlearn::ancestors(dag,target)
cs <- data.frame(gene=p$candidates,
                 is_ancestor=p$candidates %in% anc,
                 d_connected_given_snps=vapply(p$candidates,function(v)
                   !bnlearn::dsep(dag,v,target,z=snps),logical(1)),
                 stringsAsFactors=FALSE)
# For a SINGLE evidence variable, d-connection given SNPs is the correct
# graphical relevance test. For PAIRS, however, observing one molecular node
# can open a collider path for the other. We therefore separately test
# pairwise conditional d-connection rather than exclude every marginally
# d-separated node from the pair search. This avoids missing suppressor pairs.
cs$eligible_single <- cs$d_connected_given_snps
single <- cs$gene[cs$eligible_single]
if (!length(single))
  stop('No single molecular nodes d-connected to target given SNPs.')
allpairs <- if (length(p$candidates)>=2L)
  combn(p$candidates,2,simplify=FALSE) else list()
pair_audit <- if(length(allpairs)) do.call(rbind,lapply(allpairs,function(v) {
  a <- v[1]; b <- v[2]
  da <- !bnlearn::dsep(dag,a,target,z=c(snps,b))
  db <- !bnlearn::dsep(dag,b,target,z=c(snps,a))
  data.frame(gene1=a,gene2=b,
             gene1_dconnected_given_other=da,
             gene2_dconnected_given_other=db,
             eligible=(a %in% single || b %in% single) && (da || db))
})) else data.frame(gene1=character(),gene2=character(),
                   gene1_dconnected_given_other=logical(),
                   gene2_dconnected_given_other=logical(),eligible=logical())
pairs <- allpairs[pair_audit$eligible]
cs$eligible_in_pair <- vapply(cs$gene,function(v)
  any(pair_audit$eligible &
      (pair_audit$gene1==v | pair_audit$gene2==v)),logical(1))
cs$reason <- ifelse(cs$eligible_single,'d-connected given SNPs',
             ifelse(cs$eligible_in_pair,'can contribute jointly',
                    'd-separated for all eligible one/two-node evidence sets'))
write.csv(cs,file.path(out,'evidence_candidate_audit.csv'),row.names=FALSE)
write.csv(pair_audit,file.path(out,'evidence_pair_audit.csv'),row.names=FALSE)
cat('Molecular candidates:',nrow(cs),
    '; eligible singly:',length(single),
    '; eligible pairs:',length(pairs),'\n')
cat('Among singly eligible, ERG9 ancestors:',
    sum(cs$is_ancestor & cs$eligible_single),'\n')
sets <- c(as.list(single),pairs)
if (!length(sets)) stop('No eligible evidence subsets')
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
    bx <- rr[rr$k==budget,,drop=FALSE]
    if (!nrow(bx)) next
    summary[[length(summary)+1L]] <- bx[1,,drop=FALSE]
  }
}
rankings <- do.call(rbind,all); rownames(rankings)<-NULL
best <- do.call(rbind,summary); rownames(best)<-NULL
write.csv(rankings,file.path(out,'unified_evidence_rankings.csv'),row.names=FALSE)
write.csv(best,file.path(out,'unified_best_configs.csv'),row.names=FALSE)
write.csv(data.frame(target=target,threshold=threshold,radius=radius,
                     n_samples=nrow(D),n_snps=length(snps),n_genes=length(genes),
                     n_arcs=nrow(arc),n_genetic_arcs=sum(arc$from %in% snps),
                     n_eligible_single=length(single),n_eligible_pairs=length(pairs),
                     n_profiles=length(profiles)),
          file.path(out,'unified_model_audit.csv'),row.names=FALSE)
cat('\nBest evidence configurations:\n')
print(best[,c('profile_id','profile_n','k','subset','optimized_probability','baseline_probability')],
      row.names=FALSE)
cat('Saved all files to',out,'\n')
cat('Reminder: these are observational evidence configurations, not do-interventions.\n')
