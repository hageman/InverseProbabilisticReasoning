# 06_select_pathway_eqtl.R
# Targeted eQTL scan: 21 PREDEFINED sterol pathway genes vs all BYxRM markers.
# NOT a genome-wide transcriptome eQTL analysis; SNP selection remains exploratory.
# Run from the existing CG_BN_Yeast_RealData project root in classic R.
# Inputs: data/counts.RData, results/yeast_pathway_panel.rds
# Outputs are NEW files under results/multisnp/; no prior files overwritten.

options(stringsAsFactors=FALSE)
dir.create('results/multisnp', recursive=TRUE, showWarnings=FALSE)
if (!file.exists('results/yeast_pathway_panel.rds')) stop('Run 03_prepare_pathway_panel.R first')
if (!file.exists('data/counts.RData')) stop('Missing data/counts.RData (already downloaded by script 01)')
p <- readRDS('results/yeast_pathway_panel.rds')
expr <- p$data[,p$candidates,drop=FALSE]  # exclude ERG9 from SNP selection!
ids <- rownames(expr)
if (is.null(ids) || anyDuplicated(ids)) stop('Sample IDs missing or duplicated')

e <- new.env(parent=baseenv()); load('data/counts.RData',envir=e)
if (!exists('counts',envir=e,inherits=FALSE)) stop('Missing counts object in counts.RData')
G <- get('counts',envir=e)$gdata
if (is.null(rownames(G))) stop('Genotype matrix has no sample IDs')
idx <- match(ids,rownames(G))
if (anyNA(idx)) stop('Could not match all expression samples to genotype samples')
G <- G[idx,,drop=FALSE]; rownames(G)<-ids
Y <- as.matrix(expr)
if (any(!is.finite(Y))) stop('Missing/nonfinite expression values; check panel')
if (!is.numeric(G)) stop('Genotype matrix is not numeric; inspect counts$gdata')
cat('Matched',nrow(G),'samples;',ncol(G),'markers;',ncol(Y),'pathway traits.\n')

# Complete-genotype markers only in this first study: makes correlation test
# and LD checking transparent. Non-biallelic or nearly monomorphic markers drop.
keep <- colSums(is.finite(G)) == nrow(G)
G <- G[,keep,drop=FALSE]
gmu <- colMeans(G)
gss <- colSums(G^2)-nrow(G)*gmu^2
keep2 <- gss > 1e-6 & apply(G,2,function(z) min(table(z)) >= 20L)
G <- G[,keep2,drop=FALSE]
gmu <- gmu[keep2]; gss <- gss[keep2]
cat('After genotype QC:',ncol(G),'markers\n')
if (ncol(G) < 20) stop('Too few markers after QC')

# Matrix-vectorized marginal correlations and two-sided tests; do NOT use ERG9.
# Regressions are exploratory univariate eQTL association tests; cis/trans not assumed.
Yz <- scale(Y,center=TRUE,scale=TRUE)
n <- nrow(Y)
chunk <- 1500L
parts <- vector('list',ceiling(ncol(G)/chunk))
for (i in seq_along(parts)) {
  ii <- seq.int((i-1L)*chunk+1L,min(i*chunk,ncol(G)))
  X <- sweep(G[,ii,drop=FALSE],2,gmu[ii],'-')
  r <- crossprod(X,Yz)/sqrt(outer(gss[ii],rep(n-1,ncol(Y))))
  r <- pmax(-0.999999,pmin(0.999999,r))
  stat <- abs(r)*sqrt((n-2)/pmax(1e-12,1-r*r))
  pv <- 2*pt(-stat,df=n-2)
  parts[[i]] <- data.frame(marker=rep(colnames(G)[ii],times=ncol(Y)),
                            gene=rep(colnames(Y),each=length(ii)),
                            r=as.vector(r),p=as.vector(pv))
  cat(sprintf('eQTL scan: %d / %d markers\n',max(ii),ncol(G)))
}
hits <- do.call(rbind,parts)
rm(parts,Yz)
hits$fdr <- p.adjust(hits$p,method='BH')  # across all marker x pathway-gene tests
hits <- hits[order(hits$p,-abs(hits$r)),,drop=FALSE]
rownames(hits)<-NULL
write.csv(head(hits,2000L),'results/multisnp/pathway_eqtl_top2000.csv',row.names=FALSE)

# Select independent genome loci. At least 50 kb apart on same chromosome;
# additionally reject pairs with genotype r^2 >= 0.8 regardless of chromosome.
# If fewer than eight FDR<0.05 loci, retain fewer rather than silently add weak hits.
N_MARKERS <- 8L
FDR_MAX <- 0.05
MIN_BP <- 50000L
LD_R2_MAX <- 0.80
parse_locus <- function(s) {
  x <- strsplit(s,':',fixed=TRUE)[[1]]
  chr <- if (length(x)>=2) x[1] else NA_character_
  pos <- if (length(x)>=2) suppressWarnings(as.numeric(sub('_.*$','',x[2]))) else NA_real_
  c(chr=chr,pos=pos)
}
short <- hits[hits$fdr <= FDR_MAX, ,drop=FALSE]
cat('FDR-significant marker-gene associations:',nrow(short),'\n')
if (!nrow(short)) stop('No significant pathway eQTL. Relax threshold explicitly; do not fabricate SNPs.')
# One entry per marker, based on its strongest PATHWAY-GENE association.
short <- short[!duplicated(short$marker),,drop=FALSE]
chosen <- list()
for (i in seq_len(nrow(short))) {
  z <- short[i,,drop=FALSE]; marker <- z$marker
  loc <- parse_locus(marker); skip <- FALSE
  if (length(chosen)) for (old in chosen) {
    oloc <- parse_locus(old$marker)
    if (!is.na(loc['chr']) && !is.na(oloc['chr']) && loc['chr']==oloc['chr'] &&
        is.finite(as.numeric(loc['pos'])) && is.finite(as.numeric(oloc['pos'])) &&
        abs(as.numeric(loc['pos'])-as.numeric(oloc['pos'])) < MIN_BP) {skip<-TRUE;break}
    ld <- suppressWarnings(cor(G[,marker],G[,old$marker])^2)
    if (is.finite(ld) && ld >= LD_R2_MAX) {skip<-TRUE;break}
  }
  # Favor distinct gene anchors so every selected SNP has a demonstrable
  # pathway association; linked SNPs for the same gene are not necessary here.
  if (length(chosen) && z$gene %in% vapply(chosen,function(a) a$gene,character(1))) next
  if (skip) next
  chosen[[length(chosen)+1L]] <- z
  if (length(chosen)>=N_MARKERS) break
}
if (length(chosen)<2) stop('Fewer than two independent significant loci. Inspect pathway_eqtl_top2000.csv.')
selected <- do.call(rbind,chosen)
selected$SNP <- sprintf('S%02d',seq_len(nrow(selected)))
selected$chromosome <- vapply(selected$marker,function(s) parse_locus(s)['chr'],character(1))
selected$position <- as.numeric(vapply(selected$marker,function(s) parse_locus(s)['pos'],character(1)))
selected <- selected[,c('SNP','marker','chromosome','position','gene','r','p','fdr')]
write.csv(selected,'results/multisnp/selected_snps.csv',row.names=FALSE)

# Record every measured pathway gene's best selected locus, if it passes FDR.
links <- hits[hits$marker %in% selected$marker & hits$fdr <= FDR_MAX,,drop=FALSE]
links <- links[order(links$gene,links$p),,drop=FALSE]
links <- links[!duplicated(links$gene),,drop=FALSE]
links$SNP <- selected$SNP[match(links$marker,selected$marker)]
write.csv(links[,c('SNP','gene','r','p','fdr')],
          'results/multisnp/selected_snp_gene_links.csv',row.names=FALSE)

# Construct factors with original biallelic allele codes, no arbitrary G-1 / G+1.
D <- as.data.frame(Y)
for (i in seq_len(nrow(selected))) {
  v <- G[,selected$marker[i]]
  lev <- sort(unique(as.character(v)))
  if (length(lev)!=2L) stop('Selected marker not biallelic: ',selected$marker[i])
  D[[selected$SNP[i]]] <- factor(as.character(v),levels=lev)
}
# Restore target ERG9 from same carefully aligned pathway panel.
D[[p$target]] <- p$data[ids,p$target]
stopifnot(nrow(D)==length(ids),identical(rownames(D),ids))
saveRDS(list(data=D, target=p$target,candidates=p$candidates,
             selected_snps=selected, selected_links=links,
             n=nrow(D),source='Albert et al. BYxRM yeast eQTL; targeted scan'),
        'results/multisnp/multisnp_panel.rds')
cat('\nSelected',nrow(selected),'independent SNPs; linked pathway genes:',nrow(links),'\n')
print(selected,row.names=FALSE)
cat('Saved: results/multisnp/multisnp_panel.rds\n')
