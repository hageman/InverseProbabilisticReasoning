# Reproduce Table 1 of the GENETICS manuscript using a PREVIOUSLY FITTED yeast CG-BN.
# Run from the standalone InverseProbabilisticReasoning directory:
#   source('examples/02_yeast_example.R')
# This does not re-fit the network, scan markers, or modify any original project files.
# The fitted file is produced by the original scripts/08_prune_and_optimize_cgbn.R.

for (f in c('R/conditional_moments.R', 'R/graphical_screening.R',
            'R/optimize_evidence.R', 'R/inverse_reasoning.R')) {
  if (!file.exists(f)) stop('Run this script from the InverseProbabilisticReasoning root; missing ', f)
  source(f)
}

# Reproducible, fixed input: always use the constrained/refitted yeast model
# bundled with this repository. This deliberately ignores an old `yeast_file`
# variable left over from another R session.
yeast_file <- file.path('data','fitted_pruned_unified_cgbn.rds')
if (!file.exists(yeast_file)) stop('Fitted yeast network not found: ', yeast_file)
cat('\nUsing fitted model: ', normalizePath(yeast_file), '\n', sep='')
obj <- readRDS(yeast_file)
if (!all(c('dag','fit','panel') %in% names(obj)))
  stop('Fitted yeast model must contain dag, fit, and panel.')
p <- obj$panel
if (!all(c('data','target','candidates','selected_snps') %in% names(p)))
  stop('The fitted network does not contain the expected pathway panel.')
D <- p$data
snps <- as.character(p$selected_snps$SNP)
genes <- c(p$candidates,p$target)
if (length(snps)!=8L || length(p$candidates)!=21L || nrow(D)!=1012L)
  stop('Unexpected panel dimensions: expected 1012 segregants, 8 SNPs, 21 candidates.')
if (!all(c(snps,genes) %in% names(D))) stop('Required nodes absent from panel data.')

# IMPORTANT: the manuscript's yeast analysis uses a COMMON reference region.
# Conditional target probabilities still use genotype-specific network moments.
X <- D[,genes,drop=FALSE]
center <- colMeans(X)
Q <- stats::cov(X)
threshold <- unname(stats::quantile(D[[p$target]],probs=0.75))
if (abs(threshold-8.148)>0.01)
  warning('ERG9 75th percentile differs from manuscript value 8.148: ', threshold)

# Match the genotype-profile selection rule in 08_prune_and_optimize_cgbn.R.
profile_key <- apply(D[,snps,drop=FALSE],1L,
                     function(z) paste(as.character(z),collapse='|'))
tab <- sort(table(profile_key),decreasing=TRUE)
selected_profiles <- head(names(tab)[tab>=8L],3L)
if (length(selected_profiles)!=3L)
  stop('Fewer than 3 genotype profiles have at least eight segregants.')

# Gene symbols and benchmark values are printed in the manuscript's Table 1.
# Each expected pair and values are ordered as in that table.
bench <- data.frame(
  profile_id=c('GP1','GP2','GP3'), n=c(20L,18L,18L),
  gene1=c('YML126C','YML126C','YML126C'),
  gene2=c('YGL001C','YJL167W','YLR450W'),
  gene1_symbol=c('ERG13','ERG13','ERG13'),
  gene2_symbol=c('ERG26','ERG20','HMG2'),
  value1=c(8.765,8.833,8.804),
  value2=c(7.589,10.144,4.989),
  baseline=c(0.392,0.041,0.424),
  optimized=c(0.820,0.920,0.770),
  stringsAsFactors=FALSE)

results <- vector('list',3L)
report <- vector('list',3L)
for (i in seq_along(selected_profiles)) {
  pr <- selected_profiles[i]
  g <- strsplit(pr,'|',fixed=TRUE)[[1]]
  names(g) <- snps
  ans <- inverse_reasoning(
    fit=obj$fit, dag=obj$dag, target=p$target, threshold=threshold,
    candidates=p$candidates, genotype=g, max_subset=2L, radius=1.5,
    reference_mean=center, reference_cov=Q, screen=TRUE)
  results[[i]] <- ans
  # Table 1 specifically reports the BEST TWO-GENE configuration.
  pair_rows <- ans$ranking[ans$ranking$k==2L,,drop=FALSE]
  if (!nrow(pair_rows)) stop('No eligible two-gene sets for ', bench$profile_id[i])
  best_pair <- pair_rows[1L,,drop=FALSE]
  report[[i]] <- data.frame(
    profile=bench$profile_id[i], n=as.integer(tab[pr]),
    gene1=best_pair$gene1, gene2=best_pair$gene2,
    value1=best_pair$value1, value2=best_pair$value2,
    baseline=ans$baseline_probability,
    optimized=best_pair$optimized_probability,
    distance_squared=best_pair$distance_squared,
    stringsAsFactors=FALSE)
}
report <- do.call(rbind,report)
rownames(report) <- NULL
cat('\nReproduced GP1-GP3 two-gene configurations:\n')
print(report, row.names=FALSE, digits=7)

# Check the model against printed manuscript results (rounded to three decimals).
# Tolerance 0.00051 allows three-decimal rounding, not a meaningful discrepancy.
value_tol <- 0.00051
prob_tol <- 0.00051
matches <- data.frame(
  profile=bench$profile_id,
  sample_count=(report$n == bench$n),
  gene_pair=(report$gene1 == bench$gene1 & report$gene2 == bench$gene2),
  expression_values=(abs(report$value1-bench$value1)<=value_tol &
                     abs(report$value2-bench$value2)<=value_tol),
  baseline_probability=abs(report$baseline-bench$baseline)<=prob_tol,
  optimized_probability=abs(report$optimized-bench$optimized)<=prob_tol,
  feasibility=abs(report$distance_squared-1.5^2)<1e-5,
  stringsAsFactors=FALSE)
cat('\nChecks against printed manuscript Table 1:\n')
print(matches, row.names=FALSE)
if (all(as.matrix(matches[,-1L,drop=FALSE]))) {
  cat('\nPASS: all GP1-GP3 Table 1 checks match to reported precision.\n')
} else {
  cat('\nMISMATCH: At least one Table 1 check failed.\n',
      'Use the supplied data/fitted_pruned_unified_cgbn.rds for Table 1,\n',
      'not the unpruned fitted_unified_cgbn.rds.\n',
      sep='')
}
# No output files are written. Objects 'report', 'matches', and 'results'
# are available in the R console for further inspection.

if (!all(as.matrix(matches[,-1L,drop=FALSE])))
  stop('Yeast reproduction test failed; inspect checks above.', call.=FALSE)
