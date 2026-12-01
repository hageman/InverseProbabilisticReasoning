# D-separation is evaluated conditional on the SAME fixed genotype set.
# For a set S, Y independent of S given G iff Y independent of each member given G.
screen_evidence <- function(dag, target, candidates, genotype_nodes=character(), max_subset=2L) {
  if (!requireNamespace('bnlearn', quietly=TRUE)) stop('Install bnlearn first.')
  if (!inherits(dag,'bn')) stop('dag must be a bnlearn bn object.')
  if (!target %in% bnlearn::nodes(dag)) stop('Unknown target node.')
  if (anyDuplicated(candidates) || anyNA(candidates) ||
      !all(candidates %in% bnlearn::nodes(dag)) || target %in% candidates)
    stop('Invalid candidates.')
  if (!all(genotype_nodes %in% bnlearn::nodes(dag))) stop('Unknown genotype nodes.')
  max_subset <- as.integer(max_subset)
  if (length(max_subset)!=1L || is.na(max_subset) || max_subset<1L || max_subset>2L)
    stop('This release supports max_subset of 1 or 2.')
  connected <- vapply(candidates, function(v)
    !bnlearn::dsep(dag, x=v, y=target, z=genotype_nodes), logical(1))
  all_sets <- lapply(candidates, function(v) v)
  if (max_subset==2L && length(candidates)>=2L)
    all_sets <- c(all_sets, combn(candidates,2L,simplify=FALSE))
  kept <- vapply(all_sets,function(S) any(connected[S]),logical(1))
  list(sets=all_sets[kept], excluded=all_sets[!kept], connected=connected,
       eligible_single=sum(connected), total=length(all_sets))
}
