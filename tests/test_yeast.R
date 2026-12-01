# Table 1 reproducibility checks using the packaged pruned fitted network.
# Run from the project root in a fresh base R console.
source('Getting_Started_Yeast.R')
stopifnot(all(as.matrix(matches[,-1L,drop=FALSE])))
cat('Yeast regression tests passed.\n')
