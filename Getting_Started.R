# Run from the InverseProbabilisticReasoning directory in a standard R console:
# setwd('/path/to/InverseProbabilisticReasoning')
# source('Getting_Started.R')
if (!requireNamespace('bnlearn',quietly=TRUE)) stop('Install bnlearn: install.packages("bnlearn")')
source('R/conditional_moments.R')
source('R/graphical_screening.R')
source('R/optimize_evidence.R')
source('R/inverse_reasoning.R')
source('examples/01_toy_example.R')
