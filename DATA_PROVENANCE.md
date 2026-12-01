# Data and model provenance

The yeast application uses the publicly published BY×RM yeast segregant data reported in:

Albert FW, Bloom JS, Siegel J, Day L, Kruglyak L. 2018. Genetics of trans-regulatory variation in gene expression. *eLife* 7:e35471. DOI: https://doi.org/10.7554/eLife.35471

Original data and processing code: https://github.com/joshsbloom/eQTL_BYxRM (the upstream repository currently displays an MIT license). Please check the exact upstream data file terms before public redistribution of the derived fitted model.

## Bundled fitted object

`data/fitted_pruned_unified_cgbn.rds` was produced by the manuscript's `08_prune_and_optimize_cgbn.R` run and contains:

- `dag`: learned constrained directed acyclic graph;
- `fit`: fitted conditional Gaussian BN parameters;
- `panel`: **derived 1,012-segregant individual-level genotype and expression matrix** plus selected SNP and candidate gene metadata;
- `retained_links`: required SNP→gene anchors.

It is **not only model coefficients**. Public distribution of the file also distributes derived observational data from the published yeast dataset. The MIT license in this repository applies to the standalone code, not automatically to the original data creators' rights. Confirm redistribution attribution and permitted terms before publishing the RDS. If there is uncertainty, use a private repository until cleared, or remove the RDS and supply instructions for rebuilding it from the original upstream data.

## Scope of reproduction

The `Getting_Started_Yeast.R` example validates downstream inference **from the saved constrained fitted model**. The upstream scripts 06–08 are provided for provenance, but their raw data prerequisites and preceding preprocessing scripts are not bundled here. The original manuscript simulations are not included in this release candidate.
