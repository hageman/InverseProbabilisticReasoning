# Yeast analysis provenance

The manuscript's GP1–GP3 values came from the **constrained refit** in `08_prune_and_optimize_cgbn.R`, not the earlier model in `07_fit_unified_cgbn.R`. The step 08 script selects up to three eQTL-screened outgoing marker-to-gene links per marker (preserving one primary association), prohibits other marker-to-gene links, relearns the network using `bnlearn::hc(score='bic-cg', maxp=3)` and refits parameters using `bn.fit(method='mle-cg')`. The resulting saved network has 8 discrete SNPs, 22 continuous genes, 62 directed edges and 11 SNP-to-gene arcs.

- `06_select_pathway_eqtl.R` tests associations among 21 predefined pathway genes (not ERG9) and available genotypes, with BH FDR <=0.05, physical-distance exclusion <50kb on the same chromosome, LD r^2 >=0.8, and a maximum of 8 markers.
- `07_fit_unified_cgbn.R` fits an **earlier** version and is retained solely for provenance. **Do not use its fitted_unified_cgbn.rds to reproduce Table 1.**
- `08_prune_and_optimize_cgbn.R` makes the constrained refit actually used in Table 1. Run this only in the original yeast working project with its source data and prerequisites; it saves to `results/multisnp_pruned/`.
- `../../data/fitted_pruned_unified_cgbn.rds` is the saved model used by `Getting_Started_Yeast.R` without re-fitting.
- `outputs/manuscript_pruned_best_configs.csv` records the original script's best configurations. Additional audit outputs record the network arcs and marker links.

The `Getting_Started_Yeast.R` script tests the saved model using the independently sourceable inverse-reasoning functions. It checks the gene pair, optimized expression values, baseline and optimized probabilities, group sizes, and constraint feasibility against manuscript Table 1, to three decimal places. This is a **reproduction from a saved fitted network**, not an independent rerun of source-data preprocessing and structure learning. The complete yeast pipeline requires the original counts/expression inputs. Model-data redistribution and the underlying dataset license should be checked before a public repository release.
