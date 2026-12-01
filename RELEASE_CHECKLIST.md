# GitHub publication checklist

- [ ] Choose the final GitHub account/organization and repository name (suggested: `InverseProbabilisticReasoning`).
- [ ] Verify ownership/attribution and upstream BY×RM data redistribution rights for `data/fitted_pruned_unified_cgbn.rds`, which contains sample-level data; start with a **private** repository if not yet cleared.
- [ ] In a fresh base R session, run `source('Getting_Started.R')`, `source('tests/test_core.R')`, and `source('Getting_Started_Yeast.R')`.
- [ ] Run `source('scripts/record_versions.R')`; commit `software_versions.txt` after inspecting the output.
- [ ] Confirm GitHub Actions passes on the default branch, including the yeast model test.
- [ ] Add the actual repository URL to README and `CITATION.cff` (`repository-code:` field).
- [ ] Add full simulation reproduction scripts and their prerequisite documentation, or explicitly retain the current scope limitation.
- [ ] Tag the release after checks; use a stable tag such as `v0.1.0` only once ready.
- [ ] Optional: connect GitHub to Zenodo for an archival DOI, then add DOI to manuscript and citation metadata.
- [ ] Add the final Code Availability statement to the manuscript once the repository URL and release are available.

## Suggested manuscript Code Availability text (use after publishing)

> The inverse probabilistic reasoning implementation, examples, and scripts for reproducing the yeast analysis from the saved fitted conditional Gaussian Bayesian network are available at [permanent repository URL]. The implementation is standalone R code and does not modify BayesNetBP. [Include a release tag or DOI when available.] The complete simulation code is [provide separate location or specify availability accurately].
