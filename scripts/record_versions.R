# Record the environment actually used to reproduce the paper results.
# Run from the repository root and inspect before committing to Git.
info <- capture.output(sessionInfo())
writeLines(info, 'software_versions.txt')
cat('Wrote software_versions.txt (inspect it before committing).\n')
