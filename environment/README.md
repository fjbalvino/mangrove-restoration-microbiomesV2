# Runtime

The execution audit used Python 3.12, the exact Python dependencies in `requirements.txt`, and R 4.5.0 on Debian 13. R package versions are recorded in `validated_R_packages.json`. Output folders retain R session information and numerical logs.

Use an existing R installation where possible. `Rscript install_R.R` installs only missing packages; it does not silently upgrade packages already installed. Compiled R dependencies may require the usual compiler, BLAS/LAPACK and system development libraries. The workflow never installs software while calculating scientific results.

The full run requires both Python and R. On the execution host R was installed in an isolated directory from Debian packages; no model was substituted with a different statistical method because a dependency was missing. Two portability fixes are recorded in `config/upstream_sources.json` and `docs/REPRODUCTION_AUDIT.md`.

Random seeds are embedded in the original producers. Sample ordering also matters for sampled permutations: community calculations sort by locality, `lat_block` and depth, while the stage bootstrap sorts by plot identifier and depth. BLAS threads are fixed at one. The 99,999-draw stage tests can use multiple independent workers without changing their random weights.

Do not relax numerical acceptance thresholds merely to accommodate a different R version. The independent gene validator reruns finite-difference boundary cases with explicit stable derivatives and preserves the original tolerances.
