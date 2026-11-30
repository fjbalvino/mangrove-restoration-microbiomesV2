# Software environment

The complete statistical workflow runs in R 4.5.3 on Linux. Exact tested package versions are recorded in `R_packages.json`; each execution also exports `sessionInfo.txt`. Models are stored in native RDS files.

```bash
Rscript environment/install_R.R
Rscript environment/check_syntax.R
Rscript tests/test_workflow.R
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --workers 2 --field-context data/field_context
```

The installer installs only missing packages and reports installed versions. It does not silently upgrade an existing environment. The version record describes the tested direct dependencies, not a transitive dependency lock. Use the recorded versions for numerical matching. Floating-point differences can occur between BLAS libraries and operating systems.

Randomization uses R's Mersenne–Twister generator, Inversion normal generator and Rejection sampling. The joint community tests reset seed 20261118 for each test. The cycle bootstrap resets seed 2026111701, draws 99,999 Rademacher vectors once, and uses the same draw matrix for all markers and variants. Equal sign patterns and their global negatives are collapsed with multiplicity weights; this preserves the sampled bootstrap exactly. Other analyses retain their seeds in their R scripts.

Allow at least 8 GB RAM for gene preparation; 16 GB is recommended for the complete run. Budget about 20 GB of free disk space for inputs, models and graphics. These are planning estimates. `--workers 2` controls the cycle workers; on Windows the same calculations run sequentially. Set the BLAS environment variables before starting R to avoid nested parallelism.

The optional change-point module requires `diptest` and **TITAN2 2.4.4**:

```bash
Rscript environment/install_R.R --titan
```

If another TITAN2 version is installed, the installer stops rather than replacing it. Install the study version in a separate R library. This optional module is outside the current manuscript's inferential workflow.
