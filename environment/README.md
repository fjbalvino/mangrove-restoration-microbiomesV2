# Software environment

The complete workflow was run with Python 3.12 and R 4.5.0 on Linux. Python package versions are pinned in `requirements.txt`; tested R versions are recorded in `R_packages.json`.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
Rscript environment/install_R.R
```

The R installer installs only missing packages and prints existing versions. It does not silently upgrade packages. The R version record describes the tested environment; it is not a complete transitive dependency lock. Use the recorded versions when matching numerical results across systems. Small floating-point differences can occur between BLAS and operating systems.

The optional change-point analysis also requires `diptest` and **TITAN2 2.4.4**:

```bash
Rscript environment/install_R.R --titan
```

If a different TITAN2 version is already installed, the installer stops with the detected version rather than replacing it. Use a separate R library to install 2.4.4 from the CRAN package archive.

Allow at least 8 GB RAM for gene preparation; 16 GB is recommended for the full run. Budget about 20 GB of free disk space for inputs, uncompressed model output and results. These are planning estimates, not enforced limits. `--workers 2` controls the cycle-model workers; BLAS threads are limited to one to avoid nested parallelism. The gene and bootstrap calculations dominate runtime; the optional 24 TITAN2 fits are additional work.

Do not run Python with `-O`: scientific assertions are part of the input/design checks.

```bash
python -m unittest discover -s tests -v
Rscript environment/check_syntax.R
```
