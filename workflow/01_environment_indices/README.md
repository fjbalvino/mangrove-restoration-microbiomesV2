# Environmental axes and indices

**Inputs:** Raw metadata covariates, 57-row MHI calibration, fixed HI CLR calibration and the field workbook.

**Analysis:** `build_indices.R` recalculates environmental PCA, MHI and HI. Salinity must match the original field means, and the ammoniacal-nitrogen assay is included once in the 19-variable PCA/MHI set; `environment.R` reconstructs field quantities; the R field models retain plot/core structure.

**Outputs:** Recalculated `metadata.csv`, loadings, calibration values, field summaries and model tables. Figure 1; S2 and S8A.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/01_environment_indices --sections 00,01
```

To append only this module to an existing completed set of prerequisites, use `--sections 01 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.

## Descriptive environmental characterization

For the environmental profiles and PCA review preceding an integrative figure,
use the separate [descriptive extension](20_ENVIRONMENT_CHARACTERIZATION.md).
It preserves the original inferential models and produces local review outputs
from verified inputs; no data or figures are stored in the repository.

## Current metadata for new analyses

Use the single reviewed `metadata_restauracion_manglares.csv` and validate it with
[`metadata_current.py`](metadata_current.py). See the
[canonical metadata guide](21_CANONICAL_METADATA.md) for the correction record,
measurement levels and rebuild commands. The frozen reproduction workflow above
remains historical; its generated metadata is not a competing current source.


## PCA and restoration-stage inference from the current metadata

Use the [environmental PCA extension](22_ENVIRONMENT_PCA.md) to separate locality
and stage associations while respecting the 17 plots and three repeated depths.
It retains pH, uses nine sediment variables and a separate landscape/inundation
domain, preserves V2 aesthetics and validates restricted permutation tests
independently. This is a new analysis; it does not overwrite historical results.


## Compact environmental manuscript section

The [manuscript figure and section guide](23_MANUSCRIPT_ENVIRONMENT.md) documents
three complementary panels: unadjusted profile PCA grouped by locality,
locality-adjusted PCA grouped by restoration stage, and the matching adjusted
variable–axis correlations. The code adds descriptive centroids and ellipses,
retains V2 aesthetics, and preserves all inference from extension 22.
