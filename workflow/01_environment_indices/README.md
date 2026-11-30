# Environmental axes and indices

**Inputs:** Raw metadata covariates, 57-row MHI calibration, fixed HI CLR calibration and the field workbook.

**Analysis:** `build_indices.py` recalculates environmental PCA, MHI and HI; `environment.py` reconstructs field quantities; the R field models retain plot/core structure.

**Outputs:** Recalculated `metadata.csv`, loadings, calibration values, field summaries and model tables. Figure 1; S2 and S8A.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
python run_analysis.py --inputs data/inputs.json --out local_runs/01_environment_indices --sections 00,01
```

To append only this module to an existing completed set of prerequisites, use `--sections 01 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.
