# Gene associations with environmental gradients

**Inputs:** Reconstructed gene CLR, selected gene dictionary and recalculated predictors from modules 01/02.

**Analysis:** `read_based/fit_random_intercept.R` fits REML plot-random-intercept models and `read_based/summarize_models.R` calculates complete BH families. It always fits from numerical matrices.

**Outputs:** `gene_models/models/`, association summaries in `source_data/`; Figure 3A and S8B–D.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/06_gene_associations --sections 00,01,02,06
```

To append only this module to an existing completed set of prerequisites, use `--sections 06 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.
