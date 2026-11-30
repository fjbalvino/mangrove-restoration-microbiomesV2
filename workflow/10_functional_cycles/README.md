# Five-cycle analysis

**Inputs:** KO quantification variants, annotation patterns, 76-marker reference, curated cycle membership and metadata.

**Analysis:** `normalize_panel.py` constructs eligibility, normalization and component presence; `paired_cycles.py` tests paired depth and local reference contrasts; `stage_models.py` fits stage/depth models under all five variants.

**Outputs:** Five normalized matrices, full paired/stage test families; Figure 4, S2–S3 and S5/S7/S9.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
python run_analysis.py --inputs data/inputs.json --out local_runs/10_functional_cycles --sections 00,01,10
```

To append only this module to an existing completed set of prerequisites, use `--sections 10 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.
