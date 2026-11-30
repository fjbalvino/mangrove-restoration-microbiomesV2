# Sample identity and complete profiles

**Inputs:** Sample metadata, taxonomic counts, KO/PFAM matrices and per-sample gene file inventory.

**Analysis:** `preflight.py` validates unique IDs, 51 samples, 17 complete 5/20/40 cm plots and consistent locality/stage.

**Outputs:** `source_data/sample_design.tsv`; Table 1 and S1 are rendered by 08.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
python run_analysis.py --inputs data/inputs.json --out local_runs/00_preflight --sections 00
```

To append only this module to an existing completed set of prerequisites, use `--sections 00 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.
