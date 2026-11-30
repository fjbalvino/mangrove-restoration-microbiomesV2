# Functional composition and reference proximity

**Inputs:** Corrected KO/PFAM count/RPK matrices and recalculated metadata.

**Analysis:** `05_01_composition_reference.R` calculates stage composition, dispersion, preprocessing sensitivities and reference-distance models. Joint community coordinates/core coverage are produced once by module 03.

**Outputs:** `functional_reference/602_composition_reference/`; S3D and additional reference-model output. Figure 2D, Figure 5, S4/S7 use shared module 03 quantities.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
python run_analysis.py --inputs data/inputs.json --out local_runs/05_functional_reference --sections 00,01,03,05
```

To append only this module to an existing completed set of prerequisites, use `--sections 05 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.
