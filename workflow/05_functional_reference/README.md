# Functional composition and reference proximity

For the integrated article use [35–38](35_38_local_synthesis/README.md) and [39–40](39_40_shared_repertoire/README.md). The R section below preserves the earlier numbering.

**Inputs:** Corrected KO/PFAM count/RPK matrices and recalculated metadata.

**Analysis:** `05_01_composition_reference.R` calculates stage composition, dispersion, preprocessing sensitivities and reference-distance models. Joint community coordinates/core coverage are produced once by module 03.

**Outputs:** `functional_reference/602_composition_reference/`; S3D and additional reference-model output. Figure 2D, Figure 5, S4/S7 use shared module 03 quantities.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/05_functional_reference --sections 00,01,03,05
```

To append only this module to an existing completed set of prerequisites, use `--sections 05 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.

## Local reference synthesis

[Analyses 35–38](35_38_local_synthesis/README.md) form a separate Python workflow for the local comparisons in the working document. It uses all three depths of each profile together for permutation tests, with one sequenced conserved profile per locality. See the [input guide](35_38_local_synthesis/README_ES.md) and [display map](../../docs/MANUSCRIPT_WORKFLOW.md#local-reference-synthesis). The R module and its figure numbering are unchanged.
