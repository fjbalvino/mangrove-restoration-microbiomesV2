# Environmental annotation and module enrichment

**Inputs:** New gene models, selected gene annotation sets and fixed KEGG/PFAM references.

**Analysis:** `enrichment.R` calculates signed overrepresentation and module tests, then the stricter gene-threshold and single-KO sensitivities. Gene universes are restricted to usable annotated tests. Figure 3B uses the three lowest primary enrichment q values among negative nutrient–sulfide contrasts retained at gene q ≤ 0.05. This descriptive rule is applied to the complete calculated family.

**Outputs:** `enrichment/`, `enrichment_single_KO/`, numerical source tables; Figure 3B and S8E–F.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/09_environment_enrichment --sections 00,01,02,06,09
```

To append only this module to an existing completed set of prerequisites, use `--sections 09 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.
