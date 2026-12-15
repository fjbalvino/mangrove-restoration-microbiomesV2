# Diversity and community structure

**Inputs:** Taxon counts, complete KO/PFAM matrices, recalculated metadata and field means.

**Analysis:** `community.R` calculates diversity, restricted community tests, ordination, reference coverage/distances and chemical associations. Functional and taxonomic quantities share one implementation and correction family. `screen_taxa.R` is called only for optional TITAN2.

**Outputs:** Figures 2, 5, S1; tables S3, S4, S6 and S7. The full display map separates shared functional quantities.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/03_taxonomic_structure --sections 00,01,03
```

To append only this module to an existing completed set of prerequisites, use `--sections 03 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.

## Current Kaiju–function comparison

The additive [script 26 workflow](26_taxonomy_function/README.md) generates the paired taxonomy–KO Figure 2 with canonical metadata, matched profile permutations, conditional depth partitions and independent numerical validation. It leaves this historical Kraken workflow unchanged. Read its analysis plan and scope limits before comparing layers.

## Local restoration gradients

[Analyses 31–34](31_34_local_gradients/README.md) compare MAG recruitment and Kaiju taxonomic assignments separately within nine locality and depth combinations. Each comparison uses the matched Conserved sample as a reference outside the four ordered stages. A five-stage sensitivity analysis is available alongside the main comparison. The [Spanish guide](31_34_local_gradients/README_ES.md) includes the one-command runner.

## Local profiles and functional composition

[Analyses 35–38](../05_functional_reference/35_38_local_synthesis/README.md) reuse the quantified Kaiju and MAG inputs to compare species, genomes, sediment chemistry and marker sets. The [supplementary renderer](../05_functional_reference/35_38_local_synthesis/supplementary_figures.py) draws the nine depth-matched community comparisons and the six examples in the working document. The figures in the original 31–34 report retain their own numbering.
