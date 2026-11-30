# Diversity and community structure

**Inputs:** Taxon counts, complete KO/PFAM matrices, recalculated metadata and field means.

**Analysis:** `community.py` calculates diversity, restricted community tests, ordination, reference coverage/distances and chemical associations. Functional and taxonomic quantities share one implementation and correction family. `screen_taxa.R` is called only for optional TITAN2.

**Outputs:** Figures 2, 5, S1; tables S3, S4, S6 and S7. The full display map separates shared functional quantities.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
python run_analysis.py --inputs data/inputs.json --out local_runs/03_taxonomic_structure --sections 00,01,03
```

To append only this module to an existing completed set of prerequisites, use `--sections 03 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.
