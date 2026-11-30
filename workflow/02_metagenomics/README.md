# Functional and gene matrix preparation

**Inputs:** Corrected KO/PFAM count/RPK matrices; full per-sample gene count/RPK exports and gene annotation dictionary.

**Analysis:** `prepare_functional.py` creates complete and composition-filtered matrices. `prepare_genes.py` filters the full gene catalogue, calculates full-catalogue CLR and selects variable genes.

**Outputs:** `functional_matrices/` and `gene_models/prepared/`. These feed 03, 05, 06, 09 and 10.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
python run_analysis.py --inputs data/inputs.json --out local_runs/02_metagenomics --sections 00,01,02
```

To append only this module to an existing completed set of prerequisites, use `--sections 02 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.

The composition filter (≥26 samples, ≥10 fractional fragments, nonzero variation) is distinct from the conserved-reference core. Gene selection uses occurrence ≥5, total fragments ≥10, and variance after CLR centering across the entire eligible catalogue. The selected subset is not recentered.

Upstream protein prediction/filtering, competitive read mapping and nucleotide-unit-to-KO/PFAM aggregation are not rerun here. Their corrected quantified matrices are the input boundary; the gene-association export cannot replace the missing nucleotide-unit membership data. See the [data dictionary](../../docs/DATA_DICTIONARY.md).
