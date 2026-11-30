# Manuscript figures and tables

**Inputs:** Numerical results produced by modules 00, 01, 03, 05, 06, 09 and 10.

**Analysis:** `render_figures.py` draws one or all figures. `build_tables.py` exports manuscript table sections. Neither script reads document text, captions or old result tables.

**Outputs:** Five main and three supplementary figures (600-dpi PNG/vector PDF); 26 TSV sections of Table 1 and S1–S9.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
python run_analysis.py --inputs data/inputs.json --out local_runs/08_figures_tables --sections all
```

To append only this module to an existing completed set of prerequisites, use `--sections 08 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.

Redraw one figure after its numerical analysis:

```bash
python workflow/08_figures_tables/render_figures.py --run local_runs/00_manuscript --figures Figure_1_environment
python workflow/08_figures_tables/build_tables.py --run local_runs/00_manuscript --require-complete
```

All figure names are listed in the display map. Selected terms/markers are identified by their biological IDs; values are obtained from computed tables and missing selections raise an error.
