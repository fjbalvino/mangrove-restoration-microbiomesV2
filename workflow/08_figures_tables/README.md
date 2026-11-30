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

## Figure 4: direction and counting units

Both panels use green for lower values at 40 cm and orange for higher values at 40 cm, always relative to the paired 5 cm horizon. Colors do not encode measurement type.

Panel A displays one point per KO, at the median paired 40/5 cm ratio across plots. The axis is logarithmic but labelled as ratios: 0.5 is half as much, 1 is equal, and 2 is twice as much. Filled points pass the panel-wide Holm test; open points do not. Black ticks mark cycle medians. KOs shared across cycles appear in more than one row.

Panel B counts plots, not concentrations or effect magnitudes. Labels explicitly distinguish genetic markers and measured chemical concentrations. Marker directions are recalculated from `primary_normalized.tsv` and sample pairing; chemical directions from matched field means. The renderer also writes the per-plot values and directions (`Figure_4_plot_directions.tsv`), row counts (`vertical_direction_examples.tsv`), and the caption and alt text as text files. These are generated outputs, not repository inputs.
