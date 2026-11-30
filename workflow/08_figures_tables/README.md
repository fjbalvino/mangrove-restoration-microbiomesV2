# Manuscript figures and tables

**Inputs:** Numerical results produced by modules 00, 01, 03, 05, 06, 09 and 10.

**Analysis:** `render_figures.py` draws one or all figures. `build_tables.py` exports manuscript table sections. Neither script reads document text, captions or old result tables.

**Outputs:** Five main and three analytical supplementary figures (S6–S8) (600-dpi PNG/vector PDF); 28 TSV sections of Table 1 and S1–S10.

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

## Figure 5: expected direction and observed reference contrasts

The upper dashed profile is an unscaled conceptual guide to the hypothesis of progressive convergence. Its drawing coordinates are separate from the data: they are not fitted values, numerical predictions, or observations and are never used in analysis.

The nine observed panels retain the plot-level KO Aitchison distances. For each locality and depth, the renderer subtracts the degraded-to-conserved distance from each plot-to-conserved distance. Zero is the degraded baseline; negative values indicate closer proximity to conserved than that baseline, and positive values indicate greater distance. A negative contrast does not imply equivalence to conserved conditions. Points are plots and black ticks are stage means; the cross-sectional stage comparisons do not follow plots through time.

The renderer exports every observed distance, baseline and contrast to `Figure_5_plot_contrasts.tsv`. It generates the caption from the numerical outputs, including the exact-test result in `global_reference_contrasts.tsv`. The PNG and vector PDF include the same conceptual guide and reading key.

## Field context (Figures S1–S5)

`render_field_context.py --input data/field_context --out RUN/figures` composes the original map and field photographs with Python. It preserves photographic content and removes only the phone-interface margins from sampling images through an explicit rectangular crop. Outputs use 600-dpi PNG and PDF; embedded source photographs retain their native optical resolution. Source credits appear in the manuscript captions.
