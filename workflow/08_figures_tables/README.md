# Manuscript figures and tables

Use [41_ggplot](41_ggplot/README.md) for the integrated article figures 1–5 and S11–S12. The description below covers the earlier R release.

**Inputs:** Numerical results produced by modules 00, 01, 03, 05, 06, 09 and 10.

**Analysis:** `render_figures.R` draws one or all figures. `build_tables.R` exports manuscript table sections. Neither script reads document text, captions or old result tables.

**Outputs:** Five main and three analytical supplementary figures (S6–S8) (600-dpi PNG/vector PDF); 28 TSV sections of Table 1 and S1–S10.

From the repository root, run this module together with its prerequisites in a new output directory:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/08_figures_tables --sections all
```

To append only this module to an existing completed set of prerequisites, use `--sections 08 --resume` and the same output directory. Module 08 must follow all current manuscript calculations. See the [manuscript display map](../../docs/MANUSCRIPT_WORKFLOW.md) for exact figure dependencies.

Redraw one figure after its numerical analysis:

```bash
Rscript workflow/08_figures_tables/render_figures.R --run local_runs/00_manuscript --figures Figure_1_environment
Rscript workflow/08_figures_tables/build_tables.R --run local_runs/00_manuscript --require-complete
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

`render_field_context.R --input data/field_context --out RUN/figures` composes the original map and field photographs with R. It preserves photographic content and removes only the phone-interface margins from sampling images through an explicit rectangular crop. Outputs use 600-dpi PNG and PDF; embedded source photographs retain their native optical resolution. Source credits appear in the manuscript captions.

## Sampling-design layout for Figure 1

`render_figures.R` now renders the sampling design as panel A above environmental panels B–G. The existing figure name, `Figure_1_environment`, is retained, so both the full workflow and the single-figure command generate the integrated figure. The standard installer includes `maps` for the regional outline.

The helper also exports panel A on its own and can be invoked directly:

```bash
Rscript workflow/08_figures_tables/render_sampling_environment.R \
  local_runs/00_manuscript/source_data local_runs/00_manuscript/figures
```

The inputs are `sample_design.tsv` and `environment_51_plot_depth_means.tsv`. Plot allocation, locality coordinates, paired depths and all displayed values are calculated from these files. When present, the generated `tables/Table_1.tsv` is checked against the allocation reconstructed from metadata.

Panel A shows one circle per independent plot: 6 in Carmen, 6 in Cozumel and 5 in Tuxpan, each with three paired horizons. Colours consistently identify locality. The conserved-reference column is shaded. Map locations are mean coordinates of plots within each locality; coastline geometry comes from the `maps` world database. The depth diagram shows sampled sections (5–15, 20–30 and 40–50 cm), corresponding to nominal depths 5, 20 and 40 cm. Stage categories are spatial conditions and are not joined by a temporal arrow.

The six environmental panels are B–G and retain the existing coordinates, pairing, colours, normalization and median summaries. The renderer exports a generated caption, per-plot identities, allocation counts, locality coordinates, plotted environmental values and medians alongside 600-dpi PNG and vector PDF files. No manuscript text or previous figure is used as numerical input. The manuscript cites A for sampling design and B–G for environmental profiles; Table 1 retains the exact numerical allocation.

Executed with R 4.5.0, ggplot2 3.5.1, patchwork 1.3.0 and maps 3.4.2.1. The six environmental panels were compared with the existing R renderer: all plotted coordinates, groups and colours agreed across the three layers of each panel.

