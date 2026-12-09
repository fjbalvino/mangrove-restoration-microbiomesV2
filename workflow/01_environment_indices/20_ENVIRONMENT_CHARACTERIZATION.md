# Environmental characterization before the integrative figure

`20_characterize_environment.py` produces a descriptive review of the existing
environmental data and PCA definitions. It is a separate extension of module
01; it does not change manuscript models or taxonomic and functional matrices.

The input is the documented V2 data directory. Only `FILE_MANIFEST.tsv`,
`metadata/samples.csv`, `indices/MHI_calibration.csv`, the original field workbook
and the field plot mapping are needed. Their hashes are checked against the
fixed release before analysis. The script refuses existing output directories.

```bash
python workflow/01_environment_indices/20_characterize_environment.py \
  --inputs data \
  --out local_runs/20_characterize_environment_YYYYMMDD_HHMMSS
```

Python dependencies are NumPy, pandas, openpyxl and Matplotlib. The environment
used for verification is recorded in the accompanying requirements file.
Install those dependencies in a separate Python environment; this extension
does not install or upgrade packages during execution.

The script reproduces field conversion identities and plot-horizon means;
checks IDs, repeated depths, missing predictors and field/metadata agreement;
and calculates the five block PCA definitions, the global ECI PCA and the field
PCA defined in `build_indices.R` and `environment.R`. The global ECI excludes
SHDI, as in the existing implementation. Field nutrients use the existing
asinh transformation before the field PCA. Output loadings, fractions and
scores were checked against the unchanged upstream R `calculate_pca` function.
PCA sign equivalence is allowed for axes with numerically tied loadings.

Outputs include plot-level values, locality/depth medians and quartiles, paired
vertical directions, descriptive local-reference contrasts, stage-balanced
means as a composition sensitivity, PCA loadings/scores and PNG/PDF/SVG figures.
Raw field means are used for descriptive profiles; the canonical metadata are
used unchanged for block PCA and ECI reproduction. Small recorded rounding
differences in redox are written to a reconciliation table, not silently changed.

Nutrient display values are divided by their cohort median, retaining the
manuscript's unit/speciation caveat. Remotely sensed descriptors are summarized
once per plot, not as independent depth measurements. Extra environmental-only
reference plots enter the field PCA but are not added to metagenomic summaries.

These outputs are descriptive. They do not test restoration effects, estimate
metabolic rates or validate molecular markers. PCA scores are not a universal
health scale. Taxon-to-pathway attribution requires genomic links and is a
separate downstream task. The figures are analytical review material, not a
replacement for the manual sampling panel or the final integrative artwork.
