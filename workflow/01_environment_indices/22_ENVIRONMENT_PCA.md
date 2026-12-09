# Environmental PCA and restoration-stage comparisons

This extension characterizes the 51 horizons in the **single current metadata** and tests differences among the 17 plots. It does not replace the historical manuscript reproduction or the Kraken/Kaiju workflows.

## Inputs and design

Supply `metadata_restauracion_manglares.csv` from the reviewed dataset and validate against `config/canonical_metadata.json`. Required SHA-256: `6658f8cff1358cd5e7d2842a5d6a9a0d52cb9cd7ce36e3beebe92f063ebc9b43`. There are 17 complete profiles with 5, 20 and 40 cm horizons: Carmen 6, Cozumel 6, Tuxpan 5. The five stages have 3, 3, 5, 3 and 3 plots. Most locality-by-stage cells have only one plot.

- Sediment PCA: temperature, salinity, pH, Eh, nitrite, nitrate, ammoniacal N (one assay), phosphate and sulfide. Five nutrient assays use `asinh(x / median_positive)`; all nine variables are then centered and scaled by sample SD across the 51 horizons. Negative Eh and observed zero assays are retained. Do not logarithmically transform pH again.
- Main sediment tests: average the transformed, standardized horizons within each plot, with equal depth weights and no second standardization. Inference uses all nine dimensions, not the displayed PCs.
- Landscape/inundation: ten remote-sensing/landscape fields and instantaneous inundation, standardized across 17 plots and analyzed separately. Repeated plot covariates are not independent horizon measurements.
- Integrated visualization: 20 plot-level fields with equal total inertia for physical (4), nutrient (5) and landscape/inundation (11) blocks. This is descriptive, not another primary test.
- Four `field_sup_*` chemical variables have observations for 15 plots; their correlations with profile PCA scores are supplementary. CC5 and CC6 remain missing. Inundation zeros are observed. No imputation.
- Coordinates, sequencing statistics, duplicated ammoniacal-N representation, historical HI/RBMA1 and derived environmental indices are not independent environmental variables.

## Inference

Partial RDA on Euclidean environmental geometry uses reduced-model residual permutations. Stage is conditioned on locality and plot residuals are permuted within locality. Locality is conditioned on stage and plot residuals are permuted within stage. Report **unique unadjusted R² relative to total plot-level variance**; this differs from partial R² and PCA explained variance.

The four primary tests (two effects in each domain) form one Holm family at alpha 0.05. Use 99,999 distinct nonidentity permutations, seeds 22001/22002. The initial fixed run used 9,999; one fixed extension to 99,999 was made for every test because exploratory variable q values were close to 0.05. Initial summaries are retained in the analysis package; no models or hypotheses changed and no further threshold-driven extensions were made.

Secondary depth-specific stage tests have their own Holm family of three. Exploratory univariate stage tests use BH across all 20 variables. A P-value difference between depths does not demonstrate an interaction. No confirmatory pairwise stage tests or stage-by-locality effects are claimed with this replication.

Diagnostics: spatial-median, bias-adjusted dispersion in nuisance-residualized space, with matching restricted permutations; leave-one-profile-out effect estimates. Sensitivity: whole-profile permutation of 51 horizons adjusted for locality and depth, raw or log1p solutes, and temperature omission. The additional temperature-omitted locality test addresses the locality/date confounding identified in the primary analysis and uses the same permutation matrix; it is a sensitivity result, not a new primary endpoint.

## Reproduce

Requires Python (NumPy, pandas, matplotlib) and R (`vegan`, `permute`). The analyzed run used R 4.5.0, vegan 2.6-10, permute 0.9-7, NumPy 2.3.5 and pandas 2.2.3. Full versions are written to the output.

From the repository root, choose a **new**, nonexistent output directory beginning with `22_`:

```bash
python workflow/01_environment_indices/22_prepare_environment.py \
  --metadata /absolute/path/metadata_restauracion_manglares.csv \
  --manifest config/canonical_metadata.json \
  --out local_runs/22_environment_PCA_YYYYMMDD_HHMMSS

Rscript workflow/01_environment_indices/22_test_environment.R \
  local_runs/22_environment_PCA_YYYYMMDD_HHMMSS 99999

python workflow/01_environment_indices/22_validate_environment.py \
  --out local_runs/22_environment_PCA_YYYYMMDD_HHMMSS \
  --metadata /absolute/path/metadata_restauracion_manglares.csv

python workflow/01_environment_indices/22_plot_environment.py \
  --run local_runs/22_environment_PCA_YYYYMMDD_HHMMSS \
  --aesthetics workflow/01_environment_indices/22_aesthetics.json
```

`22_prepare_environment.py` rejects an existing output directory. The R script rejects an output already marked as initiated. Resolve failed checks before restarting in a fresh directory. It never installs packages or overwrites the canonical metadata.

The Python validator independently reconstructs the transformed matrix and all 99,999 null F values for each primary test, checks blocking, F, R², P and Holm adjustment. R independently reconstructs the PCA scores and explained variance, allowing arbitrary axis-sign reversal.

## Figures and outputs

Six figure sets are written as PNG (350 dpi), PDF and SVG: sediment PC1/PC2 and locality-adjusted plot means; PC3; landscape and balanced integrated PCA; adjusted stage means; variable correlations; scree plot. Panels A and B of the main figure share the same scores and axes. Panel C uses a new PCA of locality-residualized plot means, with different variance denominators. The stage-test annotation comes from all nine dimensions.

The V2 style is preserved: stage red/orange/yellow/green/blue, Carmen circle, Cozumel square, Tuxpan triangle, increasing size at 5/20/40 cm. A separate locality-colored view uses the established V2 locality palette. Loadings are variable-axis correlations. No data-selected ellipses or post-hoc pairwise significance labels are added.

CSV outputs include transformations, scores, rotations, correlations, complete permutation matrices, null F values, primary/secondary/sensitivity tables, dispersion, adjusted means and influence diagnostics. RDS models and provenance are retained locally. Do not commit these data outputs or another metadata copy.

## Interpretation of the reviewed run

With 99,999 permutations, stage differences adjusted for locality were supported in sediment (F=2.6365, R²=0.3390, P=0.02807, Holm P=0.03240) and landscape/inundation (F=2.1415, R²=0.3255, P=0.01620, Holm P=0.03240). Locality differences adjusted for stage were supported in sediment (R²=0.3315, Holm P=0.00024) and landscape/inundation (R²=0.2832, Holm P=0.02688).

Sediment PC1/PC2 explain 49.75%/13.57%. PC1 contrasts nutrient/sulfide-rich, lower-Eh environments with the opposite end; pH is strongly associated with PC2. Locality differentiation persists without temperature (R²=0.2399, sensitivity P=0.01134). These are associations in the sampled plots and campaign, not causal effects of restoration or proof of degradation from salinity/Eh alone.

Secondary stage tests at 5/20/40 cm have Holm P=0.04488/0.04488/0.19545. Exploratory NDMI median has BH q=0.0486, salinity q=0.0518 and pH q=0.13056. The near-threshold variable findings should not be treated as a robust ranking or validated indicators; the collective environmental association is the main result.

## Method references

- vegan partial constrained-ordination permutation tests: https://vegandevs.github.io/vegan/reference/anova.cca.html
- permute restricted and whole-plot permutations: https://gavinsimpson.github.io/permute/articles/permutations.html
- vegan multivariate dispersion: https://vegandevs.github.io/vegan/reference/betadisper.html

Use the installed-version help for reproducibility; current online documentation may describe additional arguments not present in vegan 2.6-10.
