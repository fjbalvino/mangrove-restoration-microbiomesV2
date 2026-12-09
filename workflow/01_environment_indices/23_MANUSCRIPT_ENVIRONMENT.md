# Compact environmental figure for the manuscript

The manuscript presentation reuses the completed `22_` analysis. It does not refit environmental tests, change the metadata or replace the historical taxonomic analyses.

```bash
python workflow/01_environment_indices/23_plot_environment_manuscript.py \
  --run /absolute/path/22_environment_PCA_YYYYMMDD_HHMMSS \
  --aesthetics workflow/01_environment_indices/22_aesthetics.json \
  --out local_runs/23_environment_manuscript_YYYYMMDD_HHMMSS
```

Panel A uses the 17 profile means after removal of locality means. It retains stage colors and locality shapes; all three depths are averaged within each point, so depth-specific sizes are not assigned to these aggregated observations. Diamonds are arithmetic centroids of the displayed profile scores, not model-based equal-locality marginal means.

For each stage, the ellipse is the fitted bivariate-normal 68% contour: `mean + covariance(ddof=1)` with squared Mahalanobis radius `chi2(df=2, probability=0.68) = -2*log(1-0.68)`. These are descriptive ellipses, not mean confidence or prediction regions. Four stages have only three profiles and Intermediate has five; covariance shape is consequently imprecise. The script checks nonsingularity and never uses ellipse overlap as a significance test.

All nine arrow vectors are correlations with the displayed PC1 and PC2, multiplied by the common factor 1.70. Label offsets do not move arrow endpoints. Panel B recomputes correlations for the same residualized PCA, including PC3. It must not reuse the original 51-horizon PCA correlations: locality adjustment changes the axes. Correlation color and arrow lengths are not percentages of variable contribution.

The script independently reconstructs the variable-score correlations, verifies locality residual means, and saves centroids, covariance matrices, ellipse geometry, vector coordinates and input hashes. PNG, PDF and SVG are produced locally. The underlying primary and secondary inferential results remain those documented in [22_ENVIRONMENT_PCA.md](22_ENVIRONMENT_PCA.md).

The environmental narrative occupies one Results subsection and one Methods subsection. Its two-panel figure precedes the taxonomic figure in the combined manuscript. Figure numbering is a document-level choice, not hard-coded into the image. Raw data, figures and manuscript text are not committed to the repository.
