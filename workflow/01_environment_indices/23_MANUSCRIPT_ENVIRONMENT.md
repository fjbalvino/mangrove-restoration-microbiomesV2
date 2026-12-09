# Compact environmental figure for the manuscript

The three-panel presentation reuses the completed `22_` analysis. It does not refit tests, change the metadata or replace historical taxonomic analyses.

```bash
python workflow/01_environment_indices/23_plot_environment_manuscript.py \
  --run /absolute/path/22_environment_PCA_YYYYMMDD_HHMMSS \
  --aesthetics workflow/01_environment_indices/22_aesthetics.json \
  --out local_runs/23_environment_manuscript_YYYYMMDD_HHMMSS
```

## Panels and estimands

| Panel | Input geometry | Display |
|---|---|---|
| A | Nine environmental variables transformed and standardized across 51 horizons, then equally averaged over three depths within each of 17 profiles; **no locality residualization or second standardization** | PCA coloured by locality with the V2 locality palette, locality shapes, centroids and descriptive ellipses; Carmen 6, Cozumel 6, Tuxpan 5 profiles |
| B | The same 17 profile means after removal of locality means | PCA coloured by restoration stage with V2 stage colors and locality shapes; stage centroids, descriptive ellipses and nine variable-correlation vectors |
| C | Variable–axis correlations for the locality-adjusted PCA in **B only** | Heatmap for PC1–PC3, recalculated in the matching geometry |

Panel A retains locality differences; residualizing locality here would remove the very pattern it is intended to show. It is not adjusted for stage. The reported inferential locality test comes from analysis 22 and **does** condition on stage. Panel A explains 50.90% and 16.50% of total profile variance on PC1/PC2; panel B explains 55.64% and 18.60% of locality-residual profile variance. These are different PCA coordinates and denominators, not interchangeable projections. The original 51-horizon PCA is not used in this compact figure.

Every point averages 5, 20 and 40 cm within a profile; depth-specific point sizes would therefore be misleading. Diamonds are arithmetic centroids of displayed profile scores, not model-based marginal means with equal locality weights. Shapes identify locality in both panels; fill colors identify locality in A and restoration stage in B.

## Ellipses and vectors

Each ellipse is the fitted bivariate-normal 68% contour from `covariance(ddof=1)`, with squared Mahalanobis radius `chi2(df=2, probability=0.68) = -2*log(1-0.68)`. Ellipses describe sample distributions, not mean confidence or prediction regions. There are 5–6 profiles per locality and 3–5 per stage. The small groups imply imprecise covariance shapes. Ellipse overlap is never used as a significance test.

All nine vectors in B are correlations with its displayed PC1 and PC2, multiplied by a common factor of 1.70. Label offsets do not change arrow endpoints. C shows the same adjusted correlations, including PC3. Correlations and arrow lengths are not percentages of contribution. Panel A has no correlation arrows; C must not be used to interpret its axes.

## Verification and outputs

The script independently reconstructs the unadjusted profile PCA (allowing arbitrary axis signs), checks its explained variance, validates profile alignment and replication, reconstructs adjusted variable-score correlations, checks locality residual means and requires eight nonsingular group covariance matrices. Plot limits include observations and ellipse extents.

The output includes PNG/PDF/SVG, centroids, covariance matrices, ellipse geometry, vectors, the matching heatmap matrix and input hashes. The statistical methods and original tests are documented in [22_ENVIRONMENT_PCA.md](22_ENVIRONMENT_PCA.md). No data, manuscript text or images are committed to this repository.

The environmental text occupies one Results subsection and one Methods subsection in the combined manuscript. The site display is cited as Fig. 1A, the adjusted stage display as Fig. 1B, and its correlations as Fig. 1C. The existing taxonomic figure remains Figure 2. Figure numbering is managed in the document, not hard-coded in the image.
