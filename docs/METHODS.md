# Analysis definitions

These R definitions describe the earlier release. For current taxonomy, multiplicity and reference tests see the [integrated article](MANUSCRIPT_WORKFLOW.md).

## Sampling and replication

The metagenomic cohort contains 51 samples, representing 17 plots and three paired horizons (5, 20 and 40 cm). The workflow validates sample IDs and plot membership before joining matrices. Locality has three levels; restoration stage has five. Plot is the repeated-sampling unit. The field dataset contains 171 sediment measurements from three cores per plot across 19 plots and three depths; 17 plots match the metagenomic cohort.

## Environmental indices

Five separately standardized PCA blocks containing 19 environmental variables describe vegetation/landscape, water/inundation, moisture, physicochemistry and nutrients/redox. Salinity is the mean of three field measurements at each plot and horizon; metadata and calibration values are checked against the workbook before fitting. The volume-corrected ammoniacal-nitrogen assay is included once; its uncorrected assay value is excluded from both PCA and MHI. PC1 orientation is anchored to a named loading in `build_indices.R`, so signs are reproducible. MHI uses its original 57-sample calibration: variables are centered by locality medians and scaled by unscaled MAD; distance to the locality's conserved centroid is mapped to −1 to 1, with larger scores indicating proximity. Subsetting to 51 occurs after calibration. HI is recomputed from the supplied fixed taxonomic CLR calibration: locality and categorical depth are removed, residual PCA is centered without feature scaling, and PC1 is oriented toward the conserved rather than degraded group. The fixed HI taxon panel is not selected again from current read-based matrices.

Field measurements are joined through plot/core/depth identifiers. Dissolved nutrient transformations are checked against the workbook formulas. Paired depth summaries use matched plot means; hierarchical field models retain core/plot structure, use Kenward–Roger tests and correct the specified 18-test family. Median-normalized nutrient panels avoid conflating molecular, elemental and spreadsheet concentration scales.

## Functional and taxonomic matrices

Taxonomic composition uses the supplied species count matrix. KO and PFAM composition retain functions detected in at least 26 of 51 samples, supported by at least ten fractional fragments overall, and variable after ln(RPK + 1). Each layer is CLR-transformed separately with pseudocount one. **The 26-sample threshold is a composition filter, not a core definition.**

The input functional matrices distinguish complete annotation consensus from supported consensus and fractional term allocation from overlapping full-term allocation. These matrices precede the workflow; the program does not infer nucleotide-unit annotation consensus from the gene-association export.

## Composition, diversity and conserved references

The joint comparison computes conditional locality, stage and depth effects in taxonomic, KO and PFAM spaces, with Holm correction across the nine tests. Resampling preserves the relevant locality and repeated-depth constraints. Within-locality depth tests enumerate within-plot depth permutations. Hill q1 is calculated from complete matrices without rarefaction.

The R functional analysis tests stage effects after adjustment for locality and categorical depth, using 9,999 complete-profile permutations within locality. Dispersion tests use the same permutation matrix and bias-adjusted distances to centroids. Sensitivities vary occurrence, pseudocount, distance and sample-total scaling.

Reference repertoire is defined separately: a function must reach 0.01% relative RPK in all nine conserved samples. Coverage is the proportion of this fixed repertoire present at that threshold. Reference distance compares each sample with the conserved sample at its own locality and depth. Reference samples are excluded from inferential contrasts with their own distance zero. Exact contrasts weight localities equally and enumerate stage assignments among the 14 nonreference plots.

## Gene selection and mixed models

Full per-sample gene exports are filtered at occurrence in at least five samples and at least ten fragments overall. ln(RPK + 1) is centered over the **entire filtered gene catalogue**, including zeros. The 100,000 genes with highest sample variance in that CLR space are selected, with numeric gene ID resolving exact ties. CLR is not recalculated over the selected subset.

For each gene, the workflow fits common environmental slopes and environment-by-depth interactions with locality adjustment, categorical depth and a plot random intercept. REML estimates, variance components, standard errors, usability and singularity are saved. HI is not used as an independent environmental predictor of the same microbiome; the gene predictors are MHI and the five environmental axes. BH families distinguish MHI from the five environmental predictors and distinguish common slopes, interactions and depth-specific slopes. Unusable tests remain in the family with P = 1 and are not reported as discoveries. Full model details are in `fit_random_intercept.R` and `summarize_models.R`.

## Annotation enrichment

KO/PFAM enrichment compares signed association sets with usable, annotated tested genes. Every term is a set of distinct original protein-cluster IDs; a multiannotated gene can enter more than one term. Fisher/hypergeometric tests and BH families are calculated from the current model output. Primary association and enrichment reporting use q ≤ 0.10. Sensitivities use gene q ≤ 0.05 and single-KO assignments. Figure 3 selects the three negative nutrient–sulfide contrasts with the lowest primary enrichment q values among those retained at gene q ≤ 0.05. Estimates and counts come from the complete computed enrichment table. This descriptive display does not imply that the selected domains summarize all functions.

## Five biogeochemical cycles

The catalogue covers carbon, nitrogen, sulfur, phosphorus and methane/C1. Shared KOs enter a cycle-specific view but enter the global correction only once. Coverage distinguishes no matrix row, an available but ineligible marker, and a quantitatively eligible marker. Missing markers do not imply an absent pathway.

Primary representation uses identifiable single-KO RPK where the annotation bounds agree and fractional RPK otherwise, divided by the sample median of fractional RPK across 76 universal single-copy markers. Sensitivities change term allocation, use 56 stricter reference markers, require both mates, or broaden annotation consensus. Paired depth effects use log2(40/5 cm), exact sign tests, distribution-free median intervals and Holm correction over unique eligible KOs. Process summaries and Boolean component rules remain distinct from pathway activity or flux.

Stage and stage-by-depth tests use plot-cluster wild bootstrap with 99,999 Rademacher draws, applied consistently across five quantification variants. The exported table retains all 6,555 tests. Reference-proximity contrasts retain locality and depth matching.

## Optional change points

Distributional screening uses taxon occurrence ≥5, total count ≥20, CLR standard deviation ≥0.05, raw Sarle BC >0.555 and BH-adjusted dip-test P ≤0.05. Residualized metrics determine candidate order, not eligibility. TITAN2 2.4.4 fits six gradients to plot-averaged Hellinger abundance and separately to each depth. Defaults are minimum split size 5, 999 permutations, 500 bootstraps, and purity/reliability thresholds 0.95. Global and depth runs retain their original axis order and seeds. This module is optional and is not part of the condensed manuscript's inference.

## R implementation

All active statistical modules and figure renderers are native R. Gene models use a batched evaluation of the balanced Gaussian random-intercept REML likelihood, observed variance-parameter Hessian and Satterthwaite contrasts. Numerical tests compare this implementation with lme4/lmerTest fits for common slopes, depth-specific slopes and joint interactions. The implementation retains boundary/singular fits in the declared correction families without calling them discoveries. Kenward–Roger environmental tests use lme4/lmerTest/pbkrtest; functional multivariate sensitivities use vegan/permute; analytical graphics use ggplot2/patchwork and field layouts use grid/png/jpeg.

Seeds and random-generator conventions are documented in `environment/README.md`. Exact tests enumerate the full declared assignment set. Monte Carlo tests report the values calculated by this R implementation; changing languages or random generators need not reproduce the identical finite sample of permutations.

## Additional sensitivity checks

Taxonomic results are repeated after rescaling each sample to one million counts and after omitting the complete TX5 profile, which contains a taxonomically dominant sample. These sensitivity tests report nominal P values and do not replace the primary nine-test correction or remove TX5 from the primary analysis. Reference-core thresholds range from simple detection to a relative representation of 0.0005; each core is defined again across all nine conserved samples. Full results are written to source_data.

Figure 3B displays the three negative nutrient–sulfide enrichment contrasts with the smallest primary enrichment q values among those retained when the gene selection threshold is tightened to q ≤ 0.05. This is a descriptive display rule; the complete enrichment family and all sensitivity results are supplied.
