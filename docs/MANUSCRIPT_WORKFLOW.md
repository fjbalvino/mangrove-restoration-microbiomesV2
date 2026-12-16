# Integrated article and Supplementary Information

Use [41_figures.R](../workflow/08_figures_tables/41_ggplot/README.md) as the final ggplot2 renderer for Figures 1–5 and S11–S12. The integrated article follows the table below. For analyses 35–40, run [the orchestrator](../run_integrated.py) from the repository root. It requires the original quantified inputs and a new output path.

| Article display | Producer and evidence |
| --- | --- |
| Table 1, S1 | 00 preflight and matched profiles. See also 22_design_51 and 39/resultados/01_diseno. |
| Figure 1 | [22](../workflow/01_environment_indices/22_ENVIRONMENT_PCA.md) profile PCA and tests, [23](../workflow/01_environment_indices/23_MANUSCRIPT_ENVIRONMENT.md) intermediate display. The 171 measurements from 19 plots in S2 are a separate analysis. |
| Figure 2 | [26](../workflow/03_taxonomic_structure/26_taxonomy_function/README.md) Hill estimates, stage and dispersion tests, conditional fractions and 99,999 partition permutations. |
| Figure 3A,B and Supplementary Data 2 | [40B](../workflow/05_functional_reference/40B_ecological_integration/README.md). Use primary paired tests from Data 1 and the habitat summary from 40E. The analysis adds paired directions, adjusted feature contributions, functional dimensions, depth tests and residual chemistry. |
| Figure 3C,D | [39](../workflow/05_functional_reference/39_40_shared_repertoire/README.md), tables 06 and 07. Use joint adjustment in 12_familias. |
| S11A–D | 22 adjusted correlations, 40E distances at 40 cm, 37 concordance and 40E landscape context. |
| S12 | 26 global PCoA coordinates split by horizon. |
| Figure 5A–D | [40E](../workflow/05_functional_reference/40E_synthesis/README.md) habitat, markers, depth means and distances. |
| Figure 4A–B | [35–38](../workflow/05_functional_reference/35_38_local_synthesis/README.md). Use step 41 for article numbering. |
| S1–S5 figures | 08 field context renderer with original sampling map and photos. |
| S6 figure | 40/control and sin_localidad. Five thresholds, three offsets and two reference sets. |
| S7–S8 figures | 10 functional cycles and 08 renderer, unchanged. |
| S9–S10 figures | 35 and 36 via supplementary_figures.py. Selected examples are descriptive. |
| S2, S4, S5 | 01 field models, 05 core coverage and 10 cycle markers. |
| S3A–D | [tables.py](../workflow/05_functional_reference/39_40_shared_repertoire/tables.py) with 40 subset distances, 39 marker levels, 38 robustness counts and 40 threshold sensitivity. |
| S6 table | 37 table 15. Positive percentages mean a smaller distance in Advanced. |
| S7 | Retained grouped and marker tests plus 40/tests.csv. Negative grouped contrasts mean smaller distance for later stages. |
| S8, S9, S10 tables | 06 and 09 gene tests and enrichment, 10 component rules and updated definitions in Table_S10.tsv. |

The [packaging script](../workflow/05_functional_reference/39_40_shared_repertoire/package_data.py) uses the checked 0.5.0 numerical archive for unchanged analyses. To refit these analyses use the R commands below. The historical taxonomic tests and figures are excluded from the integrated package.

## Historical R release (0.5.0)

Run from the repository root. Analysis commands use `run_analysis.R --inputs data/inputs.json --out RUN --sections ...`; append `--resume` after RUN has been created. `RUN` below denotes the chosen result directory.

| Scientific section | Numerical producer | Inputs | Display and numerical output |
| --- | --- | --- | --- |
| Sampling design | `00_preflight/preflight.R`, `08_figures_tables/render_sampling_environment.R` | Sample metadata, matrix column IDs and plot coordinates | Figure 1A; Table 1, S1; `source_data/sample_design.tsv` |
| Environmental setting | `01_environment_indices/environment.R`, `field_models/620_fisicoquimica_jerarquica.R` | Field workbook and plot mapping | Figure 1B–G; Table S2; field observations, means, paired directions and KR models |
| Environmental and microbiome indices | `01_environment_indices/build_indices.R` | Measured covariates; MHI and HI calibration datasets | S8A, S10; `metadata.csv`, PCA loadings, HI/MHI scores and calibration parameters |
| Matrix preparation | `02_metagenomics/prepare_functional.R`, `prepare_genes.R` | Complete KO/PFAM matrices; all per-sample gene count/RPK records and annotations | `functional_matrices/`, `gene_models/prepared/` |
| Diversity and community organization | `03_taxonomic_structure/community.R` | Taxon counts, complete KO/PFAM matrices, field means | Figure 2A–C, S6; S3A–C, S6; coordinates, tests and Hill diversity |
| Functional repertoire and reference proximity | Shared `community.R`; `05_functional_reference/05_01_composition_reference.R` | Complete and composition-filtered functions; locality/stage/depth | Figures 2D, 5; S3D, S4, S7A–B |
| Gene–environment associations | `06_gene_associations/read_based/fit_random_intercept.R`, `read_based/summarize_models.R` | Reconstructed gene CLR and recalculated environmental predictors | Figure 3A; S8B–D; full fitted model and correction families |
| Functional enrichments | `09_environment_enrichment/enrichment.R`, `explore_enrichment.R`, `explore_modules.R` | Newly fitted gene tests; KO/PFAM annotations and module definitions | Figure 3B; S8E–F; all enrichment tests and selected terms |
| Vertical functional organization | `10_functional_cycles/normalize_panel.R`, `paired_cycles.R` | KO matrices, 76-reference list, cycle catalogue and process definitions | Figure 4, S7, S8; S5; all normalized values and paired contrasts |
| Stage associations and reference proximity of markers | `10_functional_cycles/stage_models.R`, `paired_cycles.R` | Five normalized matrices and repeated plot design | S7 stage tests and marker reference contrasts |
| Deep component overlap | `10_functional_cycles/normalize_panel.R` | Annotation patterns, KO counts and Boolean rules | S9; evaluated component rules |
| Final presentation | `08_figures_tables/render_figures.R`, `build_tables.R` | Only newly computed numerical outputs | Five main and three supplementary figures, 28 table sections |

## Rendering a particular figure

Use `Rscript workflow/08_figures_tables/render_figures.R --run RUN --figures NAME`. The renderer loads only the outputs used by the requested figure.

| NAME | Required calculated quantities |
| --- | --- |
| `Figure_1_environment` | Sampling design (A) and paired environmental means (B–G), calculated by 00 and 01 |
| `Figure_2_structure_and_core` | Community coordinates, nine tests and conserved-reference core coverage (03) |
| `Figure_3_environmental_functions` | Gene association counts and annotation enrichments (06, 09) |
| `Figure_4_vertical_reorganization` | Cycle-wide depth contrasts, primary normalized marker matrix and paired field means (01, 10) |
| `Figure_5_reference_proximity` | Aitchison distances to the local conserved reference and exact whole-profile contrasts (03); unscaled conceptual guide drawn separately |
| `Figure_S6_diversity_and_depth` | Hill diversity and within-locality depth tests (03) |
| `Figure_S7_quantification_sensitivity` | Marker contrasts under five quantification variants (10) |
| `Figure_S8_process_details` | Catalogue coverage, all markers and process summaries (10) |

Module 08 also writes numerical tables. Their filenames preserve the manuscript's S1–S10 grouping; lettered parts are separate TSVs. `Table_S7_stage_tests.tsv` contains the complete stage-test families.

## Sampling map and photographs

The five context figures S1–S5 use original field images, with author credits preserved in the captions. Run:

```bash
Rscript workflow/08_figures_tables/render_field_context.R --input data/field_context --out RUN/figures
```

The renderer makes layouts with R/grid. A rectangular crop removes phone-interface elements from the three sampling photographs; it does not synthesize or retouch field content. The map is the original cartographic image, not a new spatial analysis. The input package contains source images and checksums. Analytical supplementary figures retain the numbers S6–S8. Table S10 documents calibration populations and the different meanings of environmental indices and microbial reference proximity. Table S7C summarizes stage-test sensitivity over the five quantifications.

## Optional analyses

Module 04 reproduces the original global and depth-specific TITAN2 design and generates its own `Taxonomic_change_points` figure. It is not numbered as a current manuscript figure. Module 07 records the removal of networks; it is not a prerequisite for any figure or test.

Figure identities and colors are display configuration. Effect estimates, P values, counts, proportions and plotted coordinates are read from newly calculated data, never stored as constants taken from prose.

## Local gradient report

The [standalone Python section](../workflow/03_taxonomic_structure/31_34_local_gradients/README.md) has its own display numbering. Run it directly from quantified matrices. It is independent of modules 04 and 08 and of the Kaiju–function comparison.

| Report output | Numerical source | Display code |
| --- | --- | --- |
| Table 1 and Figure 1 | Analyses 31 and 32, four-stage community distances and adjusted tests | `tables34.py` and `render34.py` |
| Table 2 and Figures 2–4 | Complete local feature tests, abundance support, directional rankings and individual profiles | `tables34.py` and `render34.py` |
| Sensitivity and support | Analysis 33 crosses transformation and stage count. Analyses 31 and 32 evaluate breadth or assigned-pair support. | `33_evaluate_gradient.py`, `selected_examples.csv` and `diagnostics.csv` |

## Local reference synthesis

This section uses integrated article numbering. Its [Python workflow](../workflow/05_functional_reference/35_38_local_synthesis/README.md) starts at quantified matrices and checks all 29 private inputs. Figure numbers here are independent of the R workflow and the earlier 31–34 report.

| Integrated article | Source in the numbered output directories | Renderer |
| --- | --- | --- |
| Supplementary Figure S11C | 37, tables 09, 21 and 23. Six associations and their sensitivity ranges across nine locality–depth combinations. | `41_figures.R` |
| Figure 4A | 37, tables 02, 15 and 24. Percentage reduction in distance for Advanced relative to Degraded and sensitivity of the sign. | `41_figures.R` |
| Figure 4B | 38, table 11. Counts for the 17 marker sets across five quantifications. | `41_figures.R` |
| Supplementary Figure S9 | 36, table 01. Aitchison distances to the conserved sample from the same locality and depth. | `supplementary_figures.py` |
| Supplementary Figure S10 | 35, tables 04 and 10. Six selected examples of log₂ abundance ratios to the local reference. | `supplementary_figures.py` |

The concordance tests use 11 profiles under restoration. Tests of an ordered trend also include three degraded profiles. The conserved profile in each locality supplies a reference outside the four stages. All comparisons of Advanced with Degraded are descriptive. KO and Pfam annotations describe community DNA and do not assign marker sets to individual MAGs. The [Spanish guide](../workflow/05_functional_reference/35_38_local_synthesis/README_ES.md) maps the sensitivity analyses and secondary results to source tables.
