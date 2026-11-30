# Manuscript sections, analyses and displays

Run from the repository root. Analysis commands use `run_analysis.py --inputs data/inputs.json --out RUN --sections ...`; append `--resume` after RUN has been created. `RUN` below denotes the chosen result directory.

| Scientific section | Numerical producer | Inputs | Display and numerical output |
| --- | --- | --- | --- |
| Sampling design | `00_preflight/preflight.py` | Sample metadata, matrix column IDs | Table 1, S1; `source_data/sample_design.tsv` |
| Environmental setting | `01_environment_indices/environment.py`, `field_models/620_fisicoquimica_jerarquica.R` | Field workbook and plot mapping | Figure 1; Table S2; field observations, means, paired directions and KR models |
| Environmental and microbiome indices | `01_environment_indices/build_indices.py` | Measured covariates; MHI and HI calibration datasets | S8A, S10; `metadata.csv`, PCA loadings, HI/MHI scores and calibration parameters |
| Matrix preparation | `02_metagenomics/prepare_functional.py`, `prepare_genes.py` | Complete KO/PFAM matrices; all per-sample gene count/RPK records and annotations | `functional_matrices/`, `gene_models/prepared/` |
| Diversity and community organization | `03_taxonomic_structure/community.py` | Taxon counts, complete KO/PFAM matrices, field means | Figure 2A–C, S6; S3A–C, S6; coordinates, tests and Hill diversity |
| Functional repertoire and reference proximity | Shared `community.py`; `05_functional_reference/05_01_composition_reference.R` | Complete and composition-filtered functions; locality/stage/depth | Figures 2D, 5; S3D, S4, S7A–B |
| Gene–environment associations | `06_gene_associations/gene_results.py`, `read_based/fit_random_intercept.py` | Reconstructed gene CLR and recalculated environmental predictors | Figure 3A; S8B–D; full fitted model and correction families |
| Functional enrichments | `09_environment_enrichment/enrichment.py`, `explore_enrichment.py`, `explore_modules.py` | Newly fitted gene tests; KO/PFAM annotations and module definitions | Figure 3B; S8E–F; all enrichment tests and selected terms |
| Vertical functional organization | `10_functional_cycles/normalize_panel.py`, `paired_cycles.py` | KO matrices, 76-reference list, cycle catalogue and process definitions | Figure 4, S7, S8; S5; all normalized values and paired contrasts |
| Stage associations and reference proximity of markers | `10_functional_cycles/stage_models.py`, `paired_cycles.py` | Five normalized matrices and repeated plot design | S7 stage tests and marker reference contrasts |
| Deep component overlap | `10_functional_cycles/normalize_panel.py` | Annotation patterns, KO counts and Boolean rules | S9; evaluated component rules |
| Final presentation | `08_figures_tables/render_figures.py`, `build_tables.py` | Only newly computed numerical outputs | Five main and three supplementary figures, 28 table sections |

## Rendering a particular figure

Use `python workflow/08_figures_tables/render_figures.py --run RUN --figures NAME`. The renderer loads only the outputs used by the requested figure.

| NAME | Required calculated quantities |
| --- | --- |
| `Figure_1_environment` | Sample design and paired environmental means (00, 01) |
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
python workflow/08_figures_tables/render_field_context.py --input data/field_context --out RUN/figures
```

The renderer makes layouts with Python/Matplotlib. A rectangular crop removes phone-interface elements from the three sampling photographs; it does not synthesize or retouch field content. The map is the original cartographic image, not a new spatial analysis. The input package contains source images and checksums. Analytical supplementary figures retain the numbers S6–S8. Table S10 documents calibration populations and the different meanings of environmental indices and microbial reference proximity. Table S7C summarizes stage-test sensitivity over the five quantifications.

## Optional analyses

Module 04 reproduces the original global and depth-specific TITAN2 design and generates its own `Taxonomic_change_points` figure. It is not numbered as a current manuscript figure. Module 07 records the removal of networks; it is not a prerequisite for any figure or test.

Figure identities and colors are display configuration. Effect estimates, P values, counts, proportions and plotted coordinates are read from newly calculated data, never stored as constants taken from prose.
