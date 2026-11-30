# Display-to-data registry

Every numerical producer writes its output before any renderer runs. `analysis_manifest.json` seals figure inputs; `full_tables_manifest.json` seals the additional R/bootstrap outputs. Rendering and table assembly fail if registered values change.

| Display | Numerical inputs | Producer | Export |
|---|---|---|---|
| Figure 1 A–F | Original field workbook, plot/horizon mapping | `calculate_environment.py` | `Figure_1_environment` |
| Figure 2 A–C | Taxonomic counts; filtered KO/PFAM RPK; design | `calculate_community.py` | `Figure_2_structure_and_core` |
| Figure 2 D | Complete KO RPK, conserved-reference feature threshold | `calculate_community.py` | same figure |
| Figure 3 A | Selected CLR matrix, gene-model metadata, complete BH families | `calculate_genes.py` and original model producers | `Figure_3_environmental_functions` |
| Figure 3 B | Gene models, selected-gene annotations, frozen KO reference definitions | `calculate_genes.py` and Fisher-enrichment producers | same figure |
| Figure 4 A | Five-cycle catalogue, reconstructed primary normalization | `calculate_panel.py`, `30_replicar_ciclos.py` | `Figure_4_vertical_reorganization` |
| Figure 4 B | Paired marker estimates and original field measurements | same producers plus `calculate_environment.py` | same figure |
| Figure 5 A–I | KO Aitchison distances to local depth-matched conserved references | `calculate_community.py` | `Figure_5_reference_proximity` |
| Figure S1 A–C | Complete counts/RPK matrices | `calculate_community.py` | `Figure_S1_diversity_and_depth` |
| Figure S1 D–F | Within-plot exact depth permutations | `beta.py` through `calculate_community.py` | same figure |
| Figure S2 | Paired contrasts under all five reconstructed quantifications | `30_replicar_ciclos.py` | `Figure_S2_quantification_sensitivity` |
| Figure S3 A–C | Full catalogue, marker and geometric-mean process contrasts | `calculate_panel.py`, `30_replicar_ciclos.py` | `Figure_S3_process_details` |
| Table 1; S1 | Canonical metadata | `04_build_tables.py` | `Table_1`, `Table_S1` |
| S2 A, C | Original workbook; paired aggregates; field-reference comparisons | `calculate_environment.py`, `04_build_tables.py` | `Table_S2A`, `Table_S2C` |
| S2 B | All 171 observations, model design, transformation definitions | `620_fisicoquimica_jerarquica.R` | `Table_S2B` |
| S3 A–C | Composition, exact depth tests, complete-matrix Hill diversity | `calculate_community.py` | `Table_S3A`–`Table_S3C` |
| S3 D and dispersion | Complete KO/PFAM fragment/RPK matrices, canonical metadata | `05_01_composition_reference.R` | `Table_S3D`, `Table_S3D_dispersion` |
| S4 | Complete KO/PFAM RPK and fixed conserved-core membership | `calculate_community.py` | `Table_S4` |
| S5 A–D | Five normalizations; fixed process definitions; exact paired tests | `calculate_panel.py`, `30_replicar_ciclos.py`, `04_build_tables.py` | `Table_S5A`–`Table_S5D` |
| S6 | Composition matrices and reconstructed environmental measurements | `calculate_community.py` | `Table_S6` |
| S7 A–B | Reference distances, absolute marker log ratios, exact stage assignments | `calculate_community.py`, `30_replicar_ciclos.py`, `04_build_tables.py` | `Table_S7A`, `Table_S7B` |
| S7 stage/interaction claims | Five normalized matrices and fixed plot-level design | `03_stage_models.py` | `Table_S7_stage_tests` |
| S8 A | Actual environmental predictor columns and PCA axes | `calculate_genes.py` | `Table_S8A` |
| S8 B–D | Refit gene models; complete BH families | `calculate_genes.py` | `Table_S8B`–`Table_S8D` |
| S8 E–F | Complete Fisher tests, annotation backgrounds, two sensitivities | `explore_enrichment.py`, `explore_modules.py` | `Table_S8E`, `Table_S8F` |
| S9 | Component rules, annotation-pattern bounds, KO fragment counts | `calculate_panel.py`, `rule_logic.py` | `Table_S9` |

`render_figures.py` draws the eight registered figures. `04_build_tables.py` exports 26 numerical sections, retaining additional precision and audit columns beyond the printed tables. Table S5E is an interpretation paragraph, not a numerical table: its annotation-specific caveats remain editorial content. Process definitions and eligibility are supplied as computed/curated inputs; no numerical observation is taken from that paragraph.

Figure 3B selects K21572, K02027 and K01179 explicitly by identifier. Their counts, fold enrichment, q values and sensitivity status are calculated from the corresponding annotation backgrounds. If a selected example no longer meets the primary reporting criteria, calculation stops instead of substituting a prose value. Illustrative selection is not evidence that these are the only or most important ecological functions.

The Figure 5 subtraction and Figure 4 direction counts are display transformations of calculated sample-level values. Definitions, labels, colours and marker choices can be fixed in code; observed values and significance cannot.
