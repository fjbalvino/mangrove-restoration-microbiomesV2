# Input data dictionary

`inputs.json` uses schema `study-data-v1`; every path is resolved relative to that file. Identifiers are joined by value, never by row position. The `depth_cm` column is authoritative; filename suffixes are not converted into depth.

| Path | Contents and role |
| --- | --- |
| `metadata/samples.csv` | 51 rows; `sample_id`, `locality`, `restoration4`, `depth_cm`, `lat_block`, restoration year and environmental covariates. Derived HI/MHI/PCA scores are omitted. |
| `indices/MHI_calibration.csv` | 57 calibration rows and reconciled environmental variables; locality/stage define the MHI reference. |
| `indices/HI_design.csv` | Sample IDs, locality, depth and collapsed stage of the fixed 51-sample HI calibration. |
| `indices/HI_CLR.csv` | Fixed 1,467-feature taxonomic CLR calibration, with 57 sample columns. The HI design selects 51 columns. This is an input matrix, not a prior PCA fit. |
| `taxonomy/counts.tsv` | Species-by-sample nonnegative counts; first column is the taxon identifier, remaining columns are the 51 sample IDs. |
| `taxonomy/lineages.tsv` | Taxonomic names and lineages keyed by taxon ID. |
| `functional/matrices/KO_complete_counts.tsv`, `PFAM_complete_counts.tsv` | Fractional fragment counts assigned under complete annotation consensus. Fractional values are valid. |
| `functional/matrices/KO_complete_RPK.tsv`, `PFAM_complete_RPK.tsv` | Length-adjusted counts; RPK was calculated at nucleotide reference-unit level before functional aggregation. |
| `functional/matrices/KO_complete_full_terms_RPK.tsv`, `KO_complete_full_terms_counts.tsv` | Overlapping full-term assignment: a unit's complete value contributes to each consensus term. Term totals are not exclusive fragment counts. |
| `functional/matrices/KO_complete_both_RPK.tsv`, `KO_complete_full_terms_both_RPK.tsv` | Both-mate support variants, with fractional and full-term assignment respectively. |
| `functional/matrices/KO_supported_RPK.tsv` | Fractional RPK including supported partial annotation consensus. |
| `functional/03_unit_annotations/annotation_patterns.json` | Observed annotation-set definitions used for reference-marker and component-rule sensitivity. |
| `genes/samples/<sample_id>/counts.tsv.gz` | Sparse full gene catalogue. `gene_numeric_id`: integer key; `unique_total`: unique assigned fragments; `RPK`: length-adjusted representation; `both_RPK`: both-mate representation. Missing rows represent zero. |
| `genes/annotations.tsv.gz` | Gene dictionary; `gene_numeric_id` links counts to `historical_cluster_id` (original protein-cluster identifier) and KO/PFAM sets. The name of the ID field is preserved for joins. |
| `cycles/reproducibilidad/panel/` | KEGG pathway-to-KO membership, curated process definitions and Boolean operational rules. These are biological definitions, not fitted results. |
| `cycles/reproducibilidad/expanded_analysis/uscg_76_kegg_min_2313.lst` | The fixed 76-marker reference list. |
| `field/datos/Bacterias_Fisicos_y_nutrientes.xlsx` | Original field measurements, formulas and units. The `Fisicoquimicos` and `Nutrientes` sheets provide physical and chemical observations. |
| `field/config/sitios_estadios.csv` | Field plot and locality labels, restoration stages and the 51-sample matching flag. |
| `field/config/estetica.csv` | Field-figure labels and colors. |
| `enrichment/reference/` | Fixed KO/PFAM names, KO-module links and module names for enrichment. Replacing them changes the annotation universe. |
| `references/ko_names.tsv` | KO label lookup for cycle output. |
| `field_context/` | Original sampling map and 21 field photographs, credits and checksums, used to compose Figures S1–S5. These are presentation sources, not ecological model inputs. |

Environmental units follow the supplied column names and field workbook: nominal depth in cm, temperature in °C, salinity in practical salinity units, pH, and redox in mV. Nutrient columns retain their original molecular/elemental definitions; module 01 reconstructs the recorded concentrations before plotting median-normalized pools. Salinity in both samples.csv and MHI_calibration.csv is reconciled to the three-measurement field mean at each plot and horizon. The column n_nh4plus_umol_l is a scaled representation of the volume-corrected ammoniacal-nitrogen assay, not an independent speciation measurement. The uncorrected column n_nh3_mg_l_campo is retained for provenance but excluded from PCA and MHI. Both use the same 19-variable set.

## Upstream boundary

The package permits independent recalculation of the manuscript analyses from quantified inputs. It does not contain all raw FASTQ, competitive reference sequences, nucleotide-cluster membership or raw unit-count files required to repeat read mapping and construct the supplied KO/PFAM matrices. The gene association export is not interchangeable with those nucleotide-unit data, so the workflow does not use it as a substitute to reconstruct KO/PFAM consensus.

The fixed HI calibration matrix is retained to reproduce the published index definition; it is not claimed to be a new HI selection from the 51 current taxonomic count columns. MHI is recomputed using all 57 calibration rows before selecting the 51 metagenomes.

## Generated files

`gene_models/prepared/selected_CLR.rds` has selected genes in rows and the order of `gene_models/prepared/metadata.csv` in columns. `selected_genes.tsv` defines row order and the annotation join. Full gene models are saved in `gene_models/models/`; no such files are required in the input archive. Main numerical quantities are written to `source_data/`, figures to `figures/`, and supplementary table sections to `tables/`.
