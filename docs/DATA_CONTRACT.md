# Data contract and publication inventory

Input archive names, sizes and SHA-256 identities are fixed in `config/input_archives.json`. `00_prepare_study.py` verifies them before extraction, then writes an analytical file manifest. `load_inputs` rejects changed or missing analytical files.

## Required assets

| Asset | Existing container | Role |
|---|---|---|
| Canonical 51-sample metadata | `01_Insumos.zip` | 17 complete plot profiles; stage, locality, nominal depth and plot identities |
| Taxonomic counts and lineages | `01_Insumos.zip` | Community composition and diversity |
| Complete/supported/both-mates KO/PFAM counts and RPK | nested `matrices_funcionales_reporte.zip` | Reconstruct normalization, eligibility, composition and annotation bounds |
| Annotation patterns | same functional archive | Distinguish single and multiple annotations conservatively |
| KEGG pathway links, curated process/rule definitions, reference KO list | nested `Panel_biogeoquimico_CF_51_completo.zip` | Five overlapping ecological panels and 90 component rules |
| Original field workbook and plot mapping | nested `620_fisicoquimica_GPT_R_v1.zip` | 171 sediment observations from 19 plots and environmental models |
| Selected CLR/RPK, fragment matrices, metadata, catalogue diagnostics | `Matrices_genicas_Figura4.zip` | Gene inference on 100,000 selected genes; selection does not use predictors |
| Selected-gene annotations, comparison models and R-validation selections | `Analisis_Figura4.zip` | Enrichment identity and independent numeric audit |
| KEGG/PFAM reference snapshots | `Paquete_exploracion_funcional_Figura4A.zip` | Annotation names, module definitions and enrichment backgrounds |
| Full gene export | `genes_figura4_partes_001_de_054.zip` through `054` | Upstream reconstruction; all 54 files located, total 2,671,539,503 bytes |

The four required input archives are already available in the project materials. The full gene export is a separate upstream reconstruction asset, not a prerequisite for refitting from the supplied CLR matrix. A future publication data package must include the inputs or durable accessions, reference snapshots, hashes and sample/feature identifiers; a code-only GitHub repository does not by itself distribute those data.

## Invariants

- Exactly 51 unique samples and 17 plot identifiers; each plot has 5, 20 and 40 cm horizons.
- Plot identity agrees with `lat_block`; locality and stage do not change within a plot.
- Matrix sample sets match metadata exactly; identifiers are unique and abundances are finite and nonnegative.
- Gene-model metadata agree with canonical sample, depth, locality, stage, plot and MHI fields.
- Canonical stage order is Degraded, Early restoration, Intermediate restoration, Advanced restoration, Conserved.
- Composition, core and marker-panel filters are distinct. A feature absent from an annotation matrix is not labelled biologically absent.
- A run directory cannot mix results from a previous run. Numerical manifests and output checksums identify the source of every display.

Private storage identifiers and access credentials are deliberately excluded from the public configuration. No matrices, exported result tables, figures or documents are committed to GitHub.
