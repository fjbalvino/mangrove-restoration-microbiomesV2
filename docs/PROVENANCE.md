# Source provenance

The V2 workflow combines current numerical producers from two project repositories and the original environmental analysis archive. Source identities and local portability changes are recorded in `config/upstream_sources.json`; `config/upstream_inventory.json` records the broader file inventory.

| Source | Pinned revision | Reused responsibilities |
|---|---|---|
| `fjbalvino/mangrove-restoration-microbiomes` | `bb1fb1e092219dc1716f02710afce3634adface8` | Read-derived gene models, annotation enrichment, component logic, R composition sensitivities and independent gene validation |
| `fjbalvino/Ecologia_de_la_restauracion` | `ba5cb435de51cc1c0100bb23c21b6a88b9d89b77` | Paired community tests, complete five-cycle contrasts and plot-level bootstrap design |
| `620_fisicoquimica_GPT_R_v1.zip` | Member SHA-256 values in source manifest | Original workbook audit, hierarchical environmental models and PCA |
| `Analisis_Figura4.zip` | Archive SHA-256 in input contract | Independent R comparison/finalization producers and fixed validation selections |

The source inventory contains 268 retrieved files. All 116 Python scripts in that inventory parsed successfully. One historical `historical_CLR.csv` entry could not be materialized through the repository connector; it is not a current manuscript input. An inventory/parse pass is not a claim that every historical exploratory script was executed. The display registry specifies the scientifically executed subset.

Local changes to vendored producers are limited and explicit:

1. The cycle calculator accepts `--sin-control-piloto` to skip comparisons with old pilot summary files. All calculations and independent numerical checks still run; the original default remains available.
2. The environmental R script converts `summary_emm` through its column list before `as.data.table`, avoiding recursive class dispatch. The model, data, contrasts, weights and Kenward–Roger tests are unchanged.

New orchestration reconstructs environmental summaries and normalization directly from numerical inputs. The community wrapper preserves the original locality/lat_block/depth order before sampled permutations. That ordering is part of reproducibility, in addition to the seed.

The independent R gene audit retains the original tolerances and stable-derivative method. The new wrapper extends the original boundary-case selection to any additional models flagged on the installed R version; it does not loosen acceptance criteria.

Manuscript prose, old figure labels, Word tables and archived editorial constants are never calculation inputs. Numerical baseline tables may be read only by comparison validators after all calculations have completed.
