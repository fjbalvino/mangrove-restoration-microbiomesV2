# Paired taxonomy–function comparison (Figure 2)

This additive workflow compares the cleaned Kaiju species matrix with read-derived complete-consensus KO profiles in the same 51 horizons / 17 sediment profiles. PFAM is a supplementary annotation-layer sensitivity. It preserves the historical Kraken workflow and does not rebuild raw read mapping or functional annotations.

## Required external inputs

1. `13_Kaiju_especies_conteos_pares.tsv`: 22,220 bacterial/archaeal species taxids; U/unresolved species/collapsed viruses excluded.
2. `metadata_restauracion_manglares.csv`: the single canonical metadata declared in `config/canonical_metadata.json`. Profile and depth are joined by ID, never inferred from a filename suffix.
3. The four V2 release files `KO_complete_RPK.tsv`, `KO_complete_counts.tsv`, `PFAM_complete_RPK.tsv`, `PFAM_complete_counts.tsv`, in one directory. The investigator-managed version 0.5.0 input release and its `FILE_MANIFEST.tsv` define their checksums; obtain these files from the project owner. No input matrices are stored in this repository.
4. The existing manuscript V2 aesthetic configuration, copied here as `26_aesthetics.json`.

The functional release uses fractional fragment allocation across agreed annotation terms, with length adjustment at reference-unit level before aggregation. It must not be rounded, rarefied as integer counts, or re-divided by a hypothetical KO length. Its bacterial source catalogue limits coverage of archaeal functions; the comparison does not equate taxonomic and functional detection universes or identify the organisms carrying a function.

## Reproduce

Use R 4.5.0 with vegan 2.6-10 and permute 0.9-7 for exact tested behavior, and Python packages in `requirements.txt`. Dependencies are not installed automatically.

```bash
python workflow/01_environment_indices/metadata_current.py /path/to/metadata_restauracion_manglares.csv

Rscript workflow/03_taxonomic_structure/26_taxonomy_function/26_compare_taxonomy_function.R \
  /path/to/13_Kaiju_especies_conteos_pares.tsv \
  /path/to/metadata_restauracion_manglares.csv \
  /path/to/functional/matrices \
  local_runs/26_compare_taxonomy_function_YYYYMMDD_HHMMSS

python workflow/03_taxonomic_structure/26_taxonomy_function/26_validate_comparison.py \
  /path/to/13_Kaiju_especies_conteos_pares.tsv \
  /path/to/metadata_restauracion_manglares.csv \
  /path/to/functional/matrices \
  local_runs/26_compare_taxonomy_function_YYYYMMDD_HHMMSS

python workflow/03_taxonomic_structure/26_taxonomy_function/26_plot_comparison.py \
  local_runs/26_compare_taxonomy_function_YYYYMMDD_HHMMSS \
  workflow/03_taxonomic_structure/26_taxonomy_function/26_aesthetics.json \
  local_runs/26_compare_taxonomy_function_YYYYMMDD_HHMMSS/figures
```

An optional fifth R argument points to the historical Kaiju table directory. It checks exact reproduction of Hill values and stage F/R2, and records the effect of replacing the previous ECI with the canonical ECI. Historical P values are not imposed on new randomization draws.

## Statistical design and interpretation

See `26_ANALYSIS_PLAN.md` for the prespecified universes, models and precision amendment. Hill diversity uses the complete detected repertoire: species counts or fractional functional RPK. Functional composition uses the established occurrence/count/variation filter (7,802 KOs; 7,190 PFAMs); alpha retains the 8,402 / 8,014 detected features. Globally empty functional rows have no effect on Hill values.

The independent unit for stage is a profile. Alpha tests permute reduced-model residuals of depth-averaged diversity within locality. Composition tests adjust locality and categorical depth and permute intact three-horizon profiles within locality. Each layer uses the same permutation indices. Model-based locality-adjusted means give each locality equal weight; 95% t intervals are not pairwise tests. Dispersion uses bias-adjusted distances to spatial medians.

At each depth, partial RDA tests unique stage/environment/locality contributions conditional on the other two components. Stage and ECI residuals permute within locality; locality residuals within stage. The current ECI is the first axis of the standardized 18-variable environmental matrix, distinct from the nine-variable sediment PCA in Figure 1. It is not a degradation score. All shared, unexplained and negative adjusted fractions remain in output.

There are 9,999 unique nonidentity permutations for alpha/global composition and 99,999 for every depth-component test. Seeds are fixed. Primary BH families are six alpha tests, two global stage tests, and eighteen component-by-depth tests. The two dispersion diagnostics form a separate family. PFAM has supplementary within-layer correction families, is not an independent replication, and does not change the primary inference.

Figure 2 has three major panels, taxonomy and KO in aligned columns: exponential Shannon; Aitchison PCoA; unique adjusted variation as a percentage of total. Richness and inverse Simpson remain tested and appear in a companion figure. PCoA ellipses describe 68% sample distributions, not stage-mean uncertainty. Depth bars show negative estimates and are not rescaled to 100%. Stars test the conditional components, not differences between depths/layers. Unequal P values are not evidence that taxonomy and function respond differently. KO diversity is gene-family diversity, not ecosystem process diversity or activity.

## Numerical checks and files

`26_validate_comparison.py` independently reconstructs Hill metrics, adjusted means/intervals, matrix filters, CLR eigenvalues, projection-based F/R2 and adjusted unique fractions using NumPy/SciPy. It checks restricted permutation identities, null-tail P values and joint BH corrections. The renderer requires successful validation and COMPLETED status. `26_partition_precision.R` is only a migration helper for an initial 9,999-partition run; a fresh main run already uses 99,999, so do not run it again.

Outputs include complete test tables, alpha diagnostics, PCoA coordinates/eigenvalues, all partition fractions, null distributions, permutation indices, model objects, sensitivity/leave-one-profile-out tables, session info and figure source data. Sensitivity checks are descriptive robustness checks, not selection of a preferred P value. All profiles remain in the primary analysis.

Method documentation: [vegan partial-RDA permutation tests](https://vegandevs.github.io/vegan/reference/anova.cca.html), [variation partitioning](https://vegandevs.github.io/vegan/reference/varpart.html), and [Hill-related diversity measures](https://vegandevs.github.io/vegan/reference/diversity.html).
