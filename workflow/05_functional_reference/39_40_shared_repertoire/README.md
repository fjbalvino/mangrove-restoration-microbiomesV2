# Shared repertoire and locality contrasts (39–40)

The final six-panel Figure 3 and Supplementary Data 2 are produced by [40B](../40B_ecological_integration/README.md) after packaging Data 1.

This module starts from the same 29 private input entries as [35–38](../35_38_local_synthesis/README.md). For a full run use the command in the [root README](../../../README.md). To continue from a complete run of 35–38 use a new output directory:

```bash
python run.py --inputs "$INPUTS" --previous "$PREVIOUS" --out "$CURRENT"
python tables.py "$PREVIOUS" "$CURRENT" "$TABLES"
```

PREVIOUS contains run_summary.json from run_all.py. CURRENT and TABLES must not already exist. With the integrated runner PREVIOUS and CURRENT correspond to OUTPUT/local and OUTPUT/shared. Install requirements.txt on Python 3.12 with system timezone data. Use the default interpreter mode because checks use assertions.

## Methods and checks

* prepare.py verifies input hashes before and after projection. It selects named columns without rounding or inferring depths from sample names. The 437 eligible KOs come from the new run of 38.
* 39 tests two annotation layers and two profile responses, applying Holm across four locality tests. Enumeration preserves whole profiles within stage (38,880 distinct allocations). Individual feature screens use BH within catalogue. Read p_Holm_34 in 12_familias.csv for the article's joint adjustment over 17 levels and 17 vertical contrasts.
* 40_core.py intersects the full screens with the reference repertoire. Thresholds use total RPK before feature filtering. Subset distances are centred separately. Use reduccion_pct_recentrada in proximidad.csv. Signed decompositions on full-space coordinates answer a different question.
* 40_tests.py enumerates 60 × 60 × 24 stage allocations for 14 non-reference plots with repeated depths. It averages duplicate Intermediate profiles within each locality for stage differences and uses midranks on individual profiles for ordered trends. Each of three questions has six Holm-adjusted tests. The marker panel and 11-profile concordance analyses have separate correction families.
* verify40.py checks all 42 non-reference distances per catalogue against 37, reconstructs the 18 estimands from stage means and rank correlations, and tests the published core intersections. Input, feature and numerical regression checks are specific to this study.
* Figures 3 and S6 show relative gene representation and descriptive reference comparisons. Neither implies microbial activity or elapsed recovery time.

## Integrated numerical supplement

From this directory, after running 22, 23, 26 and 35–40, use:

```bash
python package_data.py --archive "$ORIGINAL_SUPPLEMENT" --a22 "$RUN22" --a23 "$RUN23" \
  --a26 "$RUN26" --plot26 "$PLOTS26" --previous "$PREVIOUS" --current "$CURRENT" \
  --out "$DEST/Supplementary_Data_1_V2.zip"
```

ORIGINAL_SUPPLEMENT is the original Mangrove_Restoration_Supplementary_Data_1.zip from release 0.5.0. Its SHA-256 is checked. RUN22 and RUN26 contain the validated numerical results. RUN23 and PLOTS26 contain the manuscript renderers' CSV files. The script carries forward only selected earlier results, removes obsolete taxonomic comparisons and checks overlapping estimates before writing the archive. See DATA.txt for the output dictionary. Numerical matrices, model outputs and archives are distributed separately from this repository.

## Uso en español

La ejecución desde la raíz enlaza 35–40 sin volver a anotar genomas. Para reutilizar una corrida de 35–38, usa el primer bloque de comandos desde esta carpeta. El directorio de salida debe ser nuevo. Las pruebas comparan localidades dentro de estadio o estadios dentro de localidad según la pregunta. Conservado define la referencia en los contrastes de proximidad y queda fuera del gradiente ordinal. La selección del núcleo y la comparación de la abundancia relativa son operaciones separadas. La carpeta 40 incluye las pruebas, los tamaños de efecto y la sensibilidad de la Figura S6.
