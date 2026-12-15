# Similarity to local conserved mangrove sediments

[Instrucciones de ejecución, entradas privadas y métodos en español](README_ES.md)

This module links analyses 35–38 and renders Figure 4 of the integrated manuscript from the same run. It starts from quantified matrices. The repository contains code, input checksums and tests. Research data and sample-level outputs remain private.

Run from this directory with Python 3.12, the packages in [requirements.txt](requirements.txt) and a system time-zone database. For the original typography, install Lato. Set `INPUTS` to the directory containing the private 35, 37 and 38 archives or their extracted entries listed in [inputs.json](inputs.json). Set `OUTPUT` to a new directory outside version control.

```bash
python run_all.py --inputs "$INPUTS" --check-inputs
python run_all.py --inputs "$INPUTS" --out "$OUTPUT"
```

Whole profiles are permuted within localities. Depths are linked within profiles. The association tests for profiles under restoration and the ordinal stage tests use different samples, null distributions and multiplicity corrections. The advanced versus degraded comparison is descriptive. Metagenomic marker levels do not establish process rates or link functions to specific genomes.

## Supplementary Figures S9 and S10

After the main run, regenerate the supplementary panels from that run with [supplementary_figures.py](supplementary_figures.py). Use a new output directory.

```bash
python supplementary_figures.py --a35 "$OUTPUT"/35_respuestas_locales_*[0-9] \
  --a36 "$OUTPUT"/36_ambiente_respuestas_*[0-9] --out "$OUTPUT/supplementary"
```

The script checks the stage and reference structure in every panel. It draws S9 from the community distances in table 01 of analysis 36. For S10 it selects the six examples presented in the document by identifier, locality and depth. It reads individual profiles from table 10 of analysis 35 and checks the 24 stage means against table 04. The original manuscript images were retained. The regenerated PNG and vector PDF use the same observations, scales and panel order with minor typographic differences. Neither display is a test of indicator specificity.
