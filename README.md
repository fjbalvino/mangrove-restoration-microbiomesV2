# Mangrove restoration microbiomes V2

Version **0.2.0** calculates the five main figures, three supplementary figures, Table 1 and numerical sections of Tables S1–S9 from the study matrices, field measurements and annotation definitions. Manuscript paragraphs and figure captions are never analytical inputs.

The study comprises 51 metagenomes from 17 plots with paired 5, 20 and 40 cm horizons. The code preserves the original statistical design, correction families, seeds and plot ordering. It distinguishes annotation presence, quantitative representation and proximity to local conserved references.

## Prepare inputs

Obtain the following existing study archives from the project owner. Their exact identities are recorded in `config/input_archives.json`; data remain outside GitHub.

- `01_Insumos.zip`: canonical metadata, taxonomy counts, KO/PFAM RPK and fragment matrices, annotation patterns, cycle definitions and the field workbook.
- `Analisis_Figura4.zip`: gene metadata, complete comparison model tables and the independent validation sample.
- `Matrices_genicas_Figura4.zip`: selected CLR/RPK matrices and full-catalogue selection diagnostics.
- `Paquete_exploracion_funcional_Figura4A.zip`: annotation reference snapshots.

Use Python 3.12 and R with the packages in [environment instructions](environment/README.md):

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
Rscript environment/install_R.R
python code/00_prepare_study.py \
  --cohort-archive /path/01_Insumos.zip \
  --gene-analysis /path/Analisis_Figura4.zip \
  --gene-matrices /path/Matrices_genicas_Figura4.zip \
  --enrichment /path/Paquete_exploracion_funcional_Figura4A.zip \
  --out /path/study_inputs
```

The preparer rejects unsafe ZIP paths and existing destination folders. It records the archive identities and SHA-256 of analytical inputs. The calculator checks those hashes and the canonical sample pairing before analysis. Do not infer depth from a sample's filename suffix.

## Reproduce the manuscript displays

```bash
python code/run_pipeline.py \
  --inputs /path/study_inputs/inputs.json \
  --out /path/local_runs/01_manuscript_reproduction_YYYYMMDD_HHMMSS \
  --mode full --workers 4
```

Choose a new output directory for every run. Do not use `python -O`. BLAS threads are limited to one; `--workers` controls the independent stage-bootstrap workers.

The full run:

1. Reconstructs field summaries, annotation bounds, eligibility and all five normalizations.
2. Recalculates composition, diversity, reference cores, paired marker tests, exact reference contrasts and chemical covariation.
3. Refits 1.2 million gene models, recalculates complete BH families and reruns term/module enrichments, including both sensitivities.
4. Runs the original environmental Kenward–Roger models, functional preprocessing/dispersion analyses, all 6,555 stage tests, and independent R checks of selected gene models.
5. Renders eight figures as 600-dpi PNG and vector PDF; exports all numerical table sections; checks output identities and independent numerical comparisons.

Outputs include `source_data/`, `regenerated_figures/`, `regenerated_tables/`, model directories, logs and manifests. `release_validation.json` must report `PASS` before calling the run complete. An incomplete calculation does not fall back to old tables.

For a limited numerical/figure run without R, use `--mode figures`. Its table manifest explicitly remains `INCOMPLETE`; this mode is not a full reproduction. The optional `--use-existing-models` is available only in that limited mode and is recorded as reuse of complete model P values rather than refitting.

## Traceability and scope

- [Every figure/table mapped to its producer](docs/DISPLAY_REGISTRY.md)
- [Methods and multiplicity families](docs/METHODS.md)
- [Input boundary and complete data inventory](docs/DATA_CONTRACT.md)
- [Execution audit and changes](docs/REPRODUCTION_AUDIT.md)
- [Source versions and provenance](docs/PROVENANCE.md)
- [Scope and biological interpretation](docs/ANALYSIS_SCOPE.md)

The executable boundary is the supplied count/RPK/CLR matrices and field workbook. Raw-read mapping, gene-catalogue assembly and the original annotation runs are not rerun by this command. The code for preparing the selected gene matrix from the larger export is retained under `vendor/`; the 54 original gene-export parts have also been located. This distinction is explicit rather than treating an existing CLR matrix as a new raw-read reconstruction.

This repository contains code, configuration and documentation only. Study matrices, numerical result tables, images, manuscript files and private file identifiers are not committed. The live manuscript and Paperpile citations are not overwritten by running this workflow. The retired prose-based document builder remains available only in Git history.

## Tests

```bash
python -m unittest discover -s tests -v
python -m compileall -q code tests vendor
python code/05_validate_outputs.py --run /path/completed_run --inputs /path/study_inputs/inputs.json
```

Unit tests use synthetic inputs to check pairing, abundance validity, ambiguity, correction families, unsafe archives and tampering. They do not substitute for the full study execution. The final validation checks all displays, independent paired statistics, R validation, all five normalized matrices and all three million gene-result rows against the original numerical baselines.
