# Mangrove restoration microbiomes V2

Version **0.1.0** provides the code for the ecological synthesis *Depth structures a shared microbial functional repertoire across mangrove restoration stages*, prepared for The ISME Journal.

The manuscript distinguishes shared functional capacities, their quantitative organization across sediment habitats, and proximity to local conserved references. The reproducible cohort contains 51 metagenomes from 17 plots, each with three paired horizons.

## Documents and supplementary inputs

The working manuscript, supplementary information and Supplementary Data 1 are delivered separately in the project's controlled Drive folder. Obtain the ZIP from the project owner or the accompanying delivery; no study files or private document identifiers are published in this repository.

Google Docs are editable working documents. For exact reproduction of this code version, use the pinned supplementary ZIP; its digest and filename are recorded in `config/bundle.json`. Existing Drive permissions apply. This repository contains code and documentation; it does not contain study tables, images, manuscript files or raw sequencing data.

## Run the complete derived-data workflow

Use Python **3.12**, the version used for validation. Download the supplementary ZIP from Drive to your computer, then:

```bash
git clone https://github.com/fjbalvino/mangrove-restoration-microbiomesV2.git
cd mangrove-restoration-microbiomesV2
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python code/run_pipeline.py --archive /absolute/path/Mangrove_Restoration_ISME_Supplementary_Data_1_v0.1.0.zip
```

The importer checks the complete archive digest and every internal checksum before writing local inputs. It parses editorial constants as data, without executing bundled code. Existing differing inputs are preserved unless `code/prepare_inputs.py --replace-inputs ARCHIVE` is deliberately used.

The workflow, in dependency order:

1. Extract archived environmental aggregate tables and their source locations.
2. Recompute paired marker effects, exact sign tests, Holm adjustments and median intervals across five quantification variants.
3. Generate five main and three supplementary figures as 600-dpi PNG and vector PDF.
4. Build the manuscript and supplementary Word documents with the same scientific content as the deposited sources.

Outputs are `verification_report.json`, `regenerated_figures/` and `regenerated_documents/`. Once inputs are installed, run `python code/run_pipeline.py` without `--archive` to regenerate. Do not use `python -O`, which disables assertions used by numerical verification. The main manuscript has 4,012 body words, five figures and one table; the supplement has nine numbered tables and three figures.

## Scope of this first version

This is a reproducible synthesis **from frozen derived data**. It independently checks the paired 437-KO contrasts and reconstructs the displayed outputs. It does not rerun raw-read processing, annotation, the full environmental gene screen, the archived stage bootstraps or all community models. Environmental gene associations and the deep component-rule overlap are traced to archived summaries. The original-input audit and analyses 6.13/6.14 remain deferred.

See [analysis scope](docs/ANALYSIS_SCOPE.md), [methods](docs/METHODS.md), [data contract](docs/DATA_CONTRACT.md) and [provenance](docs/PROVENANCE.md). No biological absences, process rates, causal effects or universal recovery sequence are inferred from gene representation alone.

## Validation

```bash
python -m unittest discover -s tests -v
python -m compileall -q code tests
```

The unit tests exercise archive integrity, path handling, literal-only parsing and protection of local edits. They use synthetic fixtures. Scientific validation requires the authorized supplementary archive and runs through `verify_panel_summaries.py`; it is not replaced by the packaging tests.

Document generation applies the author's current [plain review format](docs/MANUSCRIPT_FORMAT.md), with figures beside the relevant results. This presentation update preserves the version 0.1.0 scientific inputs.

Before committing changes, inspect `git status` and `git diff --cached --name-only`. Input folders, generated documents, figures and tabular data are ignored. Update the version and archive digest together when releasing changed inputs.
