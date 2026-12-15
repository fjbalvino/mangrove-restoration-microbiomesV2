# Mangrove restoration microbiomes V2

Reproducible analysis code for the same mangrove-restoration manuscript, organized by scientific question. Version 0.5.0 rebuilds environmental indices, gene selection, models, five main figures, three analytical supplementary figures and the numerical sections of Table 1 and Tables S1–S10. A separate renderer assembles five supplementary context figures from the original sampling map and field photographs from the study data.

The analysis uses 51 metagenomes from 17 plots sampled at 5, 20 and 40 cm. Locality, restoration stage and repeated depths remain explicit throughout the workflow.

[Instrucciones en español](README_ES.md) · [Methods and defaults](docs/METHODS.md) · [Manuscript-to-code map](docs/MANUSCRIPT_WORKFLOW.md) · [Input dictionary](docs/DATA_DICTIONARY.md) · [Functional quantification](docs/QUANTIFICATION.md) · [MAG abundance quantification](upstream/mag_quantification/README.md)

## Run the manuscript

Download the complete [data folder](https://drive.google.com/drive/folders/1QZ5NGPbfG17Sf6_VOWfRJA8NK82mHVjz), place it at the repository root as `data/`, install the [R environment](environment/README.md), and run:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --workers 2
```

The data folder already includes the original sampling map and photographs for Figures S1–S5. `inputs.json` supplies their path; no extra archive or command option is needed.

This executes `00 → 01 → 02 → 03 → 05 → 06 → 09 → 10 → 08`. Figures are saved as 600-dpi PNG and vector PDF in `local_runs/00_manuscript/figures/`; tables are saved in `local_runs/00_manuscript/tables/`. Models, matrices and plot-level numerical outputs are retained alongside them.

## Analysis workflow

| Directory under `workflow/` | Purpose | Manuscript outputs |
| --- | --- | --- |
| [00_preflight](workflow/00_preflight) | Check sample identities, matrix alignment and complete depth profiles | Table 1, S1 |
| [01_environment_indices](workflow/01_environment_indices) | Rebuild environmental axes, MHI and HI; analyse field measurements | Figure 1; S2, S8A, S10 |
| [02_metagenomics](workflow/02_metagenomics) | Prepare KO/PFAM matrices; filter full gene counts and calculate CLR before variable-gene selection | Inputs for composition, gene models and cycles |
| [03_taxonomic_structure](workflow/03_taxonomic_structure) | Diversity, taxonomic composition and joint taxonomic/functional comparisons; optional distributional screening | Figures 2A–C, S6; S3, S6 |
| [04_taxonomic_change_points](workflow/04_taxonomic_change_points) | Global and depth-specific TITAN2 | Optional analysis; outside the current manuscript |
| [05_functional_reference](workflow/05_functional_reference) | Functional composition, conserved-reference repertoire and reference proximity | Figures 2D, 5; S3D, S4, S7 |
| [06_gene_associations](workflow/06_gene_associations) | Fit gene CLR mixed models with common and depth-specific environmental associations | Figure 3A; S8B–D |
| [07_networks](workflow/07_networks) | Document exclusion of networks from the current manuscript | No active analysis |
| [08_figures_tables](workflow/08_figures_tables) | Assemble figures and tables from newly computed numerical results | Figures 1–5, S1–S8; Table 1, S1–S10 |
| [09_environment_enrichment](workflow/09_environment_enrichment) | KO/PFAM overrepresentation and potential KEGG modules by environmental axis and sign | Figure 3B; S8E–F |
| [10_functional_cycles](workflow/10_functional_cycles) | Carbon, nitrogen, sulfur, phosphorus and methane/C1; stage tests, paired depth contrasts and quantification sensitivity | Figure 4, S7–S8; S5, S7, S9 |

Joint community quantities are calculated once in module 03 because the three data layers share the same nine-test correction family. Module 05 adds the R sensitivity, dispersion and reference models. [The display map](docs/MANUSCRIPT_WORKFLOW.md) identifies these shared dependencies explicitly.

## Work section by section

Use the same output directory and add `--resume` after the first command:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --sections 00,01
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --sections 02,03,05 --resume
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --sections 06,09,10,08 --resume --workers 2
```

`--resume` skips completed sections recorded in `run_summary.json`. It does not resume an interrupted model halfway through; after a failed section, retain its log and use a fresh run directory for a clean rerun. Do not modify inputs within a run. Start a new output directory for different data or settings. Omitting `--out` creates `local_runs/00_manuscript_YYYYMMDD_HHMMSS`.

To redraw one completed figure without rerunning models:

```bash
Rscript workflow/08_figures_tables/render_figures.R   --run local_runs/00_manuscript --figures Figure_3_environmental_functions
```

To run the optional TITAN2 analysis after modules 00 and 01:

```bash
Rscript environment/install_R.R --titan
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --sections 04 --resume
```

## Local restoration gradients with Kaiju and MAGs

[Analyses 31–34](workflow/03_taxonomic_structure/31_34_local_gradients/README.md) compare each locality and depth with its own Conserved reference. The standalone Python runner checks the quantified inputs and rebuilds the exact trend tests, sensitivity analyses, two tables and four figures of the local gradient report. [Spanish instructions](workflow/03_taxonomic_structure/31_34_local_gradients/README_ES.md) include the commands. This section uses separate external inputs and leaves the R workflow unchanged.

## Similarity to local conserved sediments

[Analyses 35–38](workflow/05_functional_reference/35_38_local_synthesis/README.md) connect the species and MAG comparisons with sediment chemistry, KO and Pfam composition and individual functional markers. This Python module builds Figure 3 of the working document and includes a separate renderer for Supplementary Figures S9 and S10. Use the [display map](docs/MANUSCRIPT_WORKFLOW.md#local-reference-synthesis) to locate the source tables and the [Spanish guide](workflow/05_functional_reference/35_38_local_synthesis/README_ES.md) for input checks and commands. The module uses quantified samples and runs separately from the R workflow.

## MAG abundance quantification

The [upstream MAG section](upstream/mag_quantification/README.md) documents competitive mapping of the 51 filtered metagenomes to 1,540 dereplicated Bacteria and Archaea representatives. It includes the executed Python code, minimap2/CoverM parameters, metric definitions, taxonomy aggregation, an independent matrix auditor and run provenance. [Spanish documentation](upstream/mag_quantification/README_ES.md) is also available.

This upstream workflow is separate from `run_analysis.R`. It does not replace the manuscript's existing taxonomic inputs or HI calibration. Repeating mapping requires the original FASTQ/reference files and validated input bundle; auditing the completed matrices requires only the review archive and the documented Python dependencies.

## Data and reproducibility boundary

The [data folder](https://drive.google.com/drive/folders/1QZ5NGPbfG17Sf6_VOWfRJA8NK82mHVjz) contains measurements, taxon counts, corrected KO/PFAM count/RPK matrices, complete per-sample gene count/RPK exports, annotations, index calibration data and field images. See [data access](data/README.md). This is the project Drive delivery; a public data-deposit DOI has not yet been assigned.

The workflow starts from quantified matrices and counts. It does not claim to rerun FASTQ trimming, mapping, reference construction or nucleotide-unit-to-function aggregation. The supplied functional matrices are the input boundary for that part of the analysis. HI uses its original fixed taxonomic CLR calibration, while its residualization, PCA and sign orientation are recomputed. No previous fitted models, manuscript paragraphs or figure values are analytical inputs.

GitHub contains code, configuration and documentation. Input data are distributed separately; generated models, tables and figures are kept outside version control.

## Check the software

```bash
Rscript tests/test_workflow.R
Rscript environment/check_syntax.R
```

The tests check numerical transformations, filtering, sample alignment, pathway logic, bootstrap weights and batched REML/Satterthwaite calculations against independent calculations and equivalent lmerTest fits. They do not substitute for running the study data. Scientific input and design checks remain in the analysis code.

[Scripting sources and citation](docs/SOURCES.md)

