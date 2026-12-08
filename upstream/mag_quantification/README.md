# MAG abundance quantification

[Español](README_ES.md) · [Methods and metric definitions](METHODS.md) · [Recorded run](provenance/05_run_manifest.json) · [Repository](../../README.md)

This section documents competitive read mapping to the global, dereplicated MAG catalogue and construction of MAG × sample and taxon × sample matrices for the 51 restoration metagenomes. The catalogue contains **1,540 representatives: 1,339 Bacteria and 201 Archaea**. Taxonomy is attached to the representative genome, not inferred from its sample of origin.

This is an independent upstream workflow. `run_analysis.R` continues to use its existing quantified inputs; adding this section does not replace the manuscript taxonomic data, recalculate HI, or add an automatic R analysis section. Functional KO/PFAM quantification has a different reference and counting rule, documented in [QUANTIFICATION.md](../../docs/QUANTIFICATION.md).

## Source code and provenance

| File | Role |
| --- | --- |
| [scripts/pilot_core.py](scripts/pilot_core.py) | Exact helper imported by the executed cohort script; also contains the corrected stage-04 pilot, reference construction, mapping, BAM validation and CoverM calls |
| [scripts/05_cuantificar_MAGs_51.py](scripts/05_cuantificar_MAGs_51.py) | Exact stage-05 cohort script: imports the completed pilot, processes the remaining samples sequentially, resumes compatible checkpoints and builds the matrices |
| [scripts/06_auditar_matrices_MAGs.py](scripts/06_auditar_matrices_MAGs.py) | Independent post-run audit: reconstructs the tables from raw CoverM outputs and exports the taxonomy/count master table |
| [provenance/05_run_manifest.json](provenance/05_run_manifest.json) | Versions, parameters, sample order, reference hashes, input-bundle hashes and audit summary |
| [provenance/code_sha256.tsv](provenance/code_sha256.tsv) | SHA-256 of the three published Python files |

The stage-05 script and its helper are preserved byte for byte from the completed run archive. Script 06 was written after that run to audit its outputs. The historical shell launchers, which staged the input bundle and started the Python processes, are not included here; the substantive executed Python code is included. The commands below describe how to stage a new stage-05 invocation using the existing validated bundle.

## What the completed run produced

The run `05_cuantificar_MAGs_51_20261207_165458_4125255` completed on **2026-12-08 at 05:57:54, America/Mexico_City**. CC3_2 reused the completed stage-04 pilot; 50 further samples were processed. The run took 46,964.11 seconds (13 h 02 min 44 s).

- 51 samples, each quantified at 95% identity with either 75% or 90% minimum aligned read length.
- 102 raw CoverM tables; all 1,540 MAG rows retained in each table, including measured zeros.
- 98 matrices: 49 per alignment filter (seven MAG metrics and 42 taxonomic aggregations).
- All 1,633 checksummed files in the review archive verified; 4,568 independent audit checks passed, with documented rounding and taxonomy qualifications.

At 95/90, mean recruitment per sample was 31.4945% of filtered individual reads. The mean number of MAGs covering at least 50% of their reference length was 281.76 per sample. These are descriptive coverage summaries, not cell counts or validated ecological presence calls. See [audit qualifications](METHODS.md#audit-and-interpretation-limits).

## Required data and input bundle

Cloning this repository provides the code and documentation. Mapping additionally requires the project FASTQ files, fastp reports, source MAG FASTAs, taxonomy/manifests, and the validated pilot reference and BAM. They are retained with the project data and are not embedded in GitHub or asserted to be part of the manuscript Drive release.

The stage-05 script accepts only `--out`. It loads the following files from `OUT/insumos/`; their hashes are checked against `config.json`:

| Input | Meaning |
| --- | --- |
| `config.json` | Versions, resource limits, pilot paths, parameter values and expected hashes |
| `metadata.csv` | Canonical 51-sample metadata, including filtered fastp read counts |
| `lecturas_51.tsv` | Ordered sample IDs, R1/R2 paths and sizes, expected pairs and fastp report hashes |
| `representantes.tsv` | Representative FASTA paths, cluster IDs, lengths and file sizes |
| `taxonomia_representantes.tsv` | Representative GTDB classifications, rank fields and conflict flags |
| `discrepancias_GTDB.tsv` | Previously identified member–representative taxonomy discrepancies |
| `manifest_1540.tsv` | Unique MAG IDs, lengths, contig counts and FASTA hashes |
| `reference_summary.json` | Frozen FASTA/index locations, hashes, reference size and index-part count |
| `pilot_summary.json` | Completed CC3_2 pilot summary |
| `pilot_core.py` | The exact helper published in this directory |

Stage 05 also verifies the original stage-04 evidence at `config.pilot_root`, including the BAM header, summary, fingerprints and both raw CoverM tables. A review archive alone lacks the large files needed to repeat mapping. Read the source preflight before relocating data: changing only a path in one file is insufficient because configurations, manifests and checkpoints are linked by hashes.

## Reproduce the audit without remapping

Use the completed review archive, not the full server run directory: the auditor expects the archive's exact file inventory, which deliberately excludes BAM and FASTQ files. The output directory must not already exist. Run from the repository root:

```bash
python3 -m pip install -r upstream/mag_quantification/requirements-audit.txt

ARCHIVE=/path/to/revision_coverm_51.tar.gz
STAMP=$(TZ=America/Mexico_City date +%Y%m%d_%H%M%S)
EXTRACT="$PWD/local_runs/06_audit_inputs_$STAMP"
mkdir -p "$EXTRACT"
tar -xzf "$ARCHIVE" -C "$EXTRACT"

python3 upstream/mag_quantification/scripts/06_auditar_matrices_MAGs.py \
  "$EXTRACT/05_cuantificar_MAGs_51_20261207_165458_4125255" \
  "$PWD/local_runs/06_auditar_matrices_MAGs_$STAMP"
```

The audit uses Python ≥3.10, NumPy and pandas; it does not run CoverM or execute code from the input archive. It writes `06_controles.tsv`, matrix comparisons, precision checks, summary tables, the unchanged metadata file, and `06_MAGs_taxonomia_conteos_95id_90aln.csv`. The last file contains annotation fields followed by the 51 sample count columns, without a breadth cutoff. Failed or absent samples are never filled with zeros.

## Repeat stage 05 on the original server

The existing results have passed review; repeating mapping is not necessary to use them. The following command is for an intentional new run with the original data and validated pilot still available. It stages a **new** directory, reuses the frozen input bundle and preserves the original completed run. Linux, the pinned executables and adequate resources are required.

```bash
PROJECT=/home/fjbalvino/MAGs_restauracion/Taxonomia_por_muestra
SOURCE_RUN="$PROJECT/Resultados/05_cuantificar_MAGs_51_20261207_165458_4125255"
STAMP=$(TZ=America/Mexico_City date +%Y%m%d_%H%M%S)
OUT="$PROJECT/Resultados/05_cuantificar_MAGs_51_$STAMP"

mkdir -p "$PROJECT/Logs"
mkdir "$OUT"
cp -a "$SOURCE_RUN/insumos" "$OUT/insumos"
cp upstream/mag_quantification/scripts/pilot_core.py "$OUT/insumos/pilot_core.py"
cp upstream/mag_quantification/scripts/05_cuantificar_MAGs_51.py "$OUT/"

python3 "$OUT/05_cuantificar_MAGs_51.py" --out "$OUT" > "$OUT/log.txt" 2>&1
```

Resume an interrupted, unchanged run by invoking the same Python command with the same `OUT`; retain its earlier console log under a separate filename before redirecting a resumed invocation. A lock at `PROJECT/Logs/05_cuantificar_MAGs.lock` prevents overlapping stage-05 processes. The code validates the workflow hash, input file size/mtime, BAM state/index and table hashes before reuse. It does not silently treat a failed sample as completed.

For an independently prepared catalogue or relocated project, create a separately validated input bundle and pilot. The published historical scripts deliberately enforce this project's versions, hashes and dimensions; they are not a generic single-command metagenome pipeline.

## Checks for the published source

```bash
python3 -m py_compile upstream/mag_quantification/scripts/*.py
```

The main scientific check is the archive audit above. Mapping was executed on Landalab; publication of these files did not rerun mapping. The existing repository R checks apply to the statistical workflow.
