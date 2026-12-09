# Current metadata for new restoration analyses

Use **`metadata_restauracion_manglares.csv`** (51 samples, 17 complete profiles, 81 columns).
Its reviewed content hash and schema are recorded in
[`config/canonical_metadata.json`](../../config/canonical_metadata.json).
The investigator-managed data file is external to this code repository. Do not
choose an input by modification time or a filename containing "latest".

The dated expanded metadata and release 0.5.0 inputs are historical source data.
They remain available to reproduce previous manuscript results. The existing
`run_analysis.R` workflow reconstructs that frozen analysis; its output named
`metadata.csv` is not a second current metadata source for new analyses.

## Corrections and measurement levels

The canonical table retains all sequencing fields and reconciles environmental
variables with the verified field workbook. pH is available in all 51 samples.
Salinity is replaced by field means, including the substantive TX4_3 correction
from 0.77557447933333 to 43.27. Five block PCAs, ECI and environmental MHI are
recalculated using the original V2 definitions. Upper-case `_PC2` names replace
legacy `_pc2` names. Sign reversals of a PCA axis alone are equivalent orientations.

`profile_id` identifies the independent profile. Five added fields describe the
workbook's `Sup` record: `field_sup_temperature_c`, `field_sup_salinity_ups`,
`field_sup_ph`, `field_sup_redox_mv`, and `field_inundation_cm`. These are plot-level
three-core means, repeated across the three depths. The chemical Sup measurements
are missing in CC5 and CC6 and remain missing; inundation was recorded as zero.
These additions are not automatically included in PCA/MHI. Instantaneous water
height is not a hydroperiod estimate.

`HI` and `RBMA1` retain their historical Kraken-derived definition and are equal.
They are **not Kaiju-derived indices** and must not be treated as environmental
covariates. MHI is calibrated against conserved references within each locality,
using the original 57-horizon calibration; it is not a ranking across localities.

Nutrient column names and values are preserved, but the final assay units require
protocol confirmation. The two ammonia/ammonium columns are representations of
the same assay, not independent environmental measurements. No unmeasured oxygen,
sulfate, organic matter or organic carbon values have been introduced.

## Validate before joining matrices

```bash
python workflow/01_environment_indices/metadata_current.py \
  /path/to/metadata_restauracion_manglares.csv
```

In Python, call `load_current_metadata` from `metadata_current.py`. Join matrices
by `sample_id` with a one-to-one validation; never rely on row order. Keep
depth nested in `profile_id`, and use `restoration4` as the stage variable.
All measured fields are retained for inspection; not every field belongs in the
same statistical model. Plot-level repeats are not additional independent samples.

## Rebuild and verify

Requires the expanded metadata source (SHA-256 pinned in script 21), the verified
release 0.5.0 inputs, and the Python packages listed in
`requirements-environment-description.txt`.

```bash
python workflow/01_environment_indices/21_consolidate_metadata.py \
  --expanded /path/to/historical_expanded_metadata.csv \
  --release /path/to/release_0.5.0 \
  --out local_runs/21_canonical_metadata_YYYYMMDD_HHMMSS

Rscript workflow/01_environment_indices/21_validate_indices.R \
  /path/to/release_0.5.0 . local_runs/21_canonical_metadata_YYYYMMDD_HHMMSS
```

For the R command, the second argument is the repository root, which contains the
unchanged `workflow/lib/study_io.R` and `workflow/01_environment_indices/build_indices.R` functions.
The verification replaces only row binding with base R; numerical definitions are
unchanged. Current validation: 33 integrity checks and 16 independent R numerical
comparisons passed (maximum absolute difference 3.91e-14, allowing the equivalent
PC2 sign reversal for the moisture block).

The builder writes changed cells, PCA loadings, calibration results and SHA-256
provenance. The reviewed companion dictionary documents all 81 columns. Rebuilding
with another numerical library may give last-decimal differences: validate those
before updating the canonical manifest. Do not silently replace the checksum.

Future corrections should update the same investigator-managed filename and
version history, then this manifest and change record; do not create competing
files labelled final/latest/current.

## All-variable descriptive figures

The accompanying ecological review shows all nine sediment-horizon measurements,
ten landscape fields and five Sup/instantaneous inundation variables. Reproduce
the five descriptive figures with the reviewed script 20 field summary and the
current metadata:

```bash
python workflow/01_environment_indices/21_environment_figures.py \
  --metadata /path/to/metadata_restauracion_manglares.csv \
  --field-scaled /path/to/20_field_scaled_51.tsv \
  --out local_runs/21_environment_figures_YYYYMMDD_HHMMSS
```

Both inputs are checked by content hash; IDs, profile, depth and physical values
must also agree. Nutrient panels are scaled by the cohort assay median, pending
confirmation of final laboratory units. Graphs show observed values, medians and
interquartile ranges; no new significance tests or mechanistic rates are inferred.
