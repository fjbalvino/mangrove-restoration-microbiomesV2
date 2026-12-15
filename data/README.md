# Study input data

The data folder below covers the R release. The integrated analyses also require the canonical metadata, Kaiju species counts and the [private matrix bundles](../workflow/05_functional_reference/35_38_local_synthesis/README.md). Supplementary Data 1 is a numerical release, not a substitute for these inputs.

Download the complete [data folder](https://drive.google.com/drive/folders/1QZ5NGPbfG17Sf6_VOWfRJA8NK82mHVjz) and place it at the repository root. The configuration must be at `data/inputs.json`. The folders and file paths are already arranged for the workflow; no part concatenation or conversion is needed.

Install the [R environment](../environment/README.md) and run from the repository root:

```bash
Rscript run_analysis.R --inputs data/inputs.json --out local_runs/00_manuscript --workers 2
```

The folder includes metadata, index calibration data, taxon counts and lineages, KO/PFAM matrices, full per-sample gene counts and annotations, process definitions for all five cycles, field measurements and annotation references. It also includes the original sampling map and 21 photographs in `field_context/`; the configuration includes them for Figures S1–S5.

[The data dictionary](../docs/DATA_DICTIONARY.md) explains fields, units and the boundary at quantified counts and matrices. Raw FASTQ and the upstream mapping/aggregation inputs are outside this delivery. Previous model fits and manuscript text are not analytical inputs.

Release 0.5.0 reconciles salinity in the metadata and MHI calibration with the original field measurements. Environmental indices use 19 variables, including one volume-corrected representation of the ammoniacal-nitrogen assay. Sample membership and restoration-stage assignments are unchanged. [Release metadata](../config/data_release.json) identifies this delivery. `FILE_MANIFEST.tsv` gives file sizes and SHA-256 hashes; an optional integrity check, run inside `data/`, is `sha256sum -c checksums.sha256`.

This is the project Drive delivery, not yet a public repository deposition with a DOI. Large data files and images remain outside GitHub.
