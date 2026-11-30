# Study input data

Data are distributed separately from the code. The input archive is named `Mangrove_Restoration_Input_Data_v0.3.0.zip` (approximately 3 GB). A public deposition URL/DOI has not yet been assigned; obtain the accompanying archive from the project before running the workflow. No public download is implied by this repository alone.

The archive may be delivered as seven numbered binary parts (`.zip.part01` to `.zip.part07`). If so, download all parts into one directory and concatenate them in numeric order before extraction:

```bash
cat Mangrove_Restoration_Input_Data_v0.3.0.zip.part0? > Mangrove_Restoration_Input_Data_v0.3.0.zip
```

Each part and the complete ZIP have SHA-256 identities in [config/data_release.json](../config/data_release.json). Numbered parts are pieces of one ZIP, not independently extractable archives.

From the repository root:

```bash
mkdir -p data
unzip /path/to/Mangrove_Restoration_Input_Data_v0.3.0.zip -d data
python run_analysis.py --inputs data/inputs.json --out local_runs/00_manuscript
```

The archive opens directly to `inputs.json`, `metadata/`, `indices/`, `taxonomy/`, `functional/`, `genes/`, `cycles/`, `field/`, `enrichment/` and `references/`. `checksums.sha256` identifies the distributed numerical inputs; verify after extracting with `cd data` followed by `sha256sum -c checksums.sha256`.

An editable path template is in [config/inputs.example.json](../config/inputs.example.json). Keep paths relative to the configuration file when moving the input directory. Full file meanings and upstream boundaries are in the [data dictionary](../docs/DATA_DICTIONARY.md).

No tables of previous model results, test statistics, manuscript text or figure images are required. Do not commit the input archive or extracted datasets to GitHub.
