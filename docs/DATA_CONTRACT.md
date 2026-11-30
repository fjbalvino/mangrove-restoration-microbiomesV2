# Local data contract

The authorized archive is `Mangrove_Restoration_ISME_Supplementary_Data_1_v0.1.0.zip`. Its SHA-256 and byte count are pinned in `config/bundle.json`. The ZIP has a single `Supplementary_Data_1/` root and an internal `provenance/SHA256SUMS.tsv` covering every other member.

The importer installs only local, ignored inputs: `source_data/`, `provenance/`, `documents/manuscript.md` and `inputs/editorial_content.json`. It does not import executable archive code, existing figures or generated Word files. The JSON is obtained by literal parsing of the archived editorial constants.

Key input groups:

- `sample_design.tsv`: authoritative sample, plot, locality, stage and depth mapping.
- Five `*_normalized.tsv` matrices, `catalogue_eligibility.tsv` and `profundidad_437_sensibilidades.tsv`: independent paired-depth verification.
- `ordination_coordinates.tsv`, community, diversity, core and reference summaries: frozen inputs to figures.
- Environmental plot–horizon means and the discrepancy record: sediment context and scaling.
- `provenance/source_snapshots/`: frozen source paragraphs used to reproduce reported environmental aggregates.
- `catalogo_kegg.tsv`, `operational_rules.tsv`, process definitions and eligibility records: component coverage and interpretation.
- `documents/manuscript.md` and editorial constants: document text, references, captions and extended methods. They are distributed in Drive, not committed to Git.

Original Spanish column names are intentional. The extraction script preserves archived values and source precision; it does not harmonize uncertain assay units or replace current metadata with older server releases. All output folders are ignored by Git. A new data release requires a new archive digest and documented version change.
