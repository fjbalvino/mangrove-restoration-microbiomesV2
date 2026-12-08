# Processing and definitions for MAG abundance matrices

[Execution and inputs](README.md) · [Español](README_ES.md) · [Run provenance](provenance/05_run_manifest.json)

## 1. Catalogue and sample identity

The mapping reference contains the **1,540 representatives from the global_v2 dereplicated catalogue**, spanning Bacteria and Archaea. The catalogue and its membership were established upstream; this quantification does not repeat assembly, binning, dereplication or GTDB classification. Hashes of the upstream dRep Bdb, Cdb, Wdb and genomeInfo files are retained in the run provenance.

Every one of the 51 samples was mapped against the same complete reference. A representative's recovery in a particular assembly does not determine its quantified occurrence in other samples. The representative's GTDB classification is joined by unique MAG ID, and cluster membership is retained as a separate annotation. Five known clusters with member–representative rank discrepancies remain flagged.

The canonical sample order is CC1–CC6, CZ1–CZ6, and TX1/TX3/TX4/TX5/TX6, each with suffixes `_1`, `_2`, `_3`. These are 18 Carmen, 18 Cozumel and 15 Tuxpan samples. The exact 51 identifiers are recorded in the manifest. This stage checks sample identity and sequencing counts; it does not refit restoration or depth models.

Input reads are the paired **filtered** FASTQ files from fastp. The denominator for sample `s`, `N_s`, is `summary.after_filtering.total_reads` in its fastp JSON: individual read ends, R1 + R2. Expected pairs are `N_s / 2`. The manifest, canonical metadata and fastp reports must agree. The first 100 FASTQ pairs are checked for valid records and synchronized names, and file fingerprints are stored. This prefix check is not a full-file read-name synchronization audit.

## 2. Frozen competitive reference

`pilot_core.freeze_reference` sorts representative FASTAs by genome ID, preserves their nucleotide sequences (uppercase), wraps sequence lines at 80 bases, and assigns globally unique headers of the form `MAG_ID|0000001`. The original source FASTAs are retained. Three outputs establish identity:

- `catalogo_1540.fna`: concatenated nucleotide reference.
- `genome_definition.tsv`: **headerless**, two columns `MAG_ID<TAB>reference_contig_ID`.
- `manifest_1540.tsv` and `contig_correspondence.tsv`: genome lengths, sequence/file hashes and original-to-reference contig correspondence.

The reference has **575,286 contigs and 4,412,130,051 bp**. Genome IDs are unique, every reference contig maps to exactly one MAG, and summed contig lengths must equal the manifest lengths.

Minimap2 **2.17-r941** built one index part, explicitly checked in the index log:

```bash
minimap2 -x sr -I 8G -t 16 \
  -d "$REFERENCE_DIR/catalogo_1540.mmi" "$REFERENCE_DIR/catalogo_1540.fna"
```

The reference FASTA, index and contig-to-MAG definition hashes are stored in [05_run_manifest.json](provenance/05_run_manifest.json). Stage 05 verifies these files before reusing the pilot index. All samples use this single competitive catalogue; mapping separately to each MAG is not the executed procedure.

## 3. Alignment and BAM validation

For each sample, minimap2 maps both read files in paired-end short-read mode. Samtools **1.12** sorts the complete alignment stream, retaining unmapped read records:

```bash
minimap2 -ax sr --secondary=no -t 16 \
  "$REFERENCE_DIR/catalogo_1540.mmi" "$R1" "$R2" |
  samtools sort -@ 4 -m 1G -T "$TMP_PREFIX" -o "$BAM" -

samtools quickcheck -v "$BAM"
samtools view -H "$BAM"
samtools flagstat -@ 4 -O json "$BAM"
samtools index -@ 4 "$BAM"
```

These excerpts use shell variables for readability; the Python runner supplies the recorded absolute paths and checks **both** processes' exit statuses. The actual thread settings were 16 for minimap2 and four additional sort threads, with 1 GiB requested per sort thread. Samples run sequentially. The code can reduce mapping threads according to CPU allocation; effective parameters are saved.

BAM validation requires coordinate sort order and exact reference names/lengths. Primary records are calculated as `total − secondary − supplementary` across both flagstat QC groups. This must equal `N_s`; read1 and read2 totals must each equal the expected pair count. No secondary alignments may be present. Supplementary alignments can exist in the BAM and are excluded by CoverM below.

There is **no minimum MAPQ filter** and **no proper-pair-only restriction**. A primary alignment can still be ambiguous among similar genomes. The workflow does not apply a fragment-level consensus between mates or redistribute ambiguous mappings with an abundance model.

## 4. CoverM quantification

CoverM **0.6.1** reads the validated sorted BAM and the headerless genome definition. The same BAM is quantified twice, using aligned read-length cutoffs of 75% and 90%, both at 95% identity:

```bash
for ALIGNED in 75 90; do
  coverm genome \
    --bam-files "$BAM" \
    --genome-definition "$REFERENCE_DIR/genome_definition.tsv" \
    --methods count mean covered_bases length relative_abundance \
    --min-read-percent-identity 95 \
    --min-read-aligned-percent "$ALIGNED" \
    --min-covered-fraction 0 \
    --contig-end-exclusion 0 \
    --exclude-supplementary \
    --threads 8 \
    --output-format dense \
    --output-file "$TABLE_DIR/05_coverm_95id_${ALIGNED}aln_raw.tsv"
done
```

With `--bam-files`, this CoverM version must **not** also receive `--reference`; contig lengths are already available in the BAM header. The corrected pilot and cohort use the command above. No additional contig-end bases are excluded. A zero minimum covered fraction preserves low-breadth measurements for subsequent explicit filtering.

The 95/90 results are the configured reference for review, with 95/75 retained as sensitivity. The same genomes and sample denominators are used in both. The script requires that the stricter filter never increases read count or covered bases for any MAG–sample combination.

## 5. Metrics and denominators

Let `c_gs` be the passing individual read count for MAG `g` in sample `s`, `b_gs` its covered reference bases, `L_g` its canonical genome length, `m_gs` its mean depth, and `R_s` the total passing mapped reads. The following metrics are intentionally distinct:

| Output field | Definition | Interpretation |
| --- | --- | --- |
| `count` | `c_gs`, CoverM `Read Count` | Individual mapped read ends; not read pairs, fragments or cells |
| `mean` | `m_gs`, CoverM `Mean` | Mean alignment depth over the MAG |
| `covered_bases` | `b_gs` | Number of reference positions covered by at least one accepted alignment |
| `length_bp` | `L_g`, from the frozen manifest | Canonical length, including reference sequence without aligned reads |
| `covered_fraction` | `b_gs / L_g` | Fraction of genome length covered, 0–1 |
| `read_fraction_of_input_pct` | `100 × c_gs / N_s` | Percentage of all filtered read ends assigned to this MAG |
| `relative_abundance_pct` | approximately `100 × (m_gs / Σ_g m_gs) × (R_s / N_s)` | CoverM relative abundance, based on mean depth and the mapped fraction; finite-precision values are preserved |
| `detected_breadth10` / `detected_breadth50` | `count > 0` and `covered_fraction ≥ 0.10` / `0.50` | Operational breadth indicator; not independently validated biological presence |

CoverM's `unmapped` row accounts for reads that do not pass the mapping criteria against the catalogue. Its relative percentage plus the MAG percentages is checked for numerical closure near 100%. Genome abundances therefore need not sum to 100% on their own. A read fraction and a mean-depth-based relative abundance must not be substituted for one another, even when they have the same percentage scale.

Canonical manifest lengths are used for breadth. CoverM can report a length of zero for an entirely zero-count MAG; this is accepted only with zero count and zero covered bases, and the canonical length remains available for calculation. Negative, nonfinite or inconsistent values cause failure.

The means reported across metagenomes give each sample equal weight. Dividing pooled recruited reads by pooled input reads instead weights samples by library size; the two summaries are separately labeled. Individual MAG counts must not be divided by two to create pair counts because mates can be assigned differently.

## 6. Matrix construction and taxonomy

Both filters produce seven MAG × sample matrices: `count`, `mean`, `covered_fraction`, `relative_abundance_pct`, `read_fraction_of_input_pct`, `detected_breadth10`, and `detected_breadth50`. Each has `mag_id`, `cluster_id` and the same 51 sample columns.

Taxon × sample tables are formed by summing representative-level values across each **full ancestral lineage**, from domain to species. Empty rank labels become `unclassified` under their known ancestors; unknown genera in unrelated families are not merged into a single global unknown genus.

For each of seven ranks, two metrics (`read_count` and `coverm_relative_abundance_pct_retained`) are exported at three MAG-level breadth cutoffs: no cutoff, ≥10% and ≥50%. Together with the seven MAG metrics, this gives `7 + 7 × 2 × 3 = 49` matrices per filter, **98 total**. Output directories are `matrices/95id_75aln/` and `matrices/95id_90aln/`.

The breadth mask is applied separately to each MAG in each sample before summation. Retained CoverM percentages are **not renormalized** after masking. They are sums of the original percentage values and do not represent a fresh CoverM run at a different `--min-covered-fraction` setting. All count aggregations preserve the retained MAG-table count sum.

The complete expected sample set is required before matrix construction. A zero means a measured count of zero, or failure to meet an explicitly labeled breadth cutoff; it does not replace an unprocessed sample.

## 7. Recorded controls and resource use

The corrected CC3_2 pilot tested the command interface on synthetic paired reads, froze the reference and index, and produced a real-sample BAM and both quantifications. Stage 05 validated and reused that pilot, then processed 50 additional samples. Per-sample states retain the workflow hash, FASTQ fingerprints, BAM statistics, table hashes and both filter summaries.

The workflow records commands, exit codes, stderr, stdout, resource measurements and effective settings. It checks the frozen versions and input hashes, FASTQ sizes, fastp denominators, reference consistency, BAM validity, table dimensions, numeric bounds and filter monotonicity. Sample-level checkpoints support restart under the same configuration. Outputs retain the script number in the run name.

The 51 registered BAM sizes sum to **750.19 GB** (decimal), including the reused pilot. Across the 50 newly mapped samples, peak RSS per process reached 20.25 GiB for minimap2, 4.87 GiB for samtools sort and 0.235 GiB for CoverM. These are individual process maxima, not a measured simultaneous total, and exclude pilot index construction. The preflight required 64 GiB available RAM and a conservative disk projection; it was not a benchmark of minimal hardware requirements.

## Audit and interpretation limits

The independent stage-06 audit verified 1,633 file hashes, 51 sample identities and recorded BAM counts, 102 raw/derived CoverM tables, and all 98 matrix reconstructions. It reads the delivered archive, which excludes BAM/FASTQ/FASTA files and the original fastp JSON bytes. It validates recorded evidence and canonical metadata, rather than rereading the original sequencing files. The reused pilot's original command logs are not included in the stage-05 review archive.

Four sample/filter count sums differ from their log totals: TX3_1/75 by +1, TX3_1/90 by +2, TX4_2/75 by −1, and TX6_2/90 by +1 reads. [CoverM 0.6.1 casts ReadCountCalculator values to f32](https://github.com/wwood/CoverM/blob/v0.6.1/src/mosdepth_genome_coverage_estimators.rs#L806); integers above 2^24 are not all exactly representable. These differences are compatible with the precision bounds of the largest MAG counts. Original values are retained; no arbitrary per-MAG correction is made. At 95/90 the summed MAG tables contain 4,010,881,285 reads, versus 4,010,881,282 from the global logs plus pilot total. `06_precision_conteos_vs_log.tsv` records this qualification.

Only **20 representatives have a species assignment** (19 assigned species lineages). Most species-rank rows are unresolved lineages, so the 725 row groups do not represent 725 identified species. At genus rank, 899 representatives are assigned and 641 unresolved. The five previously flagged cluster taxonomy conflicts remain unresolved; quantification does not adjudicate their GTDB classifications.

Coverage supports association with the reference under the stated filters. It does not establish cell abundance, viability, activity, function expression or true absence when a threshold is not met. The reference catalogue represents only part of each metagenome, and primary alignments may be ambiguous among related genomes.

The planned Kaiju comparison requires explicit taxonomy crosswalks and a check of read-versus-pair denominators. CoverM mean-depth abundance and Kaiju classification percentages cannot be treated as interchangeable measurements. This section does not perform that comparison or infer restoration effects from the descriptive coverage summaries.
