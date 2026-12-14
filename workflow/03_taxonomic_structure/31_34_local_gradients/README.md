# Local restoration gradients in Kaiju and MAGs

[Guía en español](README_ES.md) · [Taxonomic structure](../README.md) · [Upstream MAG quantification](../../../upstream/mag_quantification/README.md)

How do the microbial community and individual taxa vary across restoration conditions at each locality and sediment depth? This workflow starts with quantified matrices for 51 metagenomes in 17 sediment profiles. It reconstructs the analyses behind Tables 1–2 and Figures 1–4 of the **local gradient report (34)**. These numbers refer to that report only. The existing manuscript runner, Kraken analysis, HI calibration and [Kaiju–KO comparison](../26_taxonomy_function/README.md) run separately.

## Reproduce from the repository root

These commands use Bash and Python 3.12 in a virtual environment. The timestamp uses the IANA time zone database supplied by the operating system or the Python tzdata package. Matplotlib supplies the DejaVu Sans font. The study data are distributed separately by the project team. Extract the input folders from `31_MAGs_locales_dos_versiones_reproducible.zip` and `32_Kaiju_analisis_local_reproducible.zip` under `data/`, or pass the paths to their existing `inputs/` folders. No previous result directory, manuscript, classification run or fitted model is required.

```bash
section=workflow/03_taxonomic_structure/31_34_local_gradients
python3.12 -m venv local_runs/venv_gradients
source local_runs/venv_gradients/bin/activate
python -m pip install -r "$section/requirements.txt"
python "$section/test_gradients.py" -v

mags=data/31_MAGs_por_sitio_y_profundidad/inputs
kaiju=data/32_Kaiju_local_reproducible/inputs
python "$section/run_all.py" --mags "$mags" --kaiju "$kaiju" --check-inputs
python "$section/run_all.py" --mags "$mags" --kaiju "$kaiju"
```

The synthetic tests work without study data. The preflight compares SHA-256 digests with [the matrix manifest](inputs.json) and [the repository metadata contract](../../../config/canonical_metadata.json). Both input directories must contain the same reviewed metadata. Both options can point to one directory containing the nine unique files. Missing or changed files stop the run. Use ordinary Python with assertions enabled.

The default destination is `local_runs/34_local_gradients_YYYYMMDD_HHMMSS/` in Mexico City time. Pass `--out PATH` to choose a new directory. The runner refuses to overwrite a run. Each analysis has a numbered and timestamped subdirectory and sibling log. A successful run writes `run_summary.json` with the four relative paths. Treat output directories as private study data.

## Input contract

| Folder | File | Measurement or purpose |
| --- | --- | --- |
| Both | `metadata_restauracion_manglares.csv` | Sample ID, profile, locality, depth, stage, restoration year and sequencing effort |
| MAGs | `29_MAG_counts_95id_90aln.tsv` | Individual reads recruited to 1,540 representatives at ≥95% identity and ≥90% aligned length |
| MAGs | `29_MAG_taxonomy.tsv` | Representative ID, taxonomic label and GTDB lineage, including unresolved ranks |
| MAGs | `06_MAG_covered_fraction_95id_90aln.tsv` | Fraction of each genome covered in each sample |
| MAGs | `06_MAG_relative_abundance_pct_95id_90aln.tsv` | Coverage-based relative abundance for sensitivity checks |
| MAGs | `06_MAG_conteos_95id_90aln_breadth50.tsv` | Counts masked where genome breadth is below 50% |
| MAGs | `95id_75aln_05_MAG_count.tsv` | Alternative 75% aligned-length threshold |
| Kaiju | `13_Kaiju_especies_conteos_pares.tsv` | Assigned read pairs for 22,220 bacterial and archaeal species taxids |
| Kaiju | `13_taxonomia_especies.tsv` | NCBI taxid, name, rank and lineage |

Rows identify features and columns identify samples in each count matrix. The auxiliary MAG matrices also carry a cluster ID. Profiles are matched by metadata, never by MAG assembly origin or a sample name suffix. Kaiju retains provisional species names and excludes unclassified pairs, assignments unresolved to species and the pooled viral category. Its denominator is the retained catalogue. A MAG can lack a species name. The two methods use different units and catalogues.

## What the scripts calculate

1. [31](31_local_MAG_trends.py) and [32](32_local_Kaiju_trends.py) use the [same scoring functions](trends.py) for Carmen, Cozumel and Tuxpan at 5, 20 and 40 cm. They fit no common site trend. Replication comes from profiles. Within a locality and depth there is one profile per stage, except for two Intermediate profiles in Carmen and Cozumel. Depths of a profile are never counted as independent restoration replicates.
2. The report uses `reference_four_groups`. It orders Degraded, Early, Intermediate and Advanced. The single Conserved sample at the same locality and depth supplies a reference outside the test. For feature counts the response is the difference in log₂ proportions between sample and reference, with each proportion equal to `(count + 1) / (total + catalogue size)`. For the community, compute Euclidean distance between vectors of centred natural logs of counts plus one. Average individual distances within stage. Compare directions within catalogues because raw distances depend on dimension.
3. The comparison `five_groups` adds Conserved as the fifth ordered group and uses centred log ratios (CLR). [33](33_evaluate_gradient.py) crosses both scales and both stage counts, checks reference matching, recomputes distances, and evaluates the effect of each Intermediate profile and six Kaiju transformations. The example for *Bauldia litoralis* uses taxid 665467 to trace one illustration across depths. It does not determine the ranking.
4. [34](34_integrate.py) checks that both catalogues have identical sample and reference assignments. It reconstructs the [tables](tables34.py) and [figures](render34.py) from the four-stage results. The renderer uses the original report layout as a guide. All plotted values and labels come from the computed observations and rankings.

### Tests and selection

The two-sided exact Jonckheere–Terpstra test enumerates the distinct stage assignments within a locality and depth. The signed score counts concordant minus discordant cross-stage pairs. Response ties contribute zero. The P value is the fraction with absolute score at least as large as observed, including the observed assignment. With four stages there are 60 assignments in Carmen and Cozumel and 24 in Tuxpan. With five stages there are 360 and 120, respectively. The test assumes independent profiles and exchangeability within a cell under the null.

Benjamini–Hochberg adjustment includes all features within a matrix, locality and depth. Locally undetected features receive P = 1. Each matrix has a separate family of nine community tests. Local Benjamini–Yekutieli and pooled nine-cell BH adjustments provide secondary checks. For the decomposition, squared feature-level CLR differences sum to squared community distance.

A monotonic sequence has no reversed step within tolerance 1e-12 and distinct endpoints. Only the displays require a raw mean proportion ≥0.01% in at least two stages. The ranking treats each locality, depth and direction separately. In the four-stage analysis it first prioritizes support in Conserved. Support means ≥100 assigned pairs for Kaiju or ≥50% genome breadth for MAGs. Next come the number of supported stages capped at two (all profiles must pass), sensitivity agreement, ordering of individual cross-stage pairs, absolute endpoint change and ID. Kaiju counts how many of six transformations preserve direction. MAGs use agreement with coverage-based proportions at offset 1e-6. No P value enters selection.

Both analyses test count offsets 0.5 and 5. Kaiju also restricts features to ≥26 samples and ≥10 pairs overall, then separately checks proportion offsets 1e-7, 1e-6 and 1e-5. MAGs check 75% aligned length, a 50% breadth mask and three analogous coverage offsets. Globally zero features removed during sensitivity transformations return to their test families with P = 1.

### Outputs and interpretation

| Step | Files and use |
| --- | --- |
| 31, 32 | Both variants include full tests, observations, means, exact assignments, sensitivity tables, rankings and selected cases. The four-stage folder also has community distances and CLR contributions. [Validation](validate.py) checks the transformations, adjusted P values, means and distance decomposition. |
| 33 | `resumen_patrones.csv`, `patrones_por_sitio.csv`, `distancias_y_sensibilidad.csv` and `Bauldia_litoralis_Cozumel.csv` |
| 34 | `table_1.csv` gives endpoint distances and q for the entire ordered test. `table_2.csv` counts eligible monotonic examples by direction. `selected_examples.csv` links each panel to its ID, stage means, support and q. `diagnostics.csv` records sensitivity and coverage counts. |
| 34 | `figure_1` shows community distances. Figures 2–4 show examples for Carmen, Cozumel and Tuxpan respectively. Each figure is available as 600 dpi PNG and vector PDF. |

Each row in the display totals is a feature–locality–depth combination. A taxid can recur at multiple depths. The selected examples illustrate observed trends. The analysis does not estimate IndVal, validate indicator species, infer absolute abundance or measure recovery rates. One local reference cannot establish natural variation among conserved profiles. A change in relative abundance can cross or move away from the reference. Even a smaller endpoint distance can coexist with intermediate reversals.
