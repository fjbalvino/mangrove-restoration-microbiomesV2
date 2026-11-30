# Reproduction audit — v0.2.0

Completed 29 November 2026, Mexico City time (execution logs use UTC).

## Outcome

Eight figures and all 26 numerical table sections were calculated from study matrices and the original environmental workbook. The complete release validator passed. Figures were rendered as 600-dpi PNG and vector PDF. No result was reconstructed from a manuscript paragraph.

| Check | Observed result |
|---|---|
| Canonical cohort | 51 samples, 17 complete plot profiles; gene metadata agree with the cohort |
| Normalization | All five 497 × 51 matrices exactly match their original numerical counterparts; maximum absolute difference 0 |
| Paired marker tests | 2,185 variant–marker rows independently checked: effects, exact sign tests, Holm values and median intervals |
| Stage tests | All 6,555 rows recomputed with 99,999 bootstrap draws; match the previous numerical release within 1e-8 tolerance |
| Gene inference | 1.2 million model fits recomputed; all three million result rows match the original estimates, P/q values and flags within declared tolerances |
| Independent R gene audit | 714 fits and 1,785 contrasts; zero singularity-classification discrepancies; 28 stable-derivative boundary refits; final PASS |
| R boundary checks | Maximum stable-refit P discrepancy 1.81e-8; original acceptance thresholds retained |
| Environmental models | All 18 Kenward–Roger tests recomputed; maximum P difference 6.06e-8 against original numerical outputs |
| Composition | Original nine global permutation P values reproduced, including the sample-order convention; R preprocessing sensitivities and dispersion recalculated |
| Component rules | 90 rules reevaluated from fragment counts and annotation bounds; 54 shared conserved rules, 52 also shared by degraded plots at 40 cm |
| Software tests | 15 synthetic contract tests passed; Python sources compiled |

The three Figure 3B examples were reconstructed from their actual annotation counts. Fold enrichments are approximately 2.885947 (K21572), 2.086762 (K02027) and 1.834516 (K01179), with primary enrichment q approximately 0.00013694, 0.00637160 and 0.09756439. None persists under stricter gene selection; the first two persist under the single-KO sensitivity. These are selected descriptive annotation enrichments, not process rates.

The release preserves the major numerical findings: 55 downward and one upward primary marker contrast after panel-wide correction; 37 markers supported in all five quantifications; no adjusted primary stage/interaction support. These are observed calculations, not hardcoded inputs to the plots.

## Problems corrected

- Removed the prose extractor and document builder that could reuse numbers from editorial content.
- Replaced illustrative enrichment constants with counts, Fisher tests and complete adjustment families.
- Reconstructed component rules instead of copying their reported totals.
- Reconstructed field values from the workbook instead of formatted document tables.
- Preserved the original plot ordering before permutations; merely retaining the random seed was insufficient.
- Fixed R table-conversion recursion without changing the environmental models.
- Extended stable independent R derivative checks to additional boundary cases identified on this runtime, without relaxing tolerances.
- Added figure/table inventories, analytical hashes, required completeness checks and explicit failure on incomplete numerical runs.

## Meaning of the verification

The verified boundary starts at supplied numerical matrices and field measurements. Raw-read mapping, gene calling and annotation were not repeated. In particular, the selected CLR matrix was used with its original full-catalogue centre; this run did not reconstruct that centre from the 54-part full gene export. Those parts were located for the later publication-data package.

Existing manuscripts and Paperpile fields were not replaced by old Word snapshots. The code exports numerical tables and figures for controlled document updates. Table S5E contains interpretation prose, not empirical entries to calculate.

All detailed outputs, model diagnostics and comparison records remain in the execution checkpoint. GitHub receives code, configuration and this audit documentation only.
