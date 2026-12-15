# 40A.2 | How much of the locality contrast lies in the reference core?

Run after [39–40](../39_40_shared_repertoire/README.md). The analysis uses the retained features and the original catalogue-wide BH screen. It does not refit that screen. It requires no MAG annotation.

Use the archived V2 Supplementary Data 1 root as DATA1 and the directory with both complete RPK matrices as MATRICES. Exact input hashes are in inputs.json. Byte differences, including regenerated CSV formatting, stop the run. Reconcile them against the archived release before updating any digest. Use Python 3.12, pandas 2.2.3 and NumPy 2.3.5. Run from this directory with an external RESULTS folder.

```bash
set -eu
OUT="$RESULTS/40A2_core_$(date -u +%Y%m%d_%H%M%S)"
OPENBLAS_NUM_THREADS=1 python 40A2_core.py "$DATA1" "$MATRICES" "$OUT"
python verify.py "$OUT"
# Optional feature-by-feature check against Supplementary Data 2
python verify.py "$OUT" "$DATA2/locality_features.tsv"
```

## Interpretation

All 51 metagenomes contribute to the primary decomposition. Each catalogue is centred once per sample after log(RPK + 1). For each feature, V is residual sum of squares after categorical stage and depth. S is the reduction in V when adding locality. The check uses both the fitted contrast and the difference in residual sums of squares. A group's locality share is 100 × sum(S in group) / sum(S in catalogue). This quantity describes the distribution of the locality contrast across CLR coordinates. It depends on the reference frame and cannot measure causal importance, functional activity or the effect of deleting those features.

The core requires relative RPK ≥0.01% in each of nine conserved samples. Denominators include every feature before filtering. Three depths belong to each of three reference plots. Outside the core means failing this abundance rule. The four groups combine core membership with q ≤ 0.05 from the exploratory equal-stage screen. Lack of support does not establish stability. The screen and decomposition use different estimands and reuse the same observations. Group comparisons are descriptive.

## Output guide

* groups.tsv gives I core without BH support, II core with support, III other with support and IV other without support. reduced_pct partitions V. equal_scale_pct partitions S/V, giving each coordinate the same residual scale before measuring locality. Each column sums to 100 per layer.
* grid.tsv crosses detection (>0) and four inclusive abundance cutoffs with three RPK offsets. Only the evaluable catalogue contributes. feature_pct is the fraction of retained annotations. The last two columns report 100 × sum(S) / sum(V) within each group. Their denominators differ. Do not add these percentages or interpret them as the two shares of the locality contrast.
* omissions.tsv holds the primary core fixed and refits after dropping each complete profile or all nine reference samples. Ranges indicate influence, not confidence intervals. The reference-free fit still uses the original feature filter.
* matched.tsv and pairs.tsv compare core and other features of exactly equal detection prevalence. Greedy matching takes the shortest available distance without replacement, breaking ties by sorted identifier. Distances use log2 mean relative RPK across 51 samples, optionally with log2 residual RMS (sqrt(V/51)). Each coordinate must differ by at most 0.1 or 0.2 log2 units. Gap columns give mean absolute differences in these units. ss_ratio compares sums of S and partial_R2_ratio compares means of S/V, core divided by other. core_lower_pct counts pairs with smaller core S as a percentage. The variability match conditions on a quantity that includes the locality signal. Different matches cover different, small fractions of the core. These diagnostics cannot isolate an independent core effect.
* features.tsv contains one row per catalogue and identifier. manifest.json records input, script and output SHA-256 hashes and runtime versions. The optional upstream check removes repeated environmental terms before comparing all 14,992 contributions.

No feature-level independence or new significance tests are assumed. Keep output files and study inputs outside Git.
