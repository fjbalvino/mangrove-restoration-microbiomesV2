# 40D.2 | Local resemblance across four stages

Run with the [39–40](../39_40_shared_repertoire/requirements.txt) environment, unpacked V2 Supplementary Data 1, the complete KO and PFAM RPK matrices and the [40B.2](../40B2_local/README.md) results. Store all generated tables outside Git.

```bash
set -eu
OUT="$RESULTS/40D2_reference_$(date -u +%Y%m%d_%H%M%S)"
python 40D2_reference.py "$DATA1" "$MATRICES" "$LOCAL" "$OUT"
```

Each non-reference plot is compared with the conserved plot at the same site and depth. Distances use log(RPK + 1) centred separately in each subset. Columns I–IV follow 40A.2. Differentiated combines II and III. Panel437 uses the separately centred 437-KO catalogue, unlike the individual normalised markers in S7. For the 17 marker sets use the primary absolute difference in log2 level from analysis 38. Never pool distances from different spaces.

In contrasts.tsv, D, E, I and A denote the four non-reference stage means. Positive endpoint_gain (D minus A), endpoint_pct (100 times gain / D), grouped_gain ((D + E − I − A) / 2) and ordinal_rho (Spearman correlation of ordered stage with negative distance) indicate greater resemblance in later stages. The grouped sign is the reverse of Table S7. Ordinal ranks retain individual plots with ties in stage. Means give equal stage weights. A positive rank correlation need not imply strict ordering. Use distances.tsv for plot values.

The exploratory locality screen used the same samples and stage labels. No new P values are calculated for selected subsets. A separate transfer comparison uses only the other two sites to define the six-sample core and select the upper third of absolute differences between stage-balanced site means outside that core. The global catalogue filter remains fixed. Ties follow sorted IDs. This tests portability of a different feature set, not replication of the BH screen. See transfer.tsv for IDs. Each locality has one conserved plot.

The script checks 63 endpoint contrasts, 252 original sample distances and 17 average ordinal correlations before writing. Existing tests on the full layer, core and complement remain in Data 1.
