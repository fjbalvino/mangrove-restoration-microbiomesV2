# 40B.2 | Local functional profiles

Which functions differ among localities even when detected in all samples? This exploratory integration follows [40A.2](../40A2_core/README.md) and [40B](../40B_ecological_integration/README.md). No new test family is introduced. This module does not require MAG annotations.

## Reproduce

Use Python 3.12, pandas 2.2.3 and NumPy 2.3.5. Run from this directory. DATA1 and DATA2 are the unpacked V2 numerical supplements. MATRICES contains the two complete RPK tables. CORE points to the 40A.2 output with its manifest. RESULTS is an external directory. The workflow refuses overwritten outputs and checks the fixed input digests. A regenerated file with different formatting must be reconciled against the release first.

```bash
set -eu
OUT="$RESULTS/40B2_local_$(date -u +%Y%m%d_%H%M%S)"
python 40B2_local.py "$DATA1" "$MATRICES" "$CORE" "$DATA2" "$OUT"
python verify.py "$OUT"
```

Use screens.tsv as the frozen classification. To audit its construction with the local KEGG list (158_KEGG_KO_list_raw.tsv), run the optional commands below. Only the identifier dictionary was used. No observations from another study enter the analysis. The dictionary and study matrices stay outside Git.

```bash
python categories.py "$KO_LIST" "$CORE/features.tsv" "$RESULTS/rebuilt.tsv"
cmp screens.tsv "$RESULTS/rebuilt.tsv"
```

## Design

* Each layer retains its own full catalogue. Compute log2(RPK + 1) and centre within sample. Average replicate plots within each locality, stage and depth, then weight the 15 cells equally. The script checks all deviations from the three-site mean against analysis 39. The exploratory BH test is omnibus. A highest mean does not establish a pairwise difference.
* Groups I and II meet the reference abundance rule, III and IV fall outside it. Only II and III have catalogue q ≤ 0.05. Group membership and locality SS shares come from 40A.2. Assigning an annotation to its highest site does not partition variance by locality.
* Cell leaders refer to five field categories including Conserved at three depths. The 15 cells reuse profiles and do not count independent replicates. Ties within 1e-10 have no winner. Depth and stage margins are distinct from joint cell counts. Positive-only diagnostics compare cells where each site has at least one detection, retaining original CLR centring.
* The five cycle panels are inherited. The 11 overlapping name screens use explicit KO description and Pfam identifier patterns. They capture candidate annotations and can miss synonyms or include multifunctional domains. PTS_EII includes regulatory and non-sugar entries. The 60 unlabelled KOs remain in the catalogue. Do not treat the screens as complete pathways or enrichment tests. Eight additional marker examples were selected after inspection. KO and Pfam can describe the same proteins.
* A CLR rank is relative to the catalogue geometric mean after the offset. The primary biogeochemical rank is relative to 76 reference KOs without that offset. A different leading site under these definitions changes the ecological interpretation. The five quantification columns apply only to eligible panel KOs. No alternative read allocations are inferred for other annotations.

## Output guide

* catalogue.tsv has one record per layer and ID. share_pct uses the full layer denominator. prevalence counts samples with RPK above zero. all_9_references is detection only. Blank primary means outside the 437-KO comparison. screens and cycle can contain overlapping categories.
* cells.tsv records site leaders by stage and depth. D, E, I, A and C are Degraded, Early, Intermediate, Advanced and Conserved. vertical.tsv gives paired 40 minus 5 cm CLR by plot. The vertical columns in catalogue.tsv average the paired changes with equal stage weights.
* site_summary.tsv and categories.tsv summarise shared and other annotations. The category denominator repeats across groups. Never add categories together.
* environment.tsv preserves all 91 enrichment contrasts, including repeated terms. The axis and sign refer to selected gene clusters after locality adjustment. They do not show an environmental effect on total family abundance or explain a locality contrast. See environment_axes_definition.tsv in Data 1.
* components.tsv lists identifiers mentioned in 90 rules, 17 panels and eight examples. Blank statistics denote IDs outside the retained screen. Rules include alternatives and optional components. Use evidence.tsv for community-level calls and unknowns and panels.tsv for the original joint adjustment across levels and vertical contrasts. No flux, enzyme activity or genome linkage is inferred.
* manifest.json records input, code and table digests. Keep diagnostic tables in the analysis archive. Summarise only interpretation-changing differences in the paper.
