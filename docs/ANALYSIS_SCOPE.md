# Analysis scope

Version 0.2.0 reproduces the manuscript displays from the actual study matrices and field workbook. It replaces the v0.1 workflow that mixed independently calculated marker contrasts with summaries copied from manuscript text.

## Executed boundary

The input boundary comprises canonical metadata, taxonomic counts, KO/PFAM fragment and RPK matrices, annotation-pattern summaries, the selected gene CLR matrix, gene annotations, KEGG reference snapshots and original field measurements. The normal run refits the selected gene models. Existing model tables serve only as an optional independent comparison at the end.

Every numerical section of Table 1 and Tables S1–S9 has a producer. Text-only interpretation boundaries and citations remain editorial content. The eight figures are generated directly from the numerical outputs. A partial run cannot obtain complete release status.

## Upstream work that this run does not claim to redo

FASTQ quality control, mapping, original gene prediction/annotation and the construction of the full read-derived catalogue are upstream of this execution. The original gene export exists as 54 parts; preparation scripts are retained for reconstruction from that export. The present run starts gene inference from the supplied 100,000-by-51 CLR matrix, with the previously defined full-catalogue CLR centre. It does not recompute that centre from only the selected rows.

The taxonomic matrix in this manuscript is the canonical Kraken2/Bracken-derived matrix. The separate Kaiju analysis is not silently substituted. Deferred exploratory analyses 6.13/6.14 are not added to the manuscript workflow.

## Interpretation

The prevalence filter for composition (26 of 51 samples) is distinct from the conserved-reference core. Gene and component presence does not establish complete organism-specific pathways, activity, rates or causation. Local reference proximity is conditional on one sequenced conserved plot per locality. An adjusted nonsignificant stage test is not an equivalence test.
