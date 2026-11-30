# Computational methods

## Design and environment

The metagenomic cohort has 51 samples from 17 plots, paired at 5, 20 and 40 cm. Environmental models use all 171 field observations from 19 plots. Sample-level environmental summaries average the three field cores within each plot–horizon; they are matched by metadata, never filename suffix. Nutrient displays use within-variable cohort-median scaling. The field model transforms nutrients by asinh(value / median positive observation), standardizes responses, and fits locality × depth and stage × depth with random intercepts for plot, field core and plot–depth. Kenward–Roger tests evaluate joint stage terms and their interaction; BH covers 18 tests.

## Composition, diversity and cores

KO/PFAM composition requires occurrence in at least 26 samples, at least ten total fractional fragments and nonzero variance after ln(RPK + 1). The retained layers contain 7,802 KOs and 7,190 PFAM features. CLR uses a pseudocount of one. The nine global composition tests share one Holm family; the nine exact locality-by-layer depth tests form a separate family. Permutations respect the paired plot structure and relevant locality/stage restrictions. Original permutation seeds and input ordering are preserved.

Hill q1 is calculated from complete matrices without rarefaction; nine exact depth tests form another Holm family. The conserved-reference core requires a feature proportion of at least 0.0001 in all nine conserved plot–horizon samples. Coverage averages horizons within plots and then plots within locality–stage. This is different from the occurrence filter for composition. The R sensitivity producer separately changes pseudocount, prevalence, distance and sample-total scaling, and checks dispersion.

## Functional panel and reference contrasts

The catalogue combines fixed KEGG links and curated ecological rules for C, N, S, P and methane/C1. Conservative single-KO bounds are reconstructed from fractional/full-term matrices and annotation patterns. The primary quantification uses single-KO values where identifiable and fractional values otherwise, divided by median RPK of 76 reference KOs. Four alternatives use all-fractional numerators, 56 single-KO reference genes, both-mate support, and broader supported fractional assignments.

The primary eligible set is fixed at 437 KOs. Variant-specific non-estimable rows remain in the correction family at P = 1. Paired 40/5 contrasts use log2 ratios, exact two-sided sign tests, tie tolerance 1e-12 and pointwise median intervals from ordered differences. Holm adjustment covers 437 tests per variant. Process summaries use fixed single markers or geometric means of specified subunits.

Stage models analyse plot means and paired 20/5 and 40/5 differences, adjusted for locality. The null-restricted wild bootstrap uses 99,999 plot-level Rademacher draws, HC2 null residuals and an HC3-studentized joint stage statistic. Holm adjustment covers 437 × 3 targets per variant. Exact reference contrasts enumerate 86,400 within-locality stage assignments with equal stage and locality weighting. No universal recovery trajectory is imposed.

Chemical covariation conditions on plot, then removes common depth structure; full plot profiles are permuted within locality. The nine layer-by-locality tests share a Holm family.

## Gene inference and enrichment

The selected 100,000-gene CLR matrix retains the centre computed over the entire filtered catalogue. Refitting standardizes each response and each predictor and uses REML random-intercept models with depth and locality. Common and predictor-by-depth models are fitted separately for MHI and five environmental axes. Unusable/singular fits are retained at P = 1 for correction and excluded from discoveries. BH families are separate for common, depth-specific and joint interaction contrasts; MHI is not pooled with the environmental axes.

All gene-level P values and complete BH families are recomputed. Fisher enrichment uses sign-specific common-slope discoveries and the usable annotated tested background. Term and module test families are distinct. The workflow repeats stricter gene selection and single-KO exclusion in both selected sets and backgrounds. Figure 3B selects annotation identifiers, then calculates all displayed values from these tables.

Independent R/lmerTest checks use a fixed validation sample and responses rebuilt from the CLR matrix. Additional boundary cases flagged by the original tolerances are checked with explicit stable R derivatives rather than accepting a larger discrepancy.

## Component-presence rules

The 90 five-cycle rules use three states: met, not met and unknown. AND/OR logic propagates ambiguity; unsupported components are not converted to absence. Co-detection across a community does not establish organism-level completeness or process activity.
