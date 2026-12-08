# Functional quantification before statistical analysis

This page describes the functional nucleotide-unit/fragment workflow. **MAG abundance quantification is documented separately** in [upstream/mag_quantification](../upstream/mag_quantification/README.md), with its executed code and independent audit. The MAG workflow counts individual read ends against representative genomes; it does not use the functional fragment-consensus rule below.

Samples were assembled with MEGAHIT 1.2.9 (`--presets meta-sensitive`); proteins were predicted with Prodigal 2.6.3, clustered with MMseqs2 release 18-8cc5c at 90% identity and 80% coverage, and annotated with eggNOG-mapper 2.1.13 against eggNOG 5.0.2. The protein-cluster identifiers used for gene associations are distinct from the nucleotide reference units used for competitive read assignment.

Filtered reads were aligned with Minimap2 against a common nucleotide catalogue. The recorded assignment rules are:

1. Align the two read ends independently (`--frag=no`), requiring at least 95% identity and 95% query coverage. Retain at most 100 reported nonsupplementary candidate alignments per end.
2. Resolve best scores across all reference-index parts (`-I 4G` with `--split-prefix`), using alignment score AS and then ms. Take the union of accepted best-hit candidate units across the two ends.
3. Assign one fragment when that union contains one reference unit; either one or both ends may support it. Exclude ambiguous unions; do not redistribute them with an expectation-maximization model.
4. Divide unit-level fragment counts by nucleotide reference length in kilobases to obtain RPK.
5. Retain complete functional consensus only when all linked annotated protein clusters share the same nonempty annotation set. Allocate each unit's contribution equally among agreed terms for fractional KO/PFAM matrices. Full-term and both-mate variants are separate quantities.

These rules describe the supplied quantified inputs. The current statistical release contains gene exports, functional matrices and annotation definitions, but not the complete competitive-reference FASTA, nucleotide-unit membership, raw unit counts, original mapping commands and sample-to-run accession map required to repeat all upstream steps. Those files must accompany the eventual raw-sequence deposition; protein-cluster counts cannot substitute for them. The R workflow reproduces the analyses, tables and figures from the quantified inputs and field measurements.

