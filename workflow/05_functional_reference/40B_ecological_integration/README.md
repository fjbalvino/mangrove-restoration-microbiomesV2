# Local functional profiles and nutrient pools

This final step produces the six-panel Figure 3 and Supplementary Data 2. Use Python 3.12 and the [39–40 dependencies](../39_40_shared_repertoire/requirements.txt). Run from this directory with an unpacked Supplementary Data 1 V2 (or its rebuilt equivalent) and a folder containing the canonical 13_Kaiju_especies_conteos_pares.tsv, KO_complete_RPK.tsv and PFAM_complete_RPK.tsv matrices. Use a new output path. The scripts verify input digests and reconstruct the three Hill series. Do not use Python optimisation.

```bash
python integrate.py "$DATA1" "$MATRICES" "$OUTPUT"
python figure.py "$DATA1" "$OUTPUT"
python package.py "$OUTPUT"
```

The four-panel plot from 39–40 is an intermediate. Use Figure_3.png and Figure_3.pdf from this step. A and B restore the paired depth comparison. C and D show local sulfur profiles. E and F use subset-specific centring. For the tables, signs, correction families and limitations see [DATA.txt](DATA.txt). Co-detection is assessed only at community level. Environmental matches link annotation identifiers across distinct analyses and do not establish associations for the entire annotation family. Relative contribution uses the reduction in residual sum of squares when adding locality to stage and depth. This differs from the equal-stage screen. The three domain and six transport examples are exploratory. Fractional functional membership can overlap among cycles. No sample matrices or generated results are included in Git.
