# 40E | Local synthesis and Figure 5

Use the 39–40 environment with Matplotlib and DejaVu Sans. DATA2 is the unpacked Supplementary Data 2 directory. LOCAL and REF are the outputs of [40B.2](../40B2_local/README.md) and [40D.2](../40D2_reference/README.md). DATA1 and MATRICES are the same roots used in those steps.

```bash
set -eu
OUT="$RESULTS/40E_synthesis_$(date -u +%Y%m%d_%H%M%S)"
python 40E_synthesis.py "$DATA2" "$LOCAL" "$REF" "$OUT" "$DATA1" "$MATRICES"
(cd "$OUT" && sha256sum -c checksums.sha256 && zip -q ../Supplementary_Data_3.zip *.tsv README.txt)
```

Panel B shows selected examples after inspection of the full catalogue. Colour saturates at absolute 1.5 CLR units in B and 50 percentage points in D. Printed values are not clipped. Lines in C show depth means relative to each site's own 5 cm value. D compares the endpoints within each horizon. It makes no claim of linear recovery. Panel 437 is a single compositional distance, not a count of closer markers.
