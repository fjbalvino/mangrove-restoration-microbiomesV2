# Optional taxonomic change points

This retains the original global and depth-wise TITAN2 analysis. It is outside the current condensed manuscript and therefore excluded from the default run.

```bash
Rscript environment/install_R.R --titan
python run_analysis.py --inputs data/inputs.json --out local_runs/04_change_points --sections 00,01,04
```

`03_taxonomic_structure/screen_taxa.R` selects distributional candidates from counts. `fit_titan.R` transforms their counts to Hellinger abundance and fits MHI and five environmental gradients globally (17 plot means) and at 5, 20 and 40 cm. Each fit saves an RDS object. Numerical outputs are `TITAN_thresholds.csv`, `TITAN_taxon_associations.csv`, `fits.csv` and `parameters.txt`. The figure is `Taxonomic_change_points.png/.pdf`; it is not a current manuscript figure number.

Paper-analysis defaults: TITAN2 2.4.4, minimum split size 5, 999 permutations, 500 bootstraps, purity and reliability 0.95, one CPU per fit. Depth analyses additionally require occurrence in at least three samples and nonzero Hellinger variation.

For a small execution check only, call `fit_titan.R` directly with `--n-perm 19 --n-boot 5 --strata Global --axes moisture_stress_PC1`, supplying the same `--counts`, `--metadata`, `--candidates` and a new `--out` directory. These reduced settings are not manuscript estimates. The complete 24-fit analysis can be substantially slower than this check. Custom axis subsets alter the global random-number stream; use the full default run when matching the original analysis.
